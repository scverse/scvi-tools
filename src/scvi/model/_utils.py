import logging
import os
import warnings
from collections.abc import Iterable as IterableClass
from collections.abc import Sequence
from typing import Literal

import numpy as np
import scipy.sparse as sp_sparse
import torch
from lightning.pytorch.strategies import DDPStrategy, Strategy
from lightning.pytorch.trainer.connectors.accelerator_connector import (
    _AcceleratorConnector,
)
from scipy.sparse import issparse

from scvi import REGISTRY_KEYS, settings
from scvi._types import Number
from scvi.data import AnnDataManager
from scvi.utils import is_package_installed
from scvi.utils._docstrings import devices_dsp

logger = logging.getLogger(__name__)


def use_distributed_sampler(strategy: str | Strategy) -> bool:
    """``EXPERIMENTAL`` Return whether to use a distributed sampler.

    Currently only supports DDP.
    """
    if isinstance(strategy, str):
        # ["ddp", "ddp_spawn", "ddp_find_unused_parameters_true"]
        # ["ddp_notebook","ddp_notebook_find_unused_parameters_true"] - for jupyter nb run
        return "ddp" in strategy
    return isinstance(strategy, DDPStrategy)


def get_max_epochs_heuristic(
    n_obs: int, epochs_cap: int = 400, decay_at_n_obs: int = 20_000
) -> int:
    """Compute a heuristic for the default number of maximum epochs.

    If ``n_obs <= decay_at_n_obs``, the number of maximum epochs is set to
    ``epochs_cap``. Otherwise, the number of maximum epochs decays according to
    ``(decay_at_n_obs / n_obs) * epochs_cap``, with a minimum of 1. Raises a
    warning if the number of maximum epochs is set to 1.

    Parameters
    ----------
    n_obs
        The number of observations in the dataset.
    epochs_cap
        The maximum number of epochs for the heuristic.
    decay_at_n_obs
        The number of observations at which the heuristic starts decaying.

    Returns
    -------
    A heuristic for the number of maximum training epochs.
    """
    max_epochs = min(round((decay_at_n_obs / n_obs) * epochs_cap), epochs_cap)
    max_epochs = max(max_epochs, 1)

    if max_epochs == 1:
        warnings.warn(
            "The default number of maximum epochs has been set to 1 due to the large"
            "number of observations. Pass in `max_epochs` to the `train` function in "
            "order to override this behavior.",
            UserWarning,
            stacklevel=settings.warnings_stacklevel,
        )

    return max_epochs


@devices_dsp.dedent
def parse_device_args(
    accelerator: str = "auto",
    devices: int | list[int] | str = "auto",
    return_device: Literal["torch"] | None = None,
    validate_single_device: bool = False,
):
    """Parses device-related arguments.

    Parameters
    ----------
    %(param_accelerator)s
    %(param_devices)s
    %(param_return_device)s
    %(param_validate_single_device)s
    """
    valid = [None, "torch"]
    if return_device not in valid:
        raise ValueError(f"`return_device` must be one of {valid}")

    _validate_single_device = validate_single_device and devices != "auto"
    cond1 = isinstance(devices, list) and len(devices) > 1
    cond2 = isinstance(devices, str) and "," in devices
    cond3 = devices == -1
    if _validate_single_device and (cond1 or cond2 or cond3):
        raise ValueError("Only a single device can be specified for `device`.")

    connector = _AcceleratorConnector(accelerator=accelerator, devices=devices)
    _accelerator = connector._accelerator_flag
    _devices = connector._devices_flag

    if _accelerator in ["tpu", "ipu", "hpu"]:
        warnings.warn(
            f"The selected accelerator `{_accelerator}` has not been extensively "
            "tested in scvi-tools. Please report any issues in the GitHub repo.",
            UserWarning,
            stacklevel=settings.warnings_stacklevel,
        )
    elif (
        _accelerator == "mps"
        and accelerator == "auto"
        and not os.environ.get("SCVI_ALLOW_MPS_AUTO")
    ):
        # auto accelerator should not default to mps, unless a dedicated device-testing CI run
        # (e.g. test_mps.yaml) opts in via SCVI_ALLOW_MPS_AUTO so `auto` behaves the way it
        # already does on CUDA machines, without changing the library's real default.
        connector = _AcceleratorConnector(accelerator="cpu", devices=devices)
        _accelerator = connector._accelerator_flag
        _devices = connector._devices_flag
        warnings.warn(
            "`accelerator` has been automatically set to `cpu` although 'mps' exists. If you wish "
            "to run on mps backend, use explicitly accelerator='mps' in train function."
            "In future releases it will become default for mps supported machines.",
            UserWarning,
            stacklevel=settings.warnings_stacklevel,
        )
    elif _accelerator == "mps":
        warnings.warn(
            "`accelerator` has been set to `mps`. Not all PyTorch operations are implemented "
            "for this backend, so some models may be slower or may fail on unsupported ops; "
            "refer to https://github.com/pytorch/pytorch/issues/77764 for more details. "
            "Results will not be bit-identical to CPU or CUDA runs because RNG streams differ "
            "per backend.",
            UserWarning,
            stacklevel=settings.warnings_stacklevel,
        )

    # get the first device index
    if isinstance(_devices, list):
        device_idx = _devices[0]
    elif isinstance(_devices, str) and "," in _devices:
        device_idx = _devices.split(",")[0]
    else:
        device_idx = _devices

    if devices == "auto" and _accelerator != "cpu":
        # auto device should not use multiple devices for non-cpu accelerators
        if _accelerator == "tpu":
            # For TPU, device_idx from connector is a count (e.g., 1), not an index
            # TPU device indices start from 0, so use [0] for single device
            _devices = [0]
            device_idx = 0
        else:
            _devices = [device_idx]

    if return_device == "torch":
        device = torch.device("cpu")
        if _accelerator != "cpu":
            if _accelerator == "tpu":
                # TPU requires torch_xla and uses "xla" device type, not "tpu"
                if not is_package_installed("torch_xla"):
                    raise ImportError(
                        "TPU support requires torch_xla. Please install it with:\n"
                        "  pip install torch_xla[tpu] -f https://storage.googleapis.com/libtpu-releases/index.html\n"
                        "or for Colab:\n"
                        "  pip install torch_xla[colab] -f https://storage.googleapis.com/libtpu-releases/index.html"
                    )
                import torch_xla.core.xla_model as xm

                device = xm.xla_device()
            else:
                device = torch.device(f"{_accelerator}:{device_idx}")
        return _accelerator, _devices, device
    else:
        raise ImportError("Please install gpu support to use this functionality.")


def _get_group_row_weights(data, idx1, idx2) -> tuple[np.ndarray, np.ndarray] | None:
    """Per-observation weights ``1 / n`` selecting two sub-populations of a sparse matrix.

    Returns ``None`` if the weighted formulation does not apply (dense or non CSR/CSC data,
    empty sub-populations, out-of-range or negative indices), in which case the caller should
    slice the data instead.
    """
    if not sp_sparse.issparse(data) or data.format not in ("csr", "csc") or data.ndim != 2:
        return None
    n_obs = data.shape[0]
    weights = []
    for idx in (idx1, idx2):
        idx = np.asarray(idx)
        if idx.ndim != 1:
            return None
        if idx.dtype == bool:
            if idx.shape[0] != n_obs:
                return None
            counts = idx.astype(np.float64)
        elif np.issubdtype(idx.dtype, np.integer):
            if idx.size == 0 or idx.min() < 0 or idx.max() >= n_obs:
                return None
            # repeated indices are counted as many times as they appear
            counts = np.bincount(idx, minlength=n_obs).astype(np.float64)
        else:
            return None
        n_selected = counts.sum()
        if n_selected == 0:
            return None
        weights.append(counts / n_selected)
    return weights[0], weights[1]


def _sparse_weighted_row_sums(data, weights: np.ndarray) -> np.ndarray:
    """Weighted sums over the rows of a sparse matrix.

    Parameters
    ----------
    data
        Sparse matrix of shape ``(n_obs, n_vars)``.
    weights
        Dense array of shape ``(n_obs, k)``.

    Returns
    -------
    Dense array of shape ``(k, n_vars)`` equal to ``weights.T @ data``.
    """
    return np.asarray(data.T @ weights).T


def _sparse_indicator(data, kind: Literal["nonzero", "positive"]):
    """Sparse matrix with the same sparsity structure holding ``data != 0`` or ``data > 0``.

    Explicitly stored zeros are handled correctly (their indicator is ``0``).
    """
    if data.format in ("csr", "csc") and data.has_canonical_format:
        indicator = data.data != 0 if kind == "nonzero" else data.data > 0
        # shares the index arrays with ``data``
        return type(data)(
            (indicator.astype(np.float64), data.indices, data.indptr), shape=data.shape
        )
    indicator = data != 0 if kind == "nonzero" else data > 0
    return indicator.astype(np.float64)


def _sparse_group_mean(data, idx) -> np.ndarray:
    """Column means of the rows ``idx`` of ``data``, as a flat array.

    Equivalent to ``np.asarray(np.mean(data[idx], 0)).flatten()`` without slicing sparse data.
    """
    weights = _get_group_row_weights(data, idx, idx)
    if weights is None:
        return np.asarray(np.mean(data[idx], 0)).flatten()
    mean = _sparse_weighted_row_sums(data, weights[0][:, None])[0]
    mean_dtype = data.dtype if np.issubdtype(data.dtype, np.floating) else np.float64
    return mean.astype(mean_dtype)


def scrna_raw_counts_properties(
    adata_manager: AnnDataManager,
    idx1: list[int] | np.ndarray,
    idx2: list[int] | np.ndarray,
    var_idx: list[int] | np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Computes and returns some statistics on the raw counts of two sub-populations.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object setup with :class:`~scvi.model.SCVI`.
    idx1
        subset of indices describing the first population.
    idx2
        subset of indices describing the second population.
    var_idx
        subset of variables to extract properties from. if None, all variables are used.

    Returns
    -------
    type
        Dict of ``np.ndarray`` containing, by pair (one for each sub-population),
        mean expression per gene, proportion of non-zero expression per gene, mean of normalized
        expression.
    """
    adata = adata_manager.adata
    data = adata_manager.get_from_registry(REGISTRY_KEYS.X_KEY)
    weights = _get_group_row_weights(data, idx1, idx2)
    if weights is None:
        # dense or unusual inputs: slice the two sub-populations out of the data
        return _scrna_raw_counts_properties_by_slicing(adata_manager, idx1, idx2, var_idx)
    w1, w2 = weights

    key = "_scvi_raw_norm_scaling"
    if key not in adata.obs.keys():
        scaling_factor = 1 / np.asarray(data.sum(axis=1)).ravel().reshape(-1, 1)
        scaling_factor *= 1e4
        adata.obs[key] = scaling_factor.ravel()
    else:
        scaling_factor = adata.obs[key].to_numpy().ravel().reshape(-1, 1)
    # dtype of the normalized means when the normalized data is computed explicitly
    norm_dtype = np.result_type(data.dtype, scaling_factor.dtype)
    if not np.issubdtype(norm_dtype, np.floating):
        norm_dtype = np.float64
    scaling_factor = np.asarray(scaling_factor, dtype=np.float64).ravel()

    # Column means of a sub-population are weighted column sums of the full matrix, with weights
    # 1 / n for the cells of the sub-population and 0 otherwise. This needs neither a copy of
    # the rows of each sub-population nor a normalized copy of the counts.
    with np.errstate(invalid="ignore", over="ignore"):
        norm_w1 = np.where(w1 > 0, w1 * scaling_factor, 0.0)
        norm_w2 = np.where(w2 > 0, w2 * scaling_factor, 0.0)
    sums = _sparse_weighted_row_sums(data, np.stack([w1, w2, norm_w1, norm_w2], axis=1))
    nonz = _sparse_weighted_row_sums(
        _sparse_indicator(data, "nonzero"), np.stack([w1, w2], axis=1)
    )
    if var_idx is not None:
        sums = sums[:, var_idx]
        nonz = nonz[:, var_idx]

    # same output dtypes as the column means of the sliced data
    mean_dtype = data.dtype if np.issubdtype(data.dtype, np.floating) else np.float64
    properties = {
        "raw_mean1": sums[0].astype(mean_dtype),
        "raw_mean2": sums[1].astype(mean_dtype),
        "non_zeros_proportion1": nonz[0],
        "non_zeros_proportion2": nonz[1],
        "raw_normalized_mean1": sums[2].astype(norm_dtype),
        "raw_normalized_mean2": sums[3].astype(norm_dtype),
    }
    return properties


def _scrna_raw_counts_properties_by_slicing(
    adata_manager: AnnDataManager,
    idx1: list[int] | np.ndarray,
    idx2: list[int] | np.ndarray,
    var_idx: list[int] | np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Computes and returns some statistics on the raw counts of two sub-populations.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object setup with :class:`~scvi.model.SCVI`.
    idx1
        subset of indices describing the first population.
    idx2
        subset of indices describing the second population.
    var_idx
        subset of variables to extract properties from. if None, all variables are used.

    Returns
    -------
    type
        Dict of ``np.ndarray`` containing, by pair (one for each sub-population),
        mean expression per gene, proportion of non-zero expression per gene, mean of normalized
        expression.
    """
    adata = adata_manager.adata
    data = adata_manager.get_from_registry(REGISTRY_KEYS.X_KEY)
    data1 = data[idx1]
    data2 = data[idx2]
    if var_idx is not None:
        data1 = data1[:, var_idx]
        data2 = data2[:, var_idx]

    mean1 = np.asarray(data1.mean(axis=0)).ravel()
    mean2 = np.asarray(data2.mean(axis=0)).ravel()
    nonz1 = np.asarray((data1 != 0).mean(axis=0)).ravel()
    nonz2 = np.asarray((data2 != 0).mean(axis=0)).ravel()

    key = "_scvi_raw_norm_scaling"
    if key not in adata.obs.keys():
        scaling_factor = 1 / np.asarray(data.sum(axis=1)).ravel().reshape(-1, 1)
        scaling_factor *= 1e4
        adata.obs[key] = scaling_factor.ravel()
    else:
        scaling_factor = adata.obs[key].to_numpy().ravel().reshape(-1, 1)

    if issubclass(type(data), sp_sparse.spmatrix):
        # multiply returns COO, whose column mean is slow; convert back to CSR
        norm_data1 = data1.multiply(scaling_factor[idx1]).tocsr()
        norm_data2 = data2.multiply(scaling_factor[idx2]).tocsr()
    else:
        norm_data1 = data1 * scaling_factor[idx1]
        norm_data2 = data2 * scaling_factor[idx2]

    norm_mean1 = np.asarray(norm_data1.mean(axis=0)).ravel()
    norm_mean2 = np.asarray(norm_data2.mean(axis=0)).ravel()

    properties = {
        "raw_mean1": mean1,
        "raw_mean2": mean2,
        "non_zeros_proportion1": nonz1,
        "non_zeros_proportion2": nonz2,
        "raw_normalized_mean1": norm_mean1,
        "raw_normalized_mean2": norm_mean2,
    }
    return properties


def cite_seq_raw_counts_properties(
    adata_manager: AnnDataManager,
    idx1: list[int] | np.ndarray,
    idx2: list[int] | np.ndarray,
    use_field: list = None,
) -> dict[str, np.ndarray]:
    """Computes and returns some statistics on the raw counts of two sub-populations.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object setup with :class:`~scvi.model.TOTALVI`.
    idx1
        subset of indices describing the first population.
    idx2
        subset of indices describing the second population.
    use_field
        which fields to use during the DE function.

    Returns
    -------
    type
        Dict of ``np.ndarray`` containing, by pair (one for each sub-population),
        mean expression per gene, proportion of non-zero expression per gene, mean of normalized
        expression.
    """
    if use_field is None:
        use_field = ["rna", "protein"]
    gp = scrna_raw_counts_properties(adata_manager, idx1, idx2)

    nan = np.array([np.nan] * adata_manager.summary_stats.n_proteins)
    protein_exp = adata_manager.get_from_registry(REGISTRY_KEYS.PROTEIN_EXP_KEY)
    if issparse(protein_exp):
        protein_exp = protein_exp.toarray()
    mean1_pro = np.asarray(protein_exp[idx1].mean(0))
    mean2_pro = np.asarray(protein_exp[idx2].mean(0))
    nonz1_pro = np.asarray((protein_exp[idx1] > 0).mean(0))
    nonz2_pro = np.asarray((protein_exp[idx2] > 0).mean(0))
    if "rna" in use_field and "protein" in use_field:
        properties = {
            "raw_mean1": np.concatenate([gp["raw_mean1"], mean1_pro]),
            "raw_mean2": np.concatenate([gp["raw_mean2"], mean2_pro]),
            "non_zeros_proportion1": np.concatenate([gp["non_zeros_proportion1"], nonz1_pro]),
            "non_zeros_proportion2": np.concatenate([gp["non_zeros_proportion2"], nonz2_pro]),
            "raw_normalized_mean1": np.concatenate([gp["raw_normalized_mean1"], nan]),
            "raw_normalized_mean2": np.concatenate([gp["raw_normalized_mean2"], nan]),
        }
    elif "rna" in use_field:
        properties = {
            "raw_mean1": gp["raw_mean1"],
            "raw_mean2": gp["raw_mean2"],
            "non_zeros_proportion1": gp["non_zeros_proportion1"],
            "non_zeros_proportion2": gp["non_zeros_proportion2"],
            "raw_normalized_mean1": gp["raw_normalized_mean1"],
            "raw_normalized_mean2": gp["raw_normalized_mean2"],
        }
    elif "protein" in use_field:
        properties = {
            "raw_mean1": mean1_pro,
            "raw_mean2": mean2_pro,
            "non_zeros_proportion1": nonz1_pro,
            "non_zeros_proportion2": nonz2_pro,
            "raw_normalized_mean1": nan,
            "raw_normalized_mean2": nan,
        }

    return properties


def scatac_raw_counts_properties(
    adata_manager: AnnDataManager,
    idx1: list[int] | np.ndarray,
    idx2: list[int] | np.ndarray,
    var_idx: list[int] | np.ndarray | None = None,
    registry_key: str = REGISTRY_KEYS.X_KEY,
) -> dict[str, np.ndarray]:
    """Computes and returns some statistics on the raw counts of two sub-populations.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object setup with :class:`~scvi.model.SCVI`.
    idx1
        subset of indices describing the first population.
    idx2
        subset of indices describing the second population.
    var_idx
        subset of variables to extract properties from. if None, all variables are used.
    registry_key
        registry_key to fetch data from. model dependent. X by default, but can be atac for multivi

    Returns
    -------
    type
        Dict of ``np.ndarray`` containing, by pair (one for each subpopulation).
    """
    data = adata_manager.get_from_registry(registry_key)
    weights = _get_group_row_weights(data, idx1, idx2)
    if weights is None:
        data1 = data[idx1]
        data2 = data[idx2]
        if var_idx is not None:
            data1 = data1[:, var_idx]
            data2 = data2[:, var_idx]
        mean1 = np.asarray((data1 > 0).mean(axis=0)).ravel()
        mean2 = np.asarray((data2 > 0).mean(axis=0)).ravel()
    else:
        # weighted column sums of the full matrix instead of slicing each sub-population
        means = _sparse_weighted_row_sums(
            _sparse_indicator(data, "positive"), np.stack(weights, axis=1)
        )
        if var_idx is not None:
            means = means[:, var_idx]
        mean1, mean2 = means[0], means[1]
    properties = {"emp_mean1": mean1, "emp_mean2": mean2, "emp_effect": (mean1 - mean2)}
    return properties


def _get_batch_code_from_category(adata_manager: AnnDataManager, category: Sequence[Number | str]):
    if not isinstance(category, IterableClass) or isinstance(category, str):
        category = [category]

    batch_mappings = adata_manager.get_state_registry(REGISTRY_KEYS.BATCH_KEY).categorical_mapping
    batch_code = []
    for cat in category:
        if cat is None:
            batch_code.append(None)
        elif cat not in batch_mappings:
            raise ValueError(f'"{cat}" not a valid batch category.')
        else:
            batch_loc = np.where(batch_mappings == cat)[0][0]
            batch_code.append(batch_loc)
    return batch_code


def _init_library_size(
    adata_manager: AnnDataManager, n_batch: dict
) -> tuple[np.ndarray, np.ndarray]:
    """Computes and returns library size.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object setup with :class:`~scvi.model.SCVI`.
    n_batch
        Number of batches.

    Returns
    -------
    type
        Tuple of two 1 x n_batch ``np.ndarray`` containing the means and variances
        of library size in each batch in adata.

        If a certain batch is not present in the adata, the mean defaults to 0,
        and the variance defaults to 1. These defaults are arbitrary placeholders that
        should not be used in any downstream computation.
    """
    data = adata_manager.get_from_registry(REGISTRY_KEYS.X_KEY)
    batch_indices = adata_manager.get_from_registry(REGISTRY_KEYS.BATCH_KEY)

    library_log_means = np.zeros(n_batch)
    library_log_vars = np.ones(n_batch)

    for i_batch in np.unique(batch_indices):
        idx_batch = np.squeeze(batch_indices == i_batch)
        batch_data = data[idx_batch.nonzero()[0]]
        sum_counts = batch_data.sum(axis=1)
        masked_log_sum = np.ma.log(sum_counts)
        if np.ma.is_masked(masked_log_sum):
            warnings.warn(
                "This dataset has some empty cells, this might fail inference."
                "Data should be filtered with `scanpy.pp.filter_cells()`",
                UserWarning,
                stacklevel=settings.warnings_stacklevel,
            )

        log_counts = masked_log_sum.filled(0)
        library_log_means[i_batch] = np.mean(log_counts).astype(np.float32)
        library_log_vars[i_batch] = np.var(log_counts).astype(np.float32)

    return library_log_means.reshape(1, -1), library_log_vars.reshape(1, -1)


def _get_var_names_from_manager(
    adata_manager: AnnDataManager, registry_key: str = REGISTRY_KEYS.X_KEY
) -> np.ndarray:
    return np.asarray(adata_manager.get_state_registry(registry_key).column_names)


class _OutputBuffer:
    """Collects per-minibatch arrays along the observation axis.

    If the number of observations is known in advance, minibatches are written into a single
    preallocated array, which avoids the transient 2x peak memory of ``list`` +
    :func:`numpy.concatenate`. Otherwise (e.g., arbitrary iterators), falls back to the latter.

    Parameters
    ----------
    n_obs
        Total number of observations that will be added. ``None`` if unknown.
    """

    def __init__(self, n_obs: int | None = None):
        self._n_obs = n_obs
        self._array = None
        self._chunks = []
        self._cursor = 0
        self._axis = 0

    def add(self, chunk: np.ndarray) -> None:
        """Add a minibatch; observations are on axis 0 (2D input) or axis -2 (3D input)."""
        axis = 0 if chunk.ndim <= 2 else chunk.ndim - 2
        self._axis = axis
        n_chunk = chunk.shape[axis]
        if self._n_obs is not None and self._array is None and not self._chunks:
            shape = list(chunk.shape)
            shape[axis] = self._n_obs
            self._array = np.empty(shape, dtype=chunk.dtype)
        if self._array is not None:
            compatible = (
                chunk.ndim == self._array.ndim
                and chunk.dtype == self._array.dtype
                and self._cursor + n_chunk <= self._n_obs
                and chunk.shape[:axis] == self._array.shape[:axis]
                and chunk.shape[axis + 1 :] == self._array.shape[axis + 1 :]
            )
            if compatible:
                sl = [slice(None)] * chunk.ndim
                sl[axis] = slice(self._cursor, self._cursor + n_chunk)
                self._array[tuple(sl)] = chunk
                self._cursor += n_chunk
                return
            # the announced size was wrong; fall back to concatenation
            self._chunks = [self._filled()]
            self._array = None
        self._chunks.append(chunk)
        self._cursor += n_chunk

    def _filled(self) -> np.ndarray:
        sl = [slice(None)] * self._array.ndim
        sl[self._axis] = slice(0, self._cursor)
        return self._array[tuple(sl)]

    def get(self) -> np.ndarray:
        """Return all observations added so far as a single array."""
        if self._array is not None:
            return self._array if self._cursor == self._n_obs else self._filled().copy()
        return np.concatenate(self._chunks, axis=self._axis)


def _get_n_obs_from_dataloader(dataloader) -> int | None:
    """Number of observations a dataloader iterates over, if it can be determined."""
    indices = getattr(dataloader, "indices", None)
    if indices is None:
        return None
    try:
        indices = np.asarray(indices)
    except (TypeError, ValueError):
        return None
    if indices.ndim != 1:
        return None
    return int(indices.sum()) if indices.dtype == bool else len(indices)


def _get_feature_mask(all_features, feature_list) -> np.ndarray:
    """Boolean mask of ``all_features`` that are in ``feature_list`` (hash-based lookup)."""
    import pandas as pd

    return np.asarray(pd.Index(all_features).isin(list(feature_list)), dtype=bool)


def _uses_generic_forward(module) -> bool:
    """Whether ``module.forward`` is the generic inference -> generative pass.

    Modules that override ``forward`` (e.g., to pass extra inputs to the generative model) must
    keep using their own ``forward``.
    """
    from scvi.module.base import BaseModuleClass

    return getattr(type(module), "forward", None) is BaseModuleClass.forward


def _iter_transform_batch_outputs(
    module,
    tensors: dict,
    transform_batch: Sequence,
    n_samples: int,
    encode_once: bool,
    generative_kwargs_fn=None,
):
    """Yield ``(inference_outputs, generative_outputs)`` for every batch in ``transform_batch``.

    If ``encode_once`` is ``True``, more than one batch is requested and the module uses the
    generic forward pass, the encoder is run a single time and only the decoder is re-run for
    every batch, i.e., all batches share the same posterior sample of the latent variables.
    Otherwise, a full forward pass is performed for every batch.
    """
    if generative_kwargs_fn is None:

        def generative_kwargs_fn(batch):
            return {"transform_batch": batch}

    if encode_once and len(transform_batch) > 1 and _uses_generic_forward(module):
        from scvi.module.base._decorators import _move_data_to_device

        tensors = _move_data_to_device(tensors, module.device)
        inference_inputs = module._get_inference_input(tensors)
        inference_outputs = module.inference(**inference_inputs, n_samples=n_samples)
        for batch in transform_batch:
            generative_inputs = module._get_generative_input(tensors, inference_outputs)
            generative_outputs = module.generative(
                **generative_inputs, **generative_kwargs_fn(batch)
            )
            yield inference_outputs, generative_outputs
    else:
        for batch in transform_batch:
            yield module.forward(
                tensors=tensors,
                inference_kwargs={"n_samples": n_samples},
                generative_kwargs=generative_kwargs_fn(batch),
                compute_loss=False,
            )
