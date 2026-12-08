from __future__ import annotations

import logging
import os
import warnings
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import torch
import xarray as xr
from torch.distributions import Independent
from tqdm import tqdm

from scvi import REGISTRY_KEYS, settings
from scvi.data import AnnDataManager, fields
from scvi.data._constants import _MODEL_NAME_KEY
from scvi.data._utils import _validate_adata_dataloader_input
from scvi.distributions._utils import DistributionConcatenator
from scvi.external.mrvi._module import MRVAE
from scvi.external.mrvi._types import MRVIReduction
from scvi.model._utils import _get_batch_code_from_category
from scvi.model.base import (
    ArchesMixin,
    BaseMinifiedModeModelClass,
    EmbeddingMixin,
    RNASeqMixin,
    UnsupervisedTrainingMixin,
    VAEMixin,
)
from scvi.model.base._constants import SAVE_KEYS
from scvi.train._config import merge_kwargs
from scvi.utils import setup_anndata_dsp, track
from scvi.utils._docstrings import de_dsp, devices_dsp

if TYPE_CHECKING:
    from collections.abc import Iterator
    from typing import Literal

    import numpy.typing as npt
    from anndata import AnnData
    from lightning import LightningDataModule
    from torch import Tensor
    from torch.distributions import Distribution

    from scvi._types import AnnOrMuData, Number

logger = logging.getLogger(__name__)


# Upper bound on the number of elements of the temporaries used for the aggregated-posterior
# log-probabilities (``n_query_cells * n_components`` per chunk).
_LOG_PROB_CHUNK_ELEMENTS = 2**24

# Upper bound on the number of rows (``mc_samples * n_counterfactual_samples * n_cells``) pushed
# through the ``u`` to ``z`` encoder in a single pass when computing counterfactuals.
_COUNTERFACTUAL_MAX_ROWS = 2**18

_DEFAULT_REDUCTION_FN = MRVIReduction.__dataclass_fields__["fn"].default


def _is_out_of_memory_error(err: BaseException) -> bool:
    """Whether ``err`` is an accelerator / host out-of-memory error."""
    oom_cls = getattr(torch, "OutOfMemoryError", None)
    if oom_cls is not None and isinstance(err, oom_cls):
        return True
    return isinstance(err, RuntimeError) and "out of memory" in str(err).lower()


def _counterfactual_chunk_size(use_vmap: bool, n_cells: int, mc_samples: int | None) -> int:
    """Number of counterfactual samples to evaluate per pass.

    ``use_vmap=False`` processes one counterfactual sample at a time (lowest memory). Otherwise,
    as many samples as fit in ``_COUNTERFACTUAL_MAX_ROWS`` rows are processed together.
    """
    if not use_vmap:
        return 1
    rows_per_sample = max(n_cells, 1) * max(mc_samples or 1, 1)
    return max(_COUNTERFACTUAL_MAX_ROWS // rows_per_sample, 1)


def _is_on_device_reduction(reduction: MRVIReduction) -> bool:
    """Grouped reductions with the default ``fn`` are plain per-group averages.

    Those are accumulated on the model device; reductions with a user-supplied ``fn`` go through
    :class:`~xarray.DataArray` objects.
    """
    return reduction.group_by is not None and reduction.fn is _DEFAULT_REDUCTION_FN


def _component_log_probs(u: Tensor, loc: Tensor, scale: Tensor) -> Tensor:
    """Log-density of ``u`` under each diagonal Gaussian ``N(loc_k, scale_k)``.

    Closed form of ``Independent(Normal(loc, scale), 1).log_prob(u.unsqueeze(-2))`` that avoids
    the ``(n_query, n_components, n_dim)`` temporary. Computed in double precision where the
    device supports it, since the expanded quadratic form is prone to cancellation.

    Parameters
    ----------
    u
        Query points of shape ``(n_query, n_dim)``.
    loc
        Component means of shape ``(n_components, n_dim)``.
    scale
        Component scales of shape ``(n_components, n_dim)``.

    Returns
    -------
    Tensor of shape ``(n_query, n_components)`` with the dtype of ``u``.
    """
    out_dtype = u.dtype
    n_dim = u.shape[-1]
    if u.device.type == "mps":
        # No float64 on MPS: fall back to the direct (broadcast) formula.
        quad = (((u.unsqueeze(-2) - loc) / scale) ** 2).sum(-1)
        log_det = scale.log().sum(-1)
    else:
        u, loc, scale = u.double(), loc.double(), scale.double()
        inv_var = scale.pow(-2)
        quad = (
            (u**2) @ inv_var.T - 2.0 * (u @ (loc * inv_var).T) + (loc**2 * inv_var).sum(-1)
        ).clamp_(min=0.0)
        log_det = scale.log().sum(-1)
    log_prob = -0.5 * quad - log_det - 0.5 * n_dim * float(np.log(2 * np.pi))
    return log_prob.to(out_dtype)


DEFAULT_TRAIN_KWARGS = {
    "max_epochs": 100,
    "early_stopping": True,
    "early_stopping_patience": 15,
    "check_val_every_n_epoch": 1,
    "batch_size": 256,
    "train_size": 0.9,
    "gradient_clip_val": 40,
    "plan_kwargs": {
        "lr": 2e-3,
        "n_epochs_kl_warmup": 20,
        "eps": 1e-8,
        "weight_decay": 1e-8,
    },
}


class MRVI(
    EmbeddingMixin,
    RNASeqMixin,
    VAEMixin,
    ArchesMixin,
    UnsupervisedTrainingMixin,
    BaseMinifiedModeModelClass,
):
    """Multi-resolution Variational Inference (MrVI) :cite:p:`Boyeau24`.

    Parameters
    ----------
    adata
        AnnData object that has been registered via :meth:`~scvi.external.MRVI.setup_anndata`.
    n_latent
        Dimensionality of the latent space for ``z``.
    n_latent_u
        Dimensionality of the latent space for ``u``.
    encoder_n_hidden
        Number of nodes per hidden layer in the encoder.
    encoder_n_layers
        Number of hidden layers in the encoder.
    z_u_prior
        Whether to use a prior for ``z_u``.
    z_u_prior_scale
        Scale of the prior for the difference between ``z`` and ``u``.
    u_prior_scale
        Scale of the prior for ``u``.
    u_prior_mixture
        Whether to use a mixture model for the ``u`` prior.
    u_prior_mixture_k
        Number of components in the mixture model for the ``u`` prior.
    learn_z_u_prior_scale
        Whether to learn the scale of the ``z`` and ``u`` difference prior during training.
    laplace_scale
        Scale parameter for the Laplace distribution in the decoder.
    scale_observations
        Whether to scale loss by the number of observations per sample.
    px_kwargs
        Keyword args for ``DecoderZXAttention``.
    qz_kwargs
        Keyword args for ``EncoderUZ``.
    qu_kwargs
        Keyword args for ``EncoderXU``.

    Notes
    -----
    See further usage examples in the following tutorial:

    1. :doc:`/tutorials/notebooks/scrna/MrVI_tutorial`

    See the user guide for this model:

    1. :doc:`/user_guide/models/mrvi`

    See Also
    --------
    :class:`~scvi.external.mrvi.MRVAE`
    """

    _module_cls = MRVAE

    def __init__(self, adata: AnnData | None = None, registry: dict | None = None, **model_kwargs):
        super().__init__(adata, registry)

        n_batch = self.summary_stats.n_batch
        n_labels = self.summary_stats.n_labels
        n_sample = self.summary_stats.n_sample

        if adata is not None:
            self.update_sample_info(adata)
            self.sample_key = self.adata_manager.get_state_registry(
                REGISTRY_KEYS.SAMPLE_KEY
            ).original_key
            self.sample_order = self.adata_manager.get_state_registry(
                REGISTRY_KEYS.SAMPLE_KEY
            ).categorical_mapping
            self.n_obs_per_sample = torch.Tensor(
                adata.obs._scvi_sample.value_counts().sort_index().values
            )
        else:
            self.sample_key = self.registry["field_registries"][f"{REGISTRY_KEYS.SAMPLE_KEY}"][
                "state_registry"
            ]["original_key"]
            self.sample_order = self.registry["field_registries"][f"{REGISTRY_KEYS.SAMPLE_KEY}"][
                "state_registry"
            ]["categorical_mapping"]
            self.n_obs_per_sample = self.registry["field_registries"][
                f"{REGISTRY_KEYS.SAMPLE_KEY}"
            ]["n_obs_per_sample"]["n_obs_per_sample"]

        self.module = self._module_cls(
            n_input=self.summary_stats.n_vars,
            n_sample=n_sample,
            n_batch=n_batch,
            n_labels=n_labels,
            n_obs_per_sample=self.n_obs_per_sample,
            **model_kwargs,
        )
        self.init_params_ = self._get_init_params(locals())

    @classmethod
    @setup_anndata_dsp.dedent
    def setup_anndata(
        cls,
        adata: AnnData,
        layer: str | None = None,
        sample_key: str | None = None,
        batch_key: str | None = None,
        labels_key: str | None = None,
        **kwargs,
    ):
        """%(summary)s.

        Parameters
        ----------
        %(param_adata)s
        %(param_layer)s
        %(param_sample_key)s
        %(param_batch_key)s
        %(param_labels_key)s
        **kwargs
            Additional keyword arguments passed into
            :meth:`~scvi.data.AnnDataManager.register_fields`.
        """
        setup_method_args = cls._get_setup_method_args(**locals())
        # Add the index for batched computation of local statistics.
        adata.obs["_indices"] = np.arange(adata.n_obs).astype(int)
        anndata_fields = [
            fields.LayerField(REGISTRY_KEYS.X_KEY, layer, is_count_data=True),
            fields.CategoricalObsField(REGISTRY_KEYS.SAMPLE_KEY, sample_key),
            fields.CategoricalObsField(REGISTRY_KEYS.BATCH_KEY, batch_key),
            fields.CategoricalObsField(REGISTRY_KEYS.LABELS_KEY, labels_key),
            fields.NumericalObsField(REGISTRY_KEYS.INDICES_KEY, "_indices"),
        ]

        adata_manager = AnnDataManager(fields=anndata_fields, setup_method_args=setup_method_args)
        adata_manager.register_fields(adata, **kwargs)
        cls.register_manager(adata_manager)

    @classmethod
    @devices_dsp.dedent
    def load(
        cls,
        dir_path: str,
        adata: AnnOrMuData | None = None,
        accelerator: str = "auto",
        device: int | str = "auto",
        prefix: str | None = None,
        backup_url: str | None = None,
        datamodule: LightningDataModule | None = None,
    ):
        """Instantiate a model from the saved output.

        Parameters
        ----------
        dir_path
            Path to saved outputs.
        adata
            AnnData organized in the same way as data used to train model.
            It is not necessary to run setup_anndata,
            as AnnData is validated against the saved `scvi` setup dictionary.
            If None, will check for and load anndata saved with the model.
            If False, will load the model without AnnData.
        %(param_accelerator)s
        %(param_device)s
        prefix
            Prefix of saved file names.
        backup_url
            URL to retrieve saved outputs from if not present on disk.
        datamodule
            ``EXPERIMENTAL`` A :class:`~lightning.pytorch.core.LightningDataModule` instance to use
            for training in place of the default :class:`~scvi.dataloaders.DataSplitter`. Can only
            be passed in if the model was not initialized with :class:`~anndata.AnnData`.

        Returns
        -------
        Model with loaded state dictionaries.

        Examples
        --------
        >>> model = ModelClass.load(save_path, adata)
        >>> model.get_....
        """
        registry = peek_loaded_model_registry(dir_path, prefix)
        model_name = registry.get(_MODEL_NAME_KEY, None)

        if model_name == "TorchMRVI" or model_name == "MRVI":
            warnings.warn(
                "MRVI model is being loaded with PyTorch backend",
                UserWarning,
                stacklevel=settings.warnings_stacklevel,
            )

            return super().load(
                dir_path,
                adata=adata,
                accelerator=accelerator,
                device=device,
                prefix=prefix,
                backup_url=backup_url,
                datamodule=datamodule,
                allowed_classes_names_list=["TorchMRVI", "MRVI"],
            )
        else:
            raise ValueError("Unknown backend . Use 'torch' MRVI.")

    @devices_dsp.dedent
    def train(
        self,
        max_epochs: int | None = None,
        accelerator: str | None = "auto",
        devices: int | list[int] | str = "auto",
        train_size: float | None = None,
        validation_size: float | None = None,
        batch_size: int = 128,
        early_stopping: bool = False,
        plan_kwargs: dict | None = None,
        datamodule=None,
        **trainer_kwargs,
    ):
        """Train the model.

        Parameters
        ----------
        max_epochs
            Maximum number of epochs to train the model. The actual number of epochs may be less if
            early stopping is enabled. If ``None``, defaults to a heuristic based on
            :func:`~scvi.model.get_max_epochs_heuristic`.
        %(param_accelerator)s
        %(param_devices)s
        train_size
            Size of the training set in the range ``[0.0, 1.0]``.
        validation_size
            Size of the validation set. If ``None``, defaults to ``1 - train_size``. If
            ``train_size + validation_size < 1``, the remaining cells belong to a test set.
        batch_size
            Minibatch size to use during training.
        early_stopping
            Perform early stopping. Additional arguments can be passed in through ``**kwargs``.
            See :class:`~scvi.train.Trainer` for further options.
        plan_kwargs
            Additional keyword arguments passed into :class:`~scvi.train.TrainingPlan`.
        datamodule
            ``EXPERIMENTAL`` A :class:`~lightning.pytorch.core.LightningDataModule` instance to use
            for training in place of the default :class:`~scvi.dataloaders.DataSplitter`.
        **trainer_kwargs
            Additional keyword arguments passed into :class:`~scvi.train.Trainer`.
        """
        from copy import deepcopy

        train_kwargs = {
            "max_epochs": max_epochs,
            "accelerator": accelerator,
            "devices": devices,
            "train_size": train_size,
            "validation_size": validation_size,
            "batch_size": batch_size,
            "early_stopping": early_stopping,
            "datamodule": datamodule,
            **trainer_kwargs,
        }
        train_kwargs = dict(deepcopy(DEFAULT_TRAIN_KWARGS), **train_kwargs)
        plan_kwargs = merge_kwargs(None, plan_kwargs, name="plan")
        train_kwargs["plan_kwargs"] = dict(
            deepcopy(DEFAULT_TRAIN_KWARGS["plan_kwargs"]), **plan_kwargs
        )

        super().train(**train_kwargs)

        if datamodule is not None and not hasattr(self, "sample_info"):
            inference_dataloader = getattr(datamodule, "inference_dataloader", None)
            if inference_dataloader is not None:
                self.update_sample_info(dataloader=inference_dataloader())

    @torch.inference_mode()
    def get_latent_representation(
        self,
        adata: AnnData | None = None,
        indices: npt.ArrayLike | None = None,
        batch_size: int | None = None,
        use_mean: bool = True,
        give_z: bool = False,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
    ) -> npt.NDArray:
        """Compute the latent representation of the data.

        Parameters
        ----------
        adata
            AnnData object to use. Defaults to the AnnData object used to initialize the model.
        indices
            Indices of cells to use.
        batch_size
            Batch size to use for computing the latent representation.
        use_mean
            Whether to use the mean of the distribution as the latent representation.
        give_z
            Whether to return the z latent representation or the u latent representation.
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.

        Returns
        -------
        The latent representation of the data.
        """
        self._check_if_trained(warn=False)
        _validate_adata_dataloader_input(self, adata, dataloader)
        if dataloader is None:
            adata = self._validate_anndata(adata)
            dataloader = self._make_data_loader(
                adata=adata,
                indices=indices,
                batch_size=batch_size,
            )
        else:
            for param in [indices, batch_size]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )
        us = []
        zs = []

        for tensors in dataloader:
            inference_inputs = self.module._get_inference_input(tensors)
            inference_inputs["use_mean"] = use_mean
            outputs = self.module.inference(**inference_inputs)

            if give_z:
                zs.append(outputs["z"].detach().cpu())
            else:
                us.append(outputs["u"].detach().cpu())

        if give_z:
            return np.concatenate(zs, axis=0)
        else:
            return np.concatenate(us, axis=0)

    @torch.inference_mode()
    def compute_local_statistics(
        self,
        reductions: list[MRVIReduction],
        adata: AnnData | None = None,
        indices: npt.ArrayLike | None = None,
        batch_size: int | None = None,
        use_vmap: Literal["auto", True, False] = "auto",
        norm: str = "l2",
        mc_samples: int = 10,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
    ) -> xr.Dataset:
        """Compute local statistics from counterfactual sample representations.

        Local statistics are reductions over either the local counterfactual latent representations
        or the resulting local sample distance matrices. For a large number of cells and/or
        samples, this method can avoid scalability issues by grouping over cell-level covariates.

        Parameters
        ----------
        reductions
            List of reductions to compute over local counterfactual sample representations.
        adata
            AnnData object to use.
        indices
            Indices of cells to use.
        batch_size
            Batch size to use for computing the local statistics.
        use_vmap
            Whether to use vmap to compute the local statistics. If "auto", vmap will be used if
            the number of samples is less than 500.
        norm
            Norm to use for computing the distances.
        mc_samples
            Number of Monte Carlo samples to use for computing the local statistics. Only applies
            if using sampled representations.
        """
        from scvi.external.mrvi._types import _parse_local_statistics_requirements

        use_vmap = use_vmap if use_vmap != "auto" else self.summary_stats.n_sample < 500

        if not reductions or len(reductions) == 0:
            raise ValueError("At least one reduction must be provided.")

        self._check_if_trained(warn=False)
        if dataloader is None:
            adata = self.adata if adata is None else adata
            # Hack to ensure new AnnDatas have indices.
            adata.obs["_indices"] = np.arange(adata.n_obs).astype(int)

            adata = self._validate_anndata(adata)
            scdl = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, iter_ndarray=True
            )
        else:
            if adata is None and self.adata is None:
                raise ValueError("Pass `adata` or an inference dataloader.")
            adata = self.adata if adata is None else adata
            if not hasattr(adata, "obs"):
                raise ValueError("Loader-based local statistics require an object with `obs`.")
            adata.obs["_indices"] = np.arange(len(adata.obs)).astype(int)
            scdl = dataloader
        n_sample = self.summary_stats.n_sample

        reqs = _parse_local_statistics_requirements(reductions)
        if reqs.needs_normalized_distances and norm != "l2":
            raise ValueError(f"Norm must be 'l2' when using normalized distances. Got {norm}.")

        # Grouped reductions with the default ``fn`` are accumulated on the model device. All
        # other reductions need the per-cell statistics as ``xarray`` objects on the host.
        device_reductions = [r for r in reductions if _is_on_device_reduction(r)]
        xr_inputs = {r.input for r in reductions if not _is_on_device_reduction(r)}
        group_codes = {}
        for r in device_reductions:
            if r.group_by not in group_codes:
                group_codes[r.group_by] = pd.factorize(adata.obs[r.group_by])
        device_sums = {}
        device_seen = {}

        cf_sample_ids = torch.arange(n_sample)

        def counterfactual_z(
            x: torch.Tensor,
            sample_index: torch.Tensor,
            use_mean: bool,
            mc_samples: int | None = None,
        ) -> torch.Tensor:
            try:
                return self.module.inference_counterfactual(
                    x,
                    sample_index,
                    cf_sample_ids,
                    mc_samples=mc_samples,
                    use_mean=use_mean,
                    # ``use_vmap=True``: many counterfactual samples per pass (fast, memory
                    # hungry). ``use_vmap=False``: one counterfactual sample at a time. Either
                    # way the encoder from ``x`` to ``u`` runs once per minibatch.
                    chunk_size=_counterfactual_chunk_size(
                        use_vmap, x.shape[0], None if use_mean else mc_samples
                    ),
                )["z"]
            except RuntimeError as e:
                if use_vmap and _is_out_of_memory_error(e):
                    raise RuntimeError("Out of memory. Try setting use_vmap=False.") from e
                raise

        ungrouped_data_arrs = {}
        grouped_data_arrs = {}
        for ur in reqs.ungrouped_reductions:
            ungrouped_data_arrs[ur.name] = []
        for gr in reqs.grouped_reductions:
            grouped_data_arrs[gr.name] = {}  # Will map group category to running the group sum.

        sample_order = self.sample_order[:n_sample]
        batch_cursor = 0
        for tensor in tqdm(scdl):
            n_cells = tensor[REGISTRY_KEYS.X_KEY].shape[0]
            if REGISTRY_KEYS.INDICES_KEY in tensor:
                indices = tensor[REGISTRY_KEYS.INDICES_KEY].astype(int).flatten()
            else:
                indices = np.arange(batch_cursor, batch_cursor + n_cells)
            batch_cursor += n_cells
            inf_inputs = self.module._get_inference_input(
                tensor,
            )
            x = torch.as_tensor(inf_inputs["x"], device=self.device)
            sample_index = torch.as_tensor(inf_inputs["sample_index"], device=self.device)
            cell_names = adata.obs_names[indices].values

            # Per-cell statistics on the model device, keyed by reduction input.
            stats = {}

            if reqs.needs_mean_representations:
                mean_zs_ = counterfactual_z(x, sample_index, use_mean=True)
                stats["mean_representations"] = mean_zs_  # (n_cells, n_samples, n_latent)
                if "mean_representations" in xr_inputs:
                    mean_zs = xr.DataArray(
                        mean_zs_.detach().cpu().numpy(),
                        dims=["cell_name", "sample", "latent_dim"],
                        coords={
                            "cell_name": cell_names,
                            "sample": sample_order,
                        },
                        name="sample_representations",
                    )
            if reqs.needs_sampled_representations:
                sampled_zs_ = counterfactual_z(
                    x, sample_index, use_mean=False, mc_samples=mc_samples
                )  # (n_mc_samples, n_cells, n_samples, n_latent)
                sampled_zs_ = sampled_zs_.permute((1, 0, 2, 3))
                stats["sampled_representations"] = sampled_zs_
                if "sampled_representations" in xr_inputs:
                    sampled_zs = xr.DataArray(
                        sampled_zs_.detach().cpu().numpy(),
                        dims=["cell_name", "mc_sample", "sample", "latent_dim"],
                        coords={
                            "cell_name": cell_names,
                            "sample": sample_order,
                        },
                        name="sample_representations",
                    )

            if reqs.needs_mean_distances:
                mean_dists_ = self._pairwise_distances(mean_zs_, norm=norm)
                stats["mean_distances"] = mean_dists_
                if "mean_distances" in xr_inputs:
                    mean_dists = self._distances_to_xarray(mean_dists_, cell_names)

            if reqs.needs_sampled_distances or reqs.needs_normalized_distances:
                sampled_dists_ = self._pairwise_distances(sampled_zs_, norm=norm)
                stats["sampled_distances"] = sampled_dists_
                if xr_inputs & {"sampled_distances", "normalized_distances"}:
                    sampled_dists = self._distances_to_xarray(sampled_dists_, cell_names)

                if reqs.needs_normalized_distances:
                    (
                        normalization_means,
                        normalization_vars,
                    ) = self._compute_local_baseline_dists(
                        tensor, mc_samples=mc_samples, return_numpy=False
                    )  # both are shape (n_cells,)
                    stats["normalized_distances"] = (
                        (sampled_dists_ - normalization_means.reshape(-1, 1, 1, 1))
                        / (normalization_vars.reshape(-1, 1, 1, 1) ** 0.5)
                    ).mean(dim=1)  # (n_cells, n_samples, n_samples)
                    if "normalized_distances" in xr_inputs:
                        normalization_means = normalization_means.cpu().numpy()
                        normalization_vars = normalization_vars.cpu().numpy()
                        normalized_dists = (
                            (sampled_dists - normalization_means.reshape(-1, 1, 1, 1))
                            / (normalization_vars.reshape(-1, 1, 1, 1) ** 0.5)
                        ).mean(dim="mc_sample")  # (n_cells, n_samples, n_samples)

            # Compute each reduction
            for r in reductions:
                if r.input not in stats:
                    raise ValueError(f"Unknown reduction input: {r.input}")

                if _is_on_device_reduction(r):
                    values = stats[r.input]
                    codes, uniques = group_codes[r.group_by]
                    batch_codes = torch.as_tensor(codes[indices], device=values.device)
                    valid = batch_codes >= 0
                    if r.name not in device_sums:
                        device_sums[r.name] = torch.zeros(
                            (len(uniques), *values.shape[1:]),
                            dtype=values.dtype,
                            device=values.device,
                        )
                        device_seen[r.name] = np.zeros(len(uniques), dtype=bool)
                    device_sums[r.name].index_add_(0, batch_codes[valid], values[valid])
                    device_seen[r.name][codes[indices][codes[indices] >= 0]] = True
                    continue

                if r.input == "mean_representations":
                    inputs = mean_zs
                elif r.input == "sampled_representations":
                    inputs = sampled_zs
                elif r.input == "mean_distances":
                    inputs = mean_dists
                elif r.input == "sampled_distances":
                    inputs = sampled_dists
                else:
                    inputs = normalized_dists

                outputs = r.fn(inputs)

                if r.group_by is not None:
                    group_by = adata.obs[r.group_by].iloc[indices]
                    group_by_cats = group_by.unique()
                    for cat in group_by_cats:
                        cat_summed_outputs = outputs.sel(
                            cell_name=cell_names[group_by == cat]
                        ).sum(dim="cell_name")
                        cat_summed_outputs = cat_summed_outputs.assign_coords(
                            {f"{r.group_by}_name": cat}
                        )
                        if cat not in grouped_data_arrs[r.name]:
                            grouped_data_arrs[r.name][cat] = cat_summed_outputs
                        else:
                            grouped_data_arrs[r.name][cat] += cat_summed_outputs
                else:
                    ungrouped_data_arrs[r.name].append(outputs)

        # Wrap the on-device group sums into the same per-category DataArrays the xarray path
        # produces.
        for r in device_reductions:
            if r.name not in device_sums:
                continue
            _, uniques = group_codes[r.group_by]
            sums = device_sums[r.name].cpu().numpy()
            if r.input in ("mean_representations", "sampled_representations"):
                dims = ["sample", "latent_dim"]
                coords = {"sample": sample_order}
                name = "sample_representations"
                if r.input == "sampled_representations":
                    dims = ["mc_sample", *dims]
            else:
                dims = ["sample_x", "sample_y"]
                coords = {"sample_x": sample_order, "sample_y": sample_order}
                name = "sample_distances"
                if r.input == "sampled_distances":
                    dims = ["mc_sample", *dims]
                    coords = {"mc_sample": np.arange(sums.shape[1]), **coords}
                # index_add_ on CUDA accumulates in a nondeterministic order, so [i, j] and
                # [j, i] can drift apart in the last bits; restore exact symmetry.
                sums = 0.5 * (sums + np.swapaxes(sums, -1, -2))
            for i, cat in enumerate(uniques):
                if device_seen[r.name][i]:
                    grouped_data_arrs[r.name][cat] = xr.DataArray(
                        sums[i], dims=dims, coords=coords, name=name
                    ).assign_coords({f"{r.group_by}_name": cat})

        # Combine all outputs.
        final_data_arrs = {}
        for ur_name, ur_outputs in ungrouped_data_arrs.items():
            final_data_arrs[ur_name] = xr.concat(ur_outputs, dim="cell_name")

        for gr in reqs.grouped_reductions:
            group_by = adata.obs[gr.group_by]
            group_by_counts = group_by.value_counts()
            averaged_grouped_data_arrs = []
            for cat, count in group_by_counts.items():
                averaged_grouped_data_arrs.append(grouped_data_arrs[gr.name][cat] / count)
            final_data_arr = xr.concat(averaged_grouped_data_arrs, dim=f"{gr.group_by}_name")
            final_data_arrs[gr.name] = final_data_arr

        return xr.Dataset(data_vars=final_data_arrs)

    def _compute_local_baseline_dists(
        self, batch: dict, mc_samples: int = 250, return_numpy: bool = True
    ) -> tuple[npt.NDArray, npt.NDArray] | tuple[torch.Tensor, torch.Tensor]:
        """
        Approximate the distributions used as baselines for normalizing the local sample distances.

        Approximates the means and variances of the Euclidean distance between two samples of
        the z latent representation for the original sample for each cell in ``adata``.

        Reference: https://www.overleaf.com/read/mhdxcrknzxpm.

        Parameters
        ----------
        batch
            Batch of data to compute the local sample representation for.
        mc_samples
            Number of Monte Carlo samples to use for computing the local baseline distributions.
        return_numpy
            Whether to return NumPy arrays (default) or tensors on the model device.
        """
        mc_samples_per_cell = (
            mc_samples * 2
        )  # need double for pairs of samples to compute distance between

        kwargs = self.module._get_inference_input(batch)
        kwargs.update({"use_mean": False, "mc_samples": mc_samples_per_cell})
        outputs = self.module.inference(**kwargs)

        z = outputs["z"]
        first_half_z, second_half_z = z[:mc_samples], z[mc_samples:]
        l2_dists = torch.sqrt(torch.sum((first_half_z - second_half_z) ** 2, axis=2)).T

        means, variances = torch.mean(l2_dists, axis=1), torch.var(l2_dists, axis=1)
        if return_numpy:
            return means.detach().cpu().numpy(), variances.detach().cpu().numpy()
        return means.detach(), variances.detach()

    @staticmethod
    def _pairwise_distances(
        reps: torch.Tensor, norm: Literal["l2", "l1", "linf"] = "l2"
    ) -> torch.Tensor:
        """Pairwise distances between the sample representations of each cell.

        ``reps`` has shape ``(..., n_samples, n_latent)``; the output has shape
        ``(..., n_samples, n_samples)``. Unlike an explicit pairwise-difference tensor, this
        never materializes ``(..., n_samples, n_samples, n_latent)``.
        """
        if norm not in ("l2", "l1", "linf"):
            raise ValueError(f"`norm` {norm} not supported")
        if reps.device.type == "mps":
            delta_mat = reps.unsqueeze(-2) - reps.unsqueeze(-3)
            if norm == "l2":
                return torch.sqrt((delta_mat**2).sum(-1))
            if norm == "l1":
                return torch.abs(delta_mat).sum(-1)
            return torch.abs(delta_mat).amax(-1)
        p = {"l2": 2.0, "l1": 1.0, "linf": float("inf")}[norm]
        # The exact (non matrix-multiplication) mode matches the pairwise-difference formula
        # to float precision.
        dists = torch.cdist(reps, reps, p=p, compute_mode="donot_use_mm_for_euclid_dist")
        # cdist on CUDA does not guarantee d[i, j] == d[j, i] bit-for-bit; restore exact
        # symmetry (and a zero diagonal) so downstream consumers such as
        # scipy.spatial.distance.squareform accept the matrices.
        dists = 0.5 * (dists + dists.transpose(-1, -2))
        dists.diagonal(dim1=-2, dim2=-1).zero_()
        return dists

    def _distances_to_xarray(
        self, dists: torch.Tensor | npt.NDArray, cell_names: npt.ArrayLike
    ) -> xr.DataArray:
        """Wrap per-cell sample distance matrices into a labelled DataArray."""
        if isinstance(dists, torch.Tensor):
            dists = dists.detach().cpu().numpy()
        sample_order = self.sample_order[: dists.shape[-1]]
        if dists.ndim == 3:
            return xr.DataArray(
                dists,
                dims=["cell_name", "sample_x", "sample_y"],
                coords={
                    "cell_name": cell_names,
                    "sample_x": sample_order,
                    "sample_y": sample_order,
                },
                name="sample_distances",
            )
        # Case with sampled representations
        return xr.DataArray(
            dists,
            dims=["cell_name", "mc_sample", "sample_x", "sample_y"],
            coords={
                "cell_name": cell_names,
                "mc_sample": np.arange(dists.shape[1]),
                "sample_x": sample_order,
                "sample_y": sample_order,
            },
            name="sample_distances",
        )

    def _compute_distances_from_representations(
        self,
        reps: torch.Tensor,
        cell_names: torch.Tensor,
        norm: Literal["l2", "l1", "linf"] = "l2",
        return_numpy: bool = True,
    ) -> xr.DataArray:
        dists = self._pairwise_distances(reps, norm=norm)
        if return_numpy:
            dists = dists.detach().cpu().numpy()
        return self._distances_to_xarray(dists, cell_names)

    @torch.inference_mode()
    def get_local_sample_representation(
        self,
        adata: AnnData | None = None,
        indices: npt.ArrayLike | None = None,
        batch_size: int = 256,
        use_mean: bool = True,
        use_vmap: Literal["auto", True, False] = "auto",
    ) -> xr.DataArray:
        """Compute the local sample representation of the cells in the ``adata`` object.

        For each cell, it returns a matrix of size ``(n_sample, n_features)``.

        Parameters
        ----------
        adata
            AnnData object to use for computing the local sample representation.
        batch_size
            Batch size to use for computing the local sample representation.
        use_mean
            Whether to use the mean of the latent representation as the local sample
            representation.
        use_vmap
            Whether to use vmap for computing the local sample representation.
            Disabling vmap can be useful if running out of memory on a GPU.
        """
        reductions = [
            MRVIReduction(
                name="sample_representations",
                input="mean_representations" if use_mean else "sampled_representations",
                fn=lambda x: x,
                group_by=None,
            )
        ]
        return self.compute_local_statistics(
            reductions,
            adata=adata,
            indices=indices,
            batch_size=batch_size,
            use_vmap=use_vmap,
        ).sample_representations

    @torch.inference_mode()
    def get_local_sample_distances(
        self,
        adata: AnnData | None = None,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
        batch_size: int = 256,
        use_mean: bool = True,
        normalize_distances: bool = False,
        use_vmap: Literal["auto", True, False] = "auto",
        groupby: list[str] | str | None = None,
        keep_cell: bool = True,
        norm: str = "l2",
        mc_samples: int = 10,
    ) -> xr.Dataset:
        """Compute local sample distances.

        Computes cell-specific distances between samples, of size ``(n_sample, n_sample)``,
        stored as a Dataset, with variable name ``"cell"``, of size
        ``(n_cell, n_sample, n_sample)``. If in addition, ``groupby`` is provided, distances are
        also aggregated by group. In this case, the group-specific distances
        via the group name key.

        Parameters
        ----------
        adata
            AnnData object to use for computing the local sample representation.
        dataloader
            Inference dataloader to materialize when the model was initialized without AnnData.
        batch_size
            Batch size to use for computing the local sample representation.
        use_mean
            Whether to use the mean of the latent representation as the local sample
            representation.
        normalize_distances
            Whether to normalize the local sample distances. Normalizes by the standard deviation
            of the original intra-sample distances. Only works with ``use_mean=False``.
        use_vmap
            Whether to use vmap for computing the local sample representation. Disabling vmap can
            be useful if running out of memory on a GPU.
        groupby
            List of categorical keys or single key of the anndata that is used to group the cells.
        keep_cell
            Whether to keep the original cell sample-sample distance matrices.
        norm
            Norm to use for computing the local sample distances.
        mc_samples
            Number of Monte Carlo samples to use for computing the local sample distances. Only
            relevant if ``use_mean=False``.
        """
        use_vmap = "auto" if use_vmap == "auto" else use_vmap

        if adata is None and self.adata is None:
            if dataloader is None:
                raise ValueError("Pass `adata` or an inference dataloader.")
            from types import SimpleNamespace

            obs_df = self._collect_obs_from_dataloader(dataloader)
            obs_df["_indices"] = np.arange(len(obs_df)).astype(int)
            adata = SimpleNamespace(
                obs=obs_df,
                obs_names=pd.Index(np.arange(len(obs_df)).astype(str)),
                var_names=np.asarray(self.get_var_names()),
                n_obs=len(obs_df),
                shape=(len(obs_df), len(self.get_var_names())),
            )

        input = "mean_distances" if use_mean else "sampled_distances"
        if normalize_distances:
            if use_mean:
                warnings.warn(
                    "Normalizing distances uses sampled distances. Ignoring ``use_mean``.",
                    UserWarning,
                    stacklevel=2,
                )
            input = "normalized_distances"
        if groupby and not isinstance(groupby, list):
            groupby = [groupby]

        reductions = []
        if not keep_cell and not groupby:
            raise ValueError("Undefined computation because not keep_cell and no groupby.")
        if keep_cell:
            reductions.append(
                MRVIReduction(
                    name="cell",
                    input=input,
                    fn=lambda x: x,
                )
            )
        if groupby:
            for groupby_key in groupby:
                reductions.append(
                    MRVIReduction(
                        name=groupby_key,
                        input=input,
                        group_by=groupby_key,
                    )
                )
        return self.compute_local_statistics(
            reductions,
            adata=adata,
            batch_size=batch_size,
            use_vmap=use_vmap,
            norm=norm,
            mc_samples=mc_samples,
            dataloader=dataloader,
        )

    @torch.inference_mode()
    def get_aggregated_posterior(
        self,
        adata: AnnData | None = None,
        sample: str | int | None = None,
        indices: npt.ArrayLike | None = None,
        batch_size: int = 256,
    ) -> Distribution:
        """Computes the aggregated posterior over the ``u`` latent representations.

        For the specified samples, it computes the aggregated posterior over the ``u`` latent
        representations. Returns a NumPyro MixtureSameFamily distribution.

        Parameters
        ----------
        adata
            AnnData object to use. Defaults to the AnnData object used to initialize the model.
        sample
            Name or index of the sample to filter on. If ``None``, uses all cells.
        indices
            Indices of cells to use.
        batch_size
            Batch size to use for computing the latent representation.

        Returns
        -------
        A mixture distribution of the aggregated posterior.
        """
        from torch.distributions import (
            Categorical,
            MixtureSameFamily,
            Normal,
        )

        self._check_if_trained(warn=False)
        adata = self._validate_anndata(adata)
        if indices is None:
            indices = np.arange(adata.n_obs)
        if sample is not None:
            indices = np.intersect1d(
                np.array(indices), np.where(adata.obs[self.sample_key] == sample)[0]
            )
        dataloader = self._make_data_loader(
            adata=adata, indices=indices, batch_size=batch_size, iter_ndarray=True
        )

        qu_locs = []
        qu_scales = []
        for tensor in dataloader:
            inference_inputs = self.module._get_inference_input(tensor)
            inference_inputs.update({"use_mean": True, "sample_index": tensor["ind_x"]})
            use_mean = inference_inputs.get("use_mean", False)

            inference_inputs = self.module._get_inference_input(tensor)
            inference_inputs["use_mean"] = use_mean
            outputs = self.module.inference(**inference_inputs)

            qu_locs.append(outputs["qu"].loc)
            qu_scales.append(outputs["qu"].scale)

        qu_loc = torch.cat(qu_locs, axis=0)  # n_cells x n_latent_u
        qu_scale = torch.cat(qu_scales, axis=0)  # n_cells x n_latent_u
        return MixtureSameFamily(
            Categorical(probs=torch.ones(qu_loc.shape[0], device=qu_loc.device) / qu_loc.shape[0]),
            Independent(Normal(qu_loc, qu_scale), 1),
        )

    @torch.inference_mode()
    def _get_u_posterior_params(
        self,
        adata: AnnData,
        indices: npt.ArrayLike | None = None,
        batch_size: int | None = None,
    ) -> tuple[Tensor, Tensor]:
        """Mean and scale of ``q(u | x)`` for the requested cells, on the model device."""
        dataloader = self._make_data_loader(
            adata=adata, indices=indices, batch_size=batch_size, iter_ndarray=True
        )
        locs, scales = [], []
        for tensors in dataloader:
            inference_inputs = self.module._get_inference_input(tensors)
            inference_inputs["use_mean"] = True
            qu = self.module.inference(**inference_inputs)["qu"]
            locs.append(qu.loc)
            scales.append(qu.scale)
        return torch.cat(locs, dim=0), torch.cat(scales, dim=0)

    @staticmethod
    @torch.inference_mode()
    def _aggregated_posterior_log_prob(
        u: Tensor,
        comp_loc: Tensor,
        comp_scale: Tensor,
        reduction: Literal["logmeanexp", "max"] = "logmeanexp",
        exclude_self: bool = False,
    ) -> Tensor:
        """Score ``u`` under the mixture of diagonal Gaussians ``N(comp_loc_k, comp_scale_k)``.

        Parameters
        ----------
        u
            Query points of shape ``(n_query, n_dim)``.
        comp_loc
            Component means of shape ``(n_components, n_dim)``.
        comp_scale
            Component scales of shape ``(n_components, n_dim)``.
        reduction
            ``"logmeanexp"`` gives the log-density of the uniform mixture, ``"max"`` the largest
            component log-density.
        exclude_self
            Ignore component ``i`` for query ``i`` (requires queries and components to be the
            same cells, in the same order).

        Returns
        -------
        Tensor of shape ``(n_query,)``. Temporaries are bounded by processing the queries in
        chunks.
        """
        n_query, n_comp = u.shape[0], comp_loc.shape[0]
        chunk = max(_LOG_PROB_CHUNK_ELEMENTS // max(n_comp, 1), 1)
        out = []
        for start in range(0, n_query, chunk):
            log_probs = _component_log_probs(u[start : start + chunk], comp_loc, comp_scale)
            if exclude_self:
                rows = torch.arange(log_probs.shape[0], device=log_probs.device)
                log_probs[rows, rows + start] = -float("inf")
            if reduction == "logmeanexp":
                out.append(torch.logsumexp(log_probs, dim=-1) - float(np.log(n_comp)))
            else:
                out.append(log_probs.max(dim=-1).values)
        if not out:
            return u.new_zeros((0,))
        return torch.cat(out)

    def differential_abundance(
        self,
        adata: AnnData | None = None,
        sample_cov_keys: list[str] | None = None,
        sample_subset: list[str] | None = None,
        compute_log_enrichment: bool = False,
        omit_original_sample: bool = True,
        batch_size: int = 128,
    ) -> xr.Dataset:
        """Compute the differential abundance between samples.

        Computes the logarithm of the ratio of the probabilities of each sample conditioned on the
        estimated aggregate posterior distribution of each cell.

        Parameters
        ----------
        adata
            The data object to compute the differential abundance for.
            If not given, the data object stored in the model is used.
        sample_cov_keys
            Keys for covariates (batch, etc.) that should also be taken into account
            when computing the differential abundance. At the moment, only discrete covariates are
            supported.
        sample_subset
            Only computes differential abundance for these sample labels.
        compute_log_enrichment
            Whether to compute the log enrichment scores for each covariate value.
        omit_original_sample
            If true, each cell's sample-of-origin is discarded to compute aggregate posteriors.
            Only relevant if sample_cov_keys is not None.
        batch_size
            Minibatch size for computing the differential abundance.

        Returns
        -------
        A dataset with data variables:

        * ``"log_probs"``: Array of shape ``(n_cells, n_samples)`` containing the log probabilities
            for each cell across samples.
        * ``"{cov_key}_log_probs"``: For each key in ``sample_cov_keys``, an array of shape
            ``(n_cells, _cov_values)`` containing the log probabilities for each cell across
            covariate values.
        """
        from pandas import DataFrame
        from scipy.special import logsumexp

        adata = self._validate_anndata(adata)

        if sample_cov_keys is not None:
            for key in sample_cov_keys:
                n_cov_values = len(adata.obs[key].unique())
                n_samples = len(adata.obs[self.sample_key].unique())
                if n_cov_values > n_samples / 2:
                    warnings.warn(
                        f"The covariate '{key}' does not seem to refer to a discrete key. "
                        f"It has {n_cov_values} unique values, which exceeds one half of the "
                        f"total samples ({n_samples}).",
                        UserWarning,
                        stacklevel=2,
                    )

        # One encoder pass gives the posterior of ``u`` for every cell; the aggregated posterior
        # of a sample is the uniform mixture over the posteriors of its cells.
        qu_loc, qu_scale = self._get_u_posterior_params(adata, batch_size=batch_size)

        unique_samples = adata.obs[self.sample_key].unique()
        sample_values = adata.obs[self.sample_key].to_numpy()
        log_probs = np.empty((adata.n_obs, len(unique_samples)), dtype=np.float32)
        for i, sample_name in enumerate(tqdm(unique_samples)):
            sample_idxs = torch.as_tensor(
                np.where(sample_values == sample_name)[0], device=qu_loc.device
            )
            log_probs[:, i] = (
                self._aggregated_posterior_log_prob(
                    qu_loc, qu_loc[sample_idxs], qu_scale[sample_idxs], reduction="logmeanexp"
                )
                .cpu()
                .numpy()
            )

        coords = {
            "cell_name": adata.obs_names.to_numpy(),
            "sample": unique_samples,
        }
        data_vars = {
            "log_probs": (["cell_name", "sample"], log_probs),
        }
        log_probs_arr = xr.Dataset(data_vars, coords=coords)

        if sample_cov_keys is None or len(sample_cov_keys) == 0:
            return log_probs_arr

        def aggregate_log_probs(log_probs, samples, omit_original_sample=False):
            sample_log_probs = log_probs.loc[
                {"sample": samples}
            ].values  # (n_cells, n_samples_in_group)
            if omit_original_sample:
                sample_one_hot = np.zeros((adata.n_obs, len(samples)))
                for i, sample in enumerate(samples):
                    sample_one_hot[adata.obs[self.sample_key] == sample, i] = 1
                log_probs_no_original = np.where(
                    sample_one_hot, -np.inf, sample_log_probs
                )  # virtually discards samples-of-origin from aggregate posteriors
                return logsumexp(log_probs_no_original, axis=1) - np.log(
                    (1 - sample_one_hot).sum(axis=1)
                )
            else:
                return logsumexp(sample_log_probs, axis=1) - np.log(sample_log_probs.shape[1])

        sample_cov_log_probs_map = {}
        sample_cov_log_enrichs_map = {}
        for sample_cov_key in sample_cov_keys:
            sample_cov_unique_values = self.sample_info[sample_cov_key].unique()
            per_val_log_probs = {}
            per_val_log_enrichs = {}
            for sample_cov_value in sample_cov_unique_values:
                cov_samples = (
                    self.sample_info[self.sample_info[sample_cov_key] == sample_cov_value]
                )[self.sample_key].to_numpy()
                if sample_subset is not None:
                    cov_samples = np.intersect1d(cov_samples, np.array(sample_subset))
                if len(cov_samples) == 0:
                    continue

                val_log_probs = aggregate_log_probs(
                    log_probs_arr.log_probs,
                    cov_samples,
                    omit_original_sample=omit_original_sample,
                )
                per_val_log_probs[sample_cov_value] = val_log_probs

                if compute_log_enrichment:
                    rest_samples = np.setdiff1d(unique_samples, cov_samples)
                    if len(rest_samples) == 0:
                        warnings.warn(
                            f"All samples have {sample_cov_key}={sample_cov_value}. Skipping log "
                            "enrichment computation.",
                            UserWarning,
                            stacklevel=2,
                        )
                        continue
                    rest_val_log_probs = aggregate_log_probs(
                        log_probs_arr.log_probs,
                        rest_samples,
                        omit_original_sample=omit_original_sample,
                    )
                    enrichment_scores = val_log_probs - rest_val_log_probs
                    per_val_log_enrichs[sample_cov_value] = enrichment_scores
            sample_cov_log_probs_map[sample_cov_key] = DataFrame.from_dict(per_val_log_probs)
            if compute_log_enrichment and len(per_val_log_enrichs) > 0:
                sample_cov_log_enrichs_map[sample_cov_key] = DataFrame.from_dict(
                    per_val_log_enrichs
                )

        coords = {
            "cell_name": adata.obs_names.to_numpy(),
            "sample": unique_samples,
            **{
                sample_cov_key: sample_cov_log_probs.columns
                for sample_cov_key, sample_cov_log_probs in sample_cov_log_probs_map.items()
            },
        }
        data_vars = {
            "log_probs": (["cell_name", "sample"], log_probs),
            **{
                f"{sample_cov_key}_log_probs": (
                    ["cell_name", sample_cov_key],
                    sample_cov_log_probs.values,
                )
                for sample_cov_key, sample_cov_log_probs in sample_cov_log_probs_map.items()
            },
        }
        if compute_log_enrichment:
            data_vars.update(
                {
                    f"{sample_key}_log_enrichs": (
                        ["cell_name", sample_key],
                        sample_log_enrichs.values,
                    )
                    for sample_key, sample_log_enrichs in sample_cov_log_enrichs_map.items()
                }
            )
        return xr.Dataset(data_vars, coords=coords)

    @torch.inference_mode()
    def get_outlier_cell_sample_pairs(
        self,
        adata: AnnData | None = None,
        subsample_size: int = 5_000,
        quantile_threshold: float = 0.05,
        admissibility_threshold: float = 0.0,
        batch_size: int = 256,
    ) -> xr.Dataset:
        """Compute admissibility scores for cell-sample pairs.

        This function computes the posterior distribution for u for each cell. Then, for every
        cell, it computes the log-probability of the cell under the posterior of each cell
        each sample and takes the maximum value for a given sample as a measure of admissibility
        for that sample. Additionally, it computes a threshold that determines if
        a cell-sample pair is admissible based on the within-sample admissibility scores.

        Parameters
        ----------
        adata
            AnnData object containing the cells for which to compute the outlier cell-sample pairs.
        subsample_size
            Number of cells to use from each sample to approximate the posterior. If None, uses all
            of the available cells.
        quantile_threshold
            Quantile of the within-sample log probabilities to use as a baseline for admissibility.
        admissibility_threshold
            Threshold for admissibility. Cell-sample pairs with admissibility below this threshold
            are considered outliers.
        batch_size
            Size of the batch to use for computing outlier cell-sample pairs.
        """
        adata = self._validate_anndata(adata)
        qu_loc, qu_scale = self._get_u_posterior_params(adata)
        adata.obsm["U"] = qu_loc.cpu().numpy()

        log_probs = []
        threshs = []
        unique_samples = adata.obs[self.sample_key].unique()
        sample_values = adata.obs[self.sample_key].to_numpy()
        for sample_name in tqdm(unique_samples):
            sample_idxs = np.where(sample_values == sample_name)[0]
            if subsample_size is not None and sample_idxs.shape[0] > subsample_size:
                sample_idxs = np.random.choice(sample_idxs, size=subsample_size, replace=False)
            sample_idxs = torch.as_tensor(sample_idxs, device=qu_loc.device)
            comp_loc, comp_scale = qu_loc[sample_idxs], qu_scale[sample_idxs]

            # Within-sample scores: best log-probability under any *other* cell of the sample.
            log_probs_s = self._aggregated_posterior_log_prob(
                comp_loc, comp_loc, comp_scale, reduction="max", exclude_self=True
            )
            # Scores of every cell under the sample.
            log_probs_ = self._aggregated_posterior_log_prob(
                qu_loc, comp_loc, comp_scale, reduction="max"
            )

            threshs.append(log_probs_s.cpu().numpy())
            log_probs.append(log_probs_.cpu().numpy()[:, None])  # (n_cells, 1)

        threshs_all = np.concatenate(threshs)
        global_thresh = np.quantile(threshs_all, q=quantile_threshold)
        threshs = np.array(len(log_probs) * [global_thresh])

        log_probs = np.concatenate(log_probs, 1)
        log_ratios = log_probs - threshs

        coords = {
            "cell_name": adata.obs_names.to_numpy(),
            "sample": unique_samples,
        }
        data_vars = {
            "log_probs": (["cell_name", "sample"], log_probs),
            "log_ratios": (
                ["cell_name", "sample"],
                log_ratios,
            ),
            "is_admissible": (
                ["cell_name", "sample"],
                log_ratios > admissibility_threshold,
            ),
        }
        return xr.Dataset(data_vars, coords=coords)

    @de_dsp.dedent
    @torch.inference_mode()
    def differential_expression(
        self,
        adata: AnnData | None = None,
        sample_cov_keys: list[str] | None = None,
        sample_subset: list[str] | None = None,
        batch_size: int = 128,
        use_vmap: Literal["auto", True, False] = "auto",
        normalize_design_matrix: bool = True,
        add_batch_specific_offsets: bool = False,
        mc_samples: int = 50,
        store_lfc: bool = False,
        store_lfc_metadata_subset: list[str] | None = None,
        store_baseline: bool = False,
        eps_lfc: float = 1e-4,
        filter_inadmissible_samples: bool = False,
        lambd: float = 0.0,
        delta: float | None = 0.3,
        **filter_samples_kwargs,
    ) -> xr.Dataset:
        """Compute cell-specific multivariate differential expression.

        For every cell, we first compute all counterfactual cell-state shifts, defined as
        ``e_d = z_d - u``, where ``z_d`` is the latent representation of the cell for sample ``d``
        and ``u`` is the sample-unaware latent representation. Then, we fit a linear model in each
        cell of the form: ``e_d = X_d * beta_d + iid gaussian noise``.

        Parameters
        ----------
        sample_cov_keys
            List of sample covariates to consider for the multivariate analysis.
            These keys should be present in ``adata.obs``.
        adata
            AnnData object to use for computing the local sample representation.
            If ``None``, the analysis is performed on all cells in the dataset.
        sample_subset
            Optional list of samples to consider for the multivariate analysis.
            If ``None``, all samples are considered.
        batch_size
            Batch size to use for computing the local sample representation.
        use_vmap
            Whether to use vmap for computing the local sample representation.
        normalize_design_matrix
            Whether to normalize the design matrix.
        add_batch_specific_offsets
            Whether to offset the design matrix by adding batch-specific offsets to the design
            matrix. Setting this option to True is recommended when considering multi-site
            datasets.
        mc_samples
            How many MC samples should be taken for computing betas.
        store_lfc
            Whether to store the log-fold changes in the module.
            Storing log-fold changes is memory-intensive and may require specifying
            a smaller set of cells to analyze, e.g., by specifying ``adata``.
        store_lfc_metadata_subset
            Specifies a subset of metadata for which log-fold changes are computed.
            These keys must be a subset of ``sample_cov_keys``.
            Only applies when ``store_lfc=True``.
        store_baseline
            Whether to store the expression in the module if logfoldchanges are computed.
        eps_lfc
            Epsilon to add to the log-fold changes to avoid detecting genes with low expression.
        filter_inadmissible_samples
            Whether to filter out-of-distribution samples prior to performing the analysis.
        lambd
            Regularization parameter for the linear model.
        delta
            LFC threshold used to compute posterior DE probabilities.
            If None does not compute them to save memory consumption.
        filter_samples_kwargs
            Keyword arguments to pass to :meth:`~scvi.external.MRVI.get_outlier_cell_sample_pairs`.

        Returns
        -------
        A dataset containing the results of the differential expression analysis:

        * ``"beta"``: Coefficients for each covariate across cells and latent dimensions.
        * ``"effect_size"``: Effect sizes for each covariate across cells.
        * ``"pvalue"``: P-values for each covariate across cells.
        * ``"padj"``: Adjusted P-values for each covariate across cells using the
            Benjamini-Hochberg procedure.
        * ``"lfc"``: Log fold changes for each covariate across cells and genes, if ``store_lfc``
            is ``True``.
        * ``"lfc_std"``: Standard deviation of log fold changes, if ``store_lfc`` is ``True`` and
            ``delta`` is not ``None``.
        * ``"pde"``: Posterior DE probabilities, if ``store_lfc`` is ``True`` and ``delta`` is not
            ``None``.
        * ``"baseline_expression"``: Baseline expression levels for each covariate across cells and
            genes, if ``store_baseline`` is ``True``.
        * ``"n_samples"``: Number of admissible samples for each cell, if
            ``filter_inadmissible_samples`` is ``True``.
        """
        import scipy.linalg
        import torch.distributions as dist
        from scipy.stats import false_discovery_control

        use_vmap = use_vmap if use_vmap != "auto" else self.summary_stats.n_sample < 500

        if sample_cov_keys is None:
            # Hack: kept as kwarg to maintain the order of arguments.
            raise ValueError("Must assign `sample_cov_keys`")
        self._check_if_trained(warn=False)
        adata = self.adata if adata is None else adata
        # Hack to ensure new AnnDatas have indices and indices have correct dimensions.
        if adata is not None:
            adata.obs["_indices"] = np.arange(adata.n_obs).astype(int)
        adata = self._validate_anndata(adata)
        scdl = self._make_data_loader(
            adata=adata,
            indices=None,
            batch_size=batch_size,
            iter_ndarray=True,
        )
        n_sample = self.summary_stats.n_sample

        sample_mask = (
            np.isin(self.sample_order, sample_subset)
            if sample_subset is not None
            else np.ones(n_sample, dtype=bool)
        )
        sample_mask = np.array(sample_mask)
        sample_order = self.sample_order[sample_mask]
        n_samples_kept = sample_mask.sum()

        if filter_inadmissible_samples:
            admissible_samples = self.get_outlier_cell_sample_pairs(
                adata=adata, **filter_samples_kwargs
            )["is_admissible"].loc[{"sample": sample_order}]
            assert (admissible_samples.sample == sample_order).all()
            admissible_samples = admissible_samples.values
        else:
            admissible_samples = np.ones((adata.n_obs, n_samples_kept), dtype=bool)
        n_admissible_samples = admissible_samples.sum(1)

        (
            Xmat,
            Xmat_names,
            covariates_require_lfc,
            offset_indices,
        ) = self._construct_design_matrix(
            sample_cov_keys=sample_cov_keys,
            sample_mask=sample_mask,
            normalize_design_matrix=normalize_design_matrix,
            add_batch_specific_offsets=add_batch_specific_offsets,
            store_lfc=store_lfc,
            store_lfc_metadata_subset=store_lfc_metadata_subset,
        )
        add_batch_specific_offsets = offset_indices is not None
        n_covariates = Xmat.shape[1]

        def sqrtm_batch(xtmx: torch.Tensor) -> torch.Tensor:
            # xtmx shape: (n_cells, n_covariates, n_covariates)
            # nan_to_num guards against scipy.linalg.sqrtm returning NaN/inf for
            # degenerate cells (e.g. zero admissible samples); those cells get
            # ts=0 → pval=1 (not significant), which is the correct fallback.
            sqrtm_list = [
                torch.nan_to_num(
                    torch.from_numpy(scipy.linalg.sqrtm(m.cpu().numpy()).real).to(xtmx.device),
                    nan=0.0,
                    posinf=0.0,
                    neginf=0.0,
                )
                for m in xtmx
            ]
            return torch.stack(sqrtm_list, dim=0)

        def process_design_matrix(
            admissible_samples_dmat: torch.Tensor,
            Xmat: torch.Tensor,
        ) -> tuple[torch.Tensor, torch.Tensor]:
            xtmx = torch.einsum("ak,nkl,lm->nam", Xmat.T, admissible_samples_dmat, Xmat)
            xtmx += lambd * torch.eye(n_covariates)

            prefactor = sqrtm_batch(xtmx)

            inv_ = torch.vmap(torch.linalg.pinv)(xtmx)
            Amat = torch.einsum("nab,bc,ncd->nad", inv_, Xmat.T, admissible_samples_dmat)
            return Amat, prefactor

        def mapped_inference_fn(
            x: torch.Tensor,
            sample_index: torch.Tensor,
            cf_sample: torch.Tensor,
            Amat: torch.Tensor,
            prefactor: torch.Tensor,
            n_samples_per_cell: int,
            admissible_samples_mat: torch.Tensor,
            use_mean: bool,
            mc_samples: int,
        ):
            # Must extract "eps" (not "z") to match JAX. Using "z" would cause
            # eps_mean_ to include z_base, which gets double-counted in the LFC
            # path since compute_h_from_x_eps adds its own z_base.
            # The counterfactual samples are folded into the batch axis, so the encoder
            # from ``x`` to ``u`` runs once per minibatch and no autograd graph is kept.
            eps_ = self.module.inference_counterfactual(
                x,
                sample_index,
                cf_sample,
                mc_samples=mc_samples,
                use_mean=use_mean,
                chunk_size=_counterfactual_chunk_size(use_vmap, x.shape[0], mc_samples),
            )["eps"]  # (mc_samples, n_cells, n_samples, n_latent)

            eps_std = eps_.std(axis=2, keepdims=True)
            eps_mean = eps_.mean(axis=2, keepdims=True)

            eps = (eps_ - eps_mean) / (1e-6 + eps_std)  # over samples
            # MLE for betas
            betas = torch.einsum("nks,ansd->ankd", Amat, eps)

            # Statistical tests

            betas_norm = torch.einsum("ankd,nkl->anld", betas, prefactor)
            ts = (betas_norm**2).mean(axis=0).sum(axis=-1)

            df = torch.clamp(n_samples_per_cell[:, None].float(), min=1.0)  # clamp before chi2
            chi2_dist = dist.Chi2(df)
            pvals = 1 - chi2_dist.cdf(ts.detach().cpu())

            betas = betas * eps_std

            lfc_mean = None
            lfc_std = None
            pde = None
            if store_lfc:
                betas_ = betas.permute((0, 2, 1, 3))
                eps_mean_ = eps_mean.permute((0, 2, 1, 3))
                betas_covariates = betas_[:, covariates_require_lfc, :, :]

                def h_inference_fn(extra_eps, batch_index_cf, batch_offset_eps):
                    extra_eps = extra_eps + batch_offset_eps

                    return self.module.compute_h_from_x_eps(
                        x=x,
                        sample_index=sample_index,
                        extra_eps=extra_eps,
                        batch_index=batch_index_cf,
                        cf_sample=None,
                        mc_samples=None,
                        # mc_samples also taken for eps. vmap over mc_samples
                    )

                batch_index_ = torch.arange(self.summary_stats.n_batch)[:, None]
                batch_index_ = batch_index_.repeat(1, n_cells)[..., None]  # (n_batch, n_cells, 1)
                betas_null = torch.zeros_like(betas_covariates)

                if add_batch_specific_offsets:
                    batch_weights = torch.einsum(
                        "nd,db->nb", admissible_samples_mat, Xmat[:, offset_indices]
                    ).mean(0)
                    betas_offset_ = betas_[:, offset_indices, :, :] + eps_mean_
                else:
                    batch_weights = (1.0 / self.summary_stats.n_batch) * torch.ones(
                        self.summary_stats.n_batch
                    )
                    mc_samples, _, n_cells_, n_latent = betas_covariates.shape
                    betas_offset_ = (
                        torch.zeros(
                            (mc_samples, self.summary_stats.n_batch, n_cells_, n_latent),
                            device=eps_mean_.device,
                        )
                        + eps_mean_
                    )
                # batch_offset shape (mc_samples, n_batch, n_cells, n_latent)

                f_ = torch.vmap(
                    h_inference_fn, in_dims=(0, None, 0), out_dims=0, randomness="different"
                )  # fn over MC samples
                f_ = torch.vmap(
                    f_, in_dims=(1, None, None), out_dims=1, randomness="different"
                )  # fn over covariates
                f_ = torch.vmap(
                    f_, in_dims=(None, 0, 1), out_dims=0, randomness="different"
                )  # fn over batches
                h_fn = f_

                x_1 = h_fn(betas_covariates, batch_index_, betas_offset_)
                x_0 = h_fn(betas_null, batch_index_, betas_offset_)

                lfcs = torch.log2(x_1 + eps_lfc) - torch.log2(x_0 + eps_lfc)
                # Compute weighted average manually: sum(weights * values) / sum(weights)
                lfcs_mean_over_mc = lfcs.mean(1)  # (n_batch, n_covariates, n_cells, n_genes)
                batch_weights = batch_weights.to(self.device)
                lfc_mean = (batch_weights[:, None, None, None] * lfcs_mean_over_mc).sum(
                    0
                ) / batch_weights.sum()
                if delta is not None:
                    lfcs_var_over_mc = lfcs.var(1)  # (n_batch, n_covariates, n_cells, n_genes)
                    lfc_std = torch.sqrt(
                        (batch_weights[:, None, None, None] * lfcs_var_over_mc).sum(0)
                        / batch_weights.sum()
                    )
                    pde = (torch.abs(lfcs) >= delta).float().mean(1).mean(0)

            if store_baseline:
                baseline_expression = x_1.mean(1)
            else:
                baseline_expression = None
            return {
                "beta": betas.mean(0),
                "effect_size": ts,
                "pvalue": pvals,
                "lfc_mean": lfc_mean,
                "lfc_std": lfc_std,
                "pde": pde,
                "baseline_expression": baseline_expression,
            }

        beta = []
        effect_size = []
        pvalue = []
        lfc = []
        lfc_std = []
        pde = []
        baseline_expression = []
        batch_cursor = 0
        for tensors in tqdm(scdl):
            n_cells = tensors[REGISTRY_KEYS.X_KEY].shape[0]
            if REGISTRY_KEYS.INDICES_KEY in tensors:
                indices = tensors[REGISTRY_KEYS.INDICES_KEY].astype(int).flatten()
            else:
                indices = np.arange(batch_cursor, batch_cursor + n_cells)
            batch_cursor += n_cells
            cf_sample = np.where(sample_mask)[0]  # counterfactual sample indices
            inf_inputs = self.module._get_inference_input(
                tensors,
            )
            admissible_samples_mat = torch.Tensor(
                admissible_samples[indices]
            )  # (n_cells, n_samples)
            n_samples_per_cell = admissible_samples_mat.sum(axis=1)
            admissible_samples_dmat = torch.vmap(torch.diag)(
                admissible_samples_mat
            ).float()  # (n_cells, n_samples, n_samples)
            # element nij is 1 if sample i is admissible and i=j for cell n
            Amat, prefactor = process_design_matrix(admissible_samples_dmat, Xmat)
            Amat = Amat.to(self.device)
            prefactor = prefactor.to(self.device)

            try:
                res = mapped_inference_fn(
                    x=torch.as_tensor(inf_inputs["x"], device=self.device),
                    sample_index=torch.as_tensor(inf_inputs["sample_index"], device=self.device),
                    cf_sample=torch.tensor(cf_sample, device=self.device),
                    Amat=Amat,
                    prefactor=prefactor,
                    n_samples_per_cell=n_samples_per_cell,
                    admissible_samples_mat=admissible_samples_mat,
                    use_mean=False,
                    mc_samples=mc_samples,
                )
            except RuntimeError as e:
                if use_vmap and _is_out_of_memory_error(e):
                    raise RuntimeError("Out of memory. Try setting use_vmap=False.") from e
                raise

            beta.append(np.array(res["beta"].detach().cpu()))
            effect_size.append(np.array(res["effect_size"].detach().cpu()))
            pvalue.append(np.array(res["pvalue"].detach().cpu()))
            if store_lfc:
                lfc.append(
                    np.array(res["lfc_mean"].detach().cpu()).transpose(1, 0, 2)
                )  # Transpose to (n_cells, n_covariates, n_genes)
                if delta is not None:
                    lfc_std.append(
                        np.array(res["lfc_std"].detach().cpu()).transpose(1, 0, 2)
                    )  # Transpose to (n_cells, n_covariates, n_genes)
                    pde.append(
                        np.array(res["pde"].detach().cpu()).transpose(1, 0, 2)
                    )  # Transpose to (n_cells, n_covariates, n_genes)
            if store_baseline:
                baseline_expression.append(np.array(res["baseline_expression"].detach().cpu()))
        beta = np.concatenate(beta, axis=0)  # concatenate along cell dimension
        effect_size = np.concatenate(effect_size, axis=0)  # concatenate along cell dimension
        pvalue = np.concatenate(pvalue, axis=0)  # concatenate along cell dimension
        pvalue_shape = pvalue.shape
        padj = false_discovery_control(pvalue.flatten(), method="bh").reshape(pvalue_shape)

        coords = {
            "cell_name": (("cell_name"), adata.obs_names),
            "covariate": (("covariate"), Xmat_names),
            "latent_dim": (("latent_dim"), np.arange(beta.shape[2])),
            "gene": (("gene"), adata.var_names),
        }
        data_vars = {
            "beta": (
                ["cell_name", "covariate", "latent_dim"],
                beta,
            ),
            "effect_size": (
                ["cell_name", "covariate"],
                effect_size,
            ),
            "pvalue": (
                ["cell_name", "covariate"],
                pvalue,
            ),
            "padj": (
                ["cell_name", "covariate"],
                padj,
            ),
        }
        if filter_inadmissible_samples:
            data_vars["n_samples"] = (
                ["cell_name"],
                n_admissible_samples,
            )
        if store_lfc:
            if store_lfc_metadata_subset is None and not add_batch_specific_offsets:
                coords_lfc = ["cell_name", "covariate", "gene"]
            else:
                coords_lfc = ["cell_name", "covariate_sub", "gene"]
                coords["covariate_sub"] = (
                    ("covariate_sub"),
                    Xmat_names[covariates_require_lfc],
                )
            lfc = np.concatenate(lfc, axis=0)  # concatenate along cell dimension
            data_vars["lfc"] = (coords_lfc, lfc)
            if delta is not None:
                lfc_std = np.concatenate(lfc_std, axis=0)  # concatenate along cell dimension
                pde = np.concatenate(pde, axis=0)  # concatenate along cell dimension
                data_vars["lfc_std"] = (coords_lfc, lfc_std)
                data_vars["pde"] = (coords_lfc, pde)

        if store_baseline:
            baseline_expression = np.concatenate(baseline_expression, axis=1)
            data_vars["baseline_expression"] = (
                ["covariate", "cell_name", "gene"],
                baseline_expression,
            )
        return xr.Dataset(data_vars, coords=coords)

    def _construct_design_matrix(
        self,
        sample_cov_keys: list[str],
        sample_mask: npt.ArrayLike,
        normalize_design_matrix: bool,
        add_batch_specific_offsets: bool,
        store_lfc: bool,
        store_lfc_metadata_subset: list[str] | None = None,
    ) -> tuple[torch.Tensor, npt.NDArray, torch.Tensor, torch.Tensor | None]:
        """Construct a design matrix of samples and covariates.

        Starting from a list of sample covariate keys, construct a design matrix of samples and
        covariates. Categorical covariates are one-hot encoded.

        Parameters
        ----------
        sample_cov_keys
            List of sample metadata to use as covariates.
        sample_mask
            Mask of admissible samples. Must have the same length as the number of samples in the
            dataset.
        normalize_design_matrix
            Whether the design matrix should be 0-1 normalized. This is useful to ensure that the
            beta coefficients are comparable across covariates.
        add_batch_specific_offsets
            Whether the design matrix should be offset. If True, the matrix includes batch-specific
            offsets. This ensures that we can learn perturbation effects that do not depend on
            batch effects.

        Returns
        -------
        A tuple consisting of:

        1. The design matrix
        2. Names for each column in the design matrix
        3. A mask précising which coefficients from the design matrix requires computing LFCs.
        4. A mask précising which coefficients from the design matrix correspond to offsets.
        """
        from pandas import Series, get_dummies

        Xmat = []
        Xmat_names = []
        Xmat_dim_to_key = []
        sample_info = self.sample_info.iloc[sample_mask]
        for sample_cov_key in tqdm(sample_cov_keys):
            cov = sample_info[sample_cov_key]
            is_categorical = isinstance(cov.dtype, pd.CategoricalDtype)
            is_string = not is_categorical and pd.api.types.is_string_dtype(cov)
            if is_string:
                # Plain string columns (``object`` or pandas string dtype) are categorical
                # covariates as well.
                cov = cov.astype("category")
            if is_categorical or is_string:
                cov = cov.cat.remove_unused_categories()
                cov = get_dummies(cov, drop_first=True)
                cov_names = np.array([f"{sample_cov_key}_{col}" for col in cov.columns])
                cov = cov.values
            else:
                cov_names = np.array([sample_cov_key])
                cov = cov.values[:, None]
            n_covs = cov.shape[1]
            Xmat.append(cov)
            Xmat_names.append(cov_names)
            Xmat_dim_to_key.append([sample_cov_key] * n_covs)
        Xmat_names = np.concatenate(Xmat_names)
        Xmat = np.concatenate(Xmat, axis=1).astype(np.float32)
        Xmat_dim_to_key = np.concatenate(Xmat_dim_to_key)

        if normalize_design_matrix:
            Xmat = (Xmat - Xmat.min(axis=0)) / (1e-6 + Xmat.max(axis=0) - Xmat.min(axis=0))
        if add_batch_specific_offsets:
            cov = sample_info["_scvi_batch"]
            if cov.nunique() == self.summary_stats.n_batch:
                cov = np.eye(self.summary_stats.n_batch)[sample_info["_scvi_batch"].values]
                cov_names = ["offset_batch_" + str(i) for i in range(self.summary_stats.n_batch)]
                Xmat = np.concatenate([cov, Xmat], axis=1)
                Xmat_names = np.concatenate([np.array(cov_names), Xmat_names])
                Xmat_dim_to_key = np.concatenate([np.array(cov_names), Xmat_dim_to_key])

                # Retrieve indices of offset covariates in the right order
                offset_indices = (
                    Series(np.arange(len(Xmat_names)), index=Xmat_names).loc[cov_names].values
                )
                offset_indices = torch.Tensor(offset_indices)
            else:
                warnings.warn(
                    """
                        Number of batches in sample_info does not match number of batches in
                        summary_stats. `add_batch_specific_offsets=True` assumes that samples are
                        not shared across batches. Setting `add_batch_specific_offsets=False`...
                    """,
                    stacklevel=2,
                )
                offset_indices = None
        else:
            offset_indices = None

        Xmat = torch.Tensor(Xmat)
        if store_lfc:
            covariates_require_lfc = (
                np.isin(Xmat_dim_to_key, store_lfc_metadata_subset)
                if store_lfc_metadata_subset is not None
                else np.isin(Xmat_dim_to_key, sample_cov_keys)
            )
        else:
            covariates_require_lfc = np.zeros(len(Xmat_names), dtype=bool)
        covariates_require_lfc = torch.Tensor(covariates_require_lfc).bool()
        return Xmat, Xmat_names, covariates_require_lfc, offset_indices

    def update_sample_info(
        self,
        adata: AnnData | None = None,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
    ):
        """Initialize/update metadata in the case where additional covariates are added.

        Parameters
        ----------
        adata
            AnnData object to update the sample info with. Typically, this corresponds to the
            working dataset, where additional sample-specific covariates have been added.
        dataloader
            Inference dataloader to materialize when the model was initialized without AnnData.

        Examples
        --------
        >>> import scanpy as sc
        >>> from scvi.external import MRVI
        >>> MRVI.setup_anndata(adata, sample_key="sample_id")
        >>> model = MRVI(adata)
        >>> model.train()
        >>> # Update sample info with new covariates
        >>> sample_mapper = {"sample_1": "healthy", "sample_2": "disease"}
        >>> adata.obs["disease_status"] = adata.obs["sample_id"].map(sample_mapper)
        >>> model.update_sample_info(adata)
        """
        if adata is None and self.adata is None:
            if dataloader is None:
                raise ValueError("Pass `adata` or an inference dataloader.")
            obs_df = self._collect_obs_from_dataloader(dataloader)
        else:
            adata = self._validate_anndata(adata)
            obs_df = adata.obs.copy()
        if "_scvi_sample" not in obs_df.columns:
            sample_col = self.sample_key if self.sample_key in obs_df.columns else None
            if sample_col is None:
                raise ValueError("Could not infer sample column from dataloader.")
            obs_df["_scvi_sample"] = obs_df[sample_col]
        obs_df = obs_df.loc[~obs_df._scvi_sample.duplicated("first")]
        self.sample_info = obs_df.set_index("_scvi_sample").sort_index()

    @de_dsp.dedent
    @torch.inference_mode()
    def get_normalized_expression(
        self,
        adata: AnnData | None = None,
        indices: list[int] | None = None,
        transform_batch: list[Number | str] | None = None,
        gene_list: list[str] | None = None,
        library_size: float | Literal["latent"] = "latent",
        n_samples: int = 1,
        n_samples_overall: int = None,
        weights: Literal["uniform", "importance"] | None = None,
        batch_size: int | None = None,
        return_mean: bool = False,
        return_numpy: bool | None = None,
        silent: bool = True,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
        data_loader_kwargs: dict | None = None,
        **importance_weighting_kwargs,
    ) -> np.ndarray | pd.DataFrame:
        r"""Returns the normalized (decoded) gene expression.

        This is denoted as :math:`\rho_n` in the scVI paper.

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If `None`, defaults to the
            AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If `None`, all cells are used.
        transform_batch
            Batch to condition on.
            If transform_batch is:
            - None, then the real observed batch is used.
            - int, then batch transform_batch is used.
            - Otherwise based on string
        gene_list
            Return frequencies of expression for a subset of genes.
            This can save memory when working with large datasets, and few genes are
            of interest.
        library_size
            Scale the expression frequencies to a common library size.
            This allows gene expression levels to be interpreted on a common scale of relevant
            magnitude. If set to `"latent"`, use the latent library size.
        n_samples
            Number of posterior samples to use for estimation.
        n_samples_overall
            Number of posterior samples to use for estimation. Overrides `n_samples`.
        weights
            Weights to use for sampling. If `None`, defaults to `"uniform"`.
        batch_size
            Minibatch size for data loading into the model. Defaults to `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either `n_samples=1` or `return_mean=True`, defaults
            to `False`. Otherwise, it defaults to `True`.
        %(de_silent)s
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.
        data_loader_kwargs
            Keyword args for data loader, in dict form.
        importance_weighting_kwargs
            Keyword arguments passed into
            :meth:`~scvi.model.base.RNASeqMixin.get_importance_weights`.

        Returns
        -------
        If `n_samples` is provided and `return_mean` is False,
        this method returns a 3d tensor of shape (n_samples, n_cells, n_genes).
        If `n_samples` is provided and `return_mean` is True, it returns a 2d tensor
        of shape (n_cells, n_genes).
        In this case, the return type is :class:`~pandas.DataFrame` unless `return_numpy` is True.
        Otherwise, the method expects `n_samples_overall` to be provided and returns a 2d tensor
        of shape (n_samples_overall, n_genes).
        """
        _validate_adata_dataloader_input(self, adata, dataloader)

        if dataloader is None:
            adata = self._validate_anndata(adata)

            if indices is None:
                indices = np.arange(adata.n_obs)
            if n_samples_overall is not None:
                assert n_samples == 1  # default value
                n_samples = n_samples_overall // len(indices) + 1
            data_loader_kwargs = data_loader_kwargs or {}
            scdl = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, **data_loader_kwargs
            )

            transform_batch = _get_batch_code_from_category(
                self.get_anndata_manager(adata, required=True), transform_batch
            )

            gene_mask = slice(None) if gene_list is None else adata.var_names.isin(gene_list)

        else:
            scdl = dataloader
            for param in [indices, batch_size, n_samples]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )
            gene_mask = slice(None)
            transform_batch = [None]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "`return_numpy` must be `True` if `n_samples > 1` and `return_mean` "
                    "is`False`, returning an `np.ndarray`.",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if library_size == "latent":
            generative_output_key = "mu"
            scaling = 1
        else:
            generative_output_key = "scale"
            scaling = library_size

        store_distributions = weights == "importance"
        if store_distributions and len(transform_batch) > 1:
            raise NotImplementedError(
                "Importance weights cannot be computed when expression levels are averaged across "
                "batches."
            )

        exprs = []
        zs = []
        qz_store = DistributionConcatenator()
        px_store = DistributionConcatenator()
        for tensors in scdl:
            per_batch_exprs = []
            for batch in track(transform_batch, disable=silent):
                generative_kwargs = self._get_transform_batch_gen_kwargs(batch)
                inference_kwargs = {"use_mean": return_mean, "mc_samples": n_samples}
                inference_outputs, generative_outputs = self.module.forward(
                    tensors=tensors,
                    inference_kwargs=inference_kwargs,
                    generative_kwargs=generative_kwargs,
                    compute_loss=False,
                )
                px_generative = generative_outputs["px"]
                if isinstance(px_generative, torch.Tensor):
                    exp_ = px_generative
                else:
                    exp_ = px_generative.get_normalized(generative_output_key)
                    if n_samples == 1:
                        exp_ = exp_[0]
                exp_ = exp_[..., gene_mask]
                exp_ *= scaling
                per_batch_exprs.append(exp_[None].cpu())
                if store_distributions:
                    qz_store.store_distribution(inference_outputs["qz"])
                    px_store.store_distribution(generative_outputs["px"])
                ioz_ = inference_outputs["z"].cpu()
                if n_samples == 1:
                    ioz_ = ioz_[0]

            zs.append(ioz_)
            per_batch_exprs = torch.cat(per_batch_exprs, dim=0).mean(0).numpy()
            exprs.append(per_batch_exprs)

        cell_axis = 1 if n_samples > 1 else 0
        exprs = np.concatenate(exprs, axis=cell_axis)
        zs = torch.concat(zs, dim=cell_axis)

        if n_samples_overall is not None:
            # Converts the 3d tensor to a 2d tensor
            exprs = exprs.reshape(-1, exprs.shape[-1])
            n_samples_ = exprs.shape[0]
            if (weights is None) or weights == "uniform":
                p = None
            else:
                qz = qz_store.get_concatenated_distributions(axis=0)
                x_axis = 0 if n_samples == 1 else 1
                px = px_store.get_concatenated_distributions(axis=x_axis)
                p = self.get_importance_weights(
                    adata,
                    indices,
                    qz=qz,
                    px=px,
                    zs=zs,
                    **importance_weighting_kwargs,
                )
            ind_ = np.random.choice(n_samples_, n_samples_overall, p=p, replace=True)
            exprs = exprs[ind_]
        elif n_samples > 1 and return_mean:
            exprs = exprs.mean(0)

        if (return_numpy is None or return_numpy is False) and dataloader is None:
            obs_names = adata.obs_names[indices]
            if n_samples_overall is not None:
                # rows of exprs were resampled; row r comes from cell r % n_cells
                obs_names = obs_names[ind_ % len(obs_names)]
            return pd.DataFrame(
                exprs,
                columns=adata.var_names[gene_mask],
                index=obs_names,
            )
        else:
            return exprs


def peek_loaded_model_registry(dir_path, prefix):
    """Getting the loaded model registry to give better warnings for loading MRVI"""
    file_name_prefix = prefix or ""
    model_file_name = f"{file_name_prefix}{SAVE_KEYS.MODEL_FNAME}"
    model_path = os.path.join(dir_path, model_file_name)
    attr_dict = torch.load(model_path, weights_only=False).get(SAVE_KEYS.ATTR_DICT_KEY)
    registry = attr_dict.pop("registry_")
    return registry
