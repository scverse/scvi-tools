from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd
from anndata.abc import CSCDataset, CSRDataset
from scipy.sparse import issparse
from torch.utils.data import Dataset

from scvi._constants import REGISTRY_KEYS
from scvi.utils import is_package_installed

if TYPE_CHECKING:
    import torch

    from ._manager import AnnDataManager
from ._utils import registry_key_to_default_dtype, scipy_to_torch_sparse

logger = logging.getLogger(__name__)

SparseDataset = (CSRDataset, CSCDataset)


def _is_dask_array(data) -> bool:
    """Whether ``data`` is a :class:`dask.array.Array`, without requiring dask."""
    if not is_package_installed("dask"):
        return False
    import dask.array as da

    return isinstance(data, da.Array)


class AnnTorchDataset(Dataset):
    """Extension of :class:`~torch.utils.data.Dataset` for :class:`~anndata.AnnData` objects.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object with a registered AnnData object.
    getitem_tensors
        Specifies the keys in the data registry (``adata_manager.data_registry``) to return in
        ``__getitem__``. One of the following:

        * ``dict``: Keys correspond to keys in the data registry and values correspond to the
          desired :class:`~numpy.dtype` of the returned data.
        * ``list``: Elements correspond to keys in the data registry. Continuous data will be
          returned as :attr:`~numpy.float32` and discrete data will be returned as
          :attr:`~numpy.int64`.
        * ``None``: All registered data will be returned. Continuous data will be returned as
          :attr:`~numpy.float32` and discrete data will be returned as :attr:`~numpy.int64`.
    load_sparse_tensor
        ``EXPERIMENTAL`` If ``True``, loads data with sparse CSR or CSC layout as a
        :class:`~torch.Tensor` with the same layout. Can lead to speedups in data transfers to
        GPUs, depending on the sparsity of the data.
    """

    def __init__(
        self,
        adata_manager: AnnDataManager,
        getitem_tensors: list | dict[str, type] | None = None,
        load_sparse_tensor: bool = False,
    ):
        super().__init__()

        if adata_manager.adata is None:
            raise ValueError("Please run ``register_fields`` on ``adata_manager`` first.")
        self.adata_manager = adata_manager
        self.keys_and_dtypes = getitem_tensors
        self.load_sparse_tensor = load_sparse_tensor

    @property
    def registered_keys(self):
        """Keys in the data registry."""
        return self.adata_manager.data_registry.keys()

    @property
    def keys_and_dtypes(self):
        """Keys and corresponding :class:`~numpy.dtype` of data to fetch in ``__getitem__``."""
        return self._keys_and_dtypes

    @keys_and_dtypes.setter
    def keys_and_dtypes(self, getitem_tensors: list | dict[str, type] | None):
        """Set keys and corresponding :class:`~numpy.dtype` of data to fetch in ``__getitem__``.

        Raises an error if any of the keys are not in the data registry.
        """
        if isinstance(getitem_tensors, list):
            keys_to_dtypes = {key: registry_key_to_default_dtype(key) for key in getitem_tensors}
        elif isinstance(getitem_tensors, dict):
            keys_to_dtypes = getitem_tensors
        elif getitem_tensors is None:
            keys_to_dtypes = {
                key: registry_key_to_default_dtype(key) for key in self.registered_keys
            }
        else:
            raise ValueError("`getitem_tensors` must be a `list`, `dict`, or `None`")

        for key in keys_to_dtypes:
            if key not in self.registered_keys:
                raise KeyError(f"{key} not found in the data registry.")

        self._keys_and_dtypes = keys_to_dtypes
        # The data cache is built for a specific set of keys and dtypes.
        self.__dict__.pop("_data", None)
        self.__dict__.pop("_sparse_formats", None)

    @property
    def data(self):
        """Dictionary of data tensors.

        First time this is accessed, data is fetched from the underlying
        :class:`~anndata.AnnData` object. Subsequent accesses will return the
        cached dictionary.

        Notes
        -----
        Two conversions are applied once when the cache is built, so that they are not paid on
        every minibatch. Neither modifies the registered :class:`~anndata.AnnData` object:

        * In-memory sparse data that is not CSR (e.g., CSC) is converted to CSR. Selecting rows
          out of a CSC matrix scans all of its non-zero entries for every minibatch.
        * :class:`~pandas.DataFrame` fields (e.g., extra covariates stored in ``.obsm``) are
          converted to C-contiguous :class:`~numpy.ndarray` with the requested dtype.

        The cache is rebuilt when :attr:`keys_and_dtypes` is reassigned.
        """
        if not hasattr(self, "_data"):
            sparse_formats = {}
            data = {}
            for key, dtype in self.keys_and_dtypes.items():
                value = self.adata_manager.get_from_registry(key)
                if isinstance(value, pd.DataFrame):
                    value = np.ascontiguousarray(value.to_numpy().astype(dtype, copy=False))
                elif issparse(value):
                    sparse_formats[key] = value.format
                    if value.format != "csr":
                        value = value.tocsr()
                data[key] = value
            self._sparse_formats = sparse_formats
            self._data = data
        return self._data

    def __len__(self):
        return self.adata_manager.adata.shape[0]

    def __getitem__(
        self, indexes: int | list[int] | slice
    ) -> dict[str, np.ndarray | torch.Tensor]:
        """Fetch data from the :class:`~anndata.AnnData` object.

        Parameters
        ----------
        indexes
            Indexes of the observations to fetch. Can be a single index, a list of indexes, or a
            slice.

        Returns
        -------
        Mapping of data registry keys to arrays of shape ``(n_obs, ...)``.
        """
        if isinstance(indexes, int):
            indexes = [indexes]  # force batched single observations

        if self.adata_manager.adata.isbacked and isinstance(indexes, list | np.ndarray):
            # need to sort indexes for h5py datasets
            indexes = np.sort(indexes)

        data_map = {}

        for key, dtype in self.keys_and_dtypes.items():
            data = self.data[key]

            if isinstance(data, np.ndarray | h5py.Dataset):
                sliced_data = data[indexes].astype(dtype, copy=False)
            elif isinstance(data, pd.DataFrame):
                sliced_data = data.iloc[indexes, :].to_numpy().astype(dtype, copy=False)
            elif issparse(data) or isinstance(data, SparseDataset):
                sliced_data = data[indexes].astype(dtype, copy=False)
                if self.load_sparse_tensor:
                    if self._sparse_formats.get(key) == "csc":
                        # ``data`` was converted to CSR for fast row access; hand back the
                        # layout of the registered data.
                        sliced_data = sliced_data.tocsc()
                    sliced_data = scipy_to_torch_sparse(sliced_data)
                else:
                    sliced_data = sliced_data.toarray()
            elif isinstance(data, str) and key == REGISTRY_KEYS.MINIFY_TYPE_KEY:
                # for minified  anndata, we need this because we can have a string
                # for `data``, which is the value of the MINIFY_TYPE_KEY in adata.uns,
                # used to record the type data minification
                # TODO: Adata manager should have a list of which fields it will load
                continue
            elif _is_dask_array(data):
                sliced_data = data[indexes].compute()
            else:
                raise TypeError(f"{key} is not a supported type")

            data_map[key] = sliced_data

        return data_map
