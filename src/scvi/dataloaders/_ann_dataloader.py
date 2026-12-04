import copy
import logging
from math import ceil

import numpy as np
import torch
from torch.utils.data import (
    BatchSampler,
    DataLoader,
    RandomSampler,
    Sampler,
    SequentialSampler,
)

from scvi import settings
from scvi.data import AnnDataManager

from ._samplers import BatchDistributedSampler, ChunkShuffleSampler

logger = logging.getLogger(__name__)


class AnnDataLoader(DataLoader):
    """DataLoader for loading tensors from AnnData objects.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object with a registered AnnData object.
    indices
        The indices of the observations in `adata_manager.adata` to load.
    batch_size
        Minibatch size to load each iteration. If `distributed_sampler` is `True`,
        refers to the minibatch size per replica. Thus, the effective minibatch
        size is `batch_size` * `num_replicas`.
    shuffle
        Whether the dataset should be shuffled prior to sampling.
    sampler
        Defines the strategy to draw samples from the dataset. Can be any Iterable with __len__
        implemented. If specified, shuffle must not be specified. By default, we use a custom
        sampler that is designed to get a minibatch of data with one call to __getitem__.
    drop_last
        If `True` and the dataset is not evenly divisible by `batch_size`, the last
        incomplete batch is dropped. If `False` and the dataset is not evenly divisible
        by `batch_size`, then the last batch will be smaller than `batch_size`.
    drop_dataset_tail
        Only used if `distributed_sampler` is `True`. If `True` the sampler will drop
        the tail of the dataset to make it evenly divisible by the number of replicas.
        If `False`, then the sampler will add extra indices to make the dataset evenly
        divisible by the number of replicas.
    data_and_attributes
        Dictionary with keys representing keys in data registry (``adata_manager.data_registry``)
        and value equal to desired numpy loading type (later made into torch tensor) or list of
        such keys. A list can be used to subset to certain keys in the event that more tensors than
        needed have been registered. If ``None``, defaults to all registered data.
    iter_ndarray
        Whether to iterate over numpy arrays instead of torch tensors
    distributed_sampler
        ``EXPERIMENTAL`` Whether to use :class:`~scvi.dataloaders.BatchDistributedSampler` as the
        sampler. If `True`, `sampler` must be `None`.
    load_sparse_tensor
        ``EXPERIMENTAL`` If ``True``, loads data with sparse CSR or CSC layout as a
        :class:`~torch.Tensor` with the same layout. Can lead to speedups in data transfers to
        GPUs, depending on the sparsity of the data.
    chunk_size
        ``EXPERIMENTAL`` If not ``None`` and ``shuffle`` is ``True``, shuffles contiguous chunks
        of ``chunk_size`` observations instead of single observations: ``preload_nchunks``
        randomly chosen chunks are loaded at once, shuffled in memory and split into minibatches
        of ``batch_size``. This replaces one read at random positions per minibatch with a few
        sequential reads per ``chunk_size * preload_nchunks`` observations, which is much faster
        for an :class:`~anndata.AnnData` object backed on disk. In exchange, a minibatch only
        mixes observations from ``preload_nchunks`` places of the data, which matters if the
        data is sorted (e.g., by batch or cell type), and ``chunk_size * preload_nchunks``
        observations are held in memory. Ignored if ``shuffle`` is ``False``. Cannot be combined
        with ``sampler``, ``distributed_sampler`` or ``load_sparse_tensor``. By default
        (``None``), single observations are shuffled.
    preload_nchunks
        ``EXPERIMENTAL`` Number of chunks loaded at once. Only used if ``chunk_size`` is not
        ``None``.
    **kwargs
        Additional keyword arguments passed into :class:`~torch.utils.data.DataLoader`.

    Notes
    -----
    If `sampler` is not specified, a :class:`~torch.utils.data.BatchSampler` instance is
    passed in as the sampler, which retrieves a minibatch of data with one call to
    ``__getitem__`` on :class:`~scvi.data.AnnTorchDataset`. This is useful for fast access to
    sparse matrices as retrieving single observations and then collating is inefficient.
    """

    def __init__(
        self,
        adata_manager: AnnDataManager,
        indices: list[int] | list[bool] | None = None,
        batch_size: int = 128,
        shuffle: bool = False,
        sampler: Sampler | None = None,
        drop_last: bool = False,
        drop_dataset_tail: bool = False,
        data_and_attributes: list[str] | dict[str, np.dtype] | None = None,
        iter_ndarray: bool = False,
        distributed_sampler: bool = False,
        load_sparse_tensor: bool = False,
        chunk_size: int | None = None,
        preload_nchunks: int = 32,
        **kwargs,
    ):
        if chunk_size is not None:
            if sampler is not None or distributed_sampler:
                raise ValueError(
                    "`chunk_size` cannot be combined with `sampler` or `distributed_sampler`."
                )
            if load_sparse_tensor:
                raise ValueError("`chunk_size` cannot be combined with `load_sparse_tensor`.")
            if not isinstance(chunk_size, int | np.integer) or chunk_size < 1:
                raise ValueError("`chunk_size` must be a positive integer.")
        # Only shuffled loading is chunked; `None` keeps one sampler draw per minibatch.
        self._chunk_shuffle = chunk_size is not None and shuffle
        self._chunk_batch_size = batch_size
        self._chunk_drop_last = drop_last

        if indices is None:
            indices = np.arange(adata_manager.adata.shape[0])
        else:
            if hasattr(indices, "dtype") and indices.dtype is np.dtype("bool"):
                indices = np.where(indices)[0].ravel()
            indices = np.asarray(indices)
        self.indices = indices
        self.dataset = adata_manager.create_torch_dataset(
            indices=indices,
            data_and_attributes=data_and_attributes,
            load_sparse_tensor=load_sparse_tensor,
        )
        if "num_workers" not in kwargs:
            kwargs["num_workers"] = settings.dl_num_workers
        if "persistent_workers" not in kwargs:
            kwargs["persistent_workers"] = settings.dl_persistent_workers

        self.kwargs = copy.deepcopy(kwargs)

        if sampler is not None and distributed_sampler:
            raise ValueError("Cannot specify both `sampler` and `distributed_sampler`.")

        # custom sampler for efficient minibatching on sparse matrices
        if sampler is None:
            if self._chunk_shuffle:
                sampler = ChunkShuffleSampler(
                    indices, chunk_size=chunk_size, preload_nchunks=preload_nchunks
                )
            elif not distributed_sampler:
                sampler_cls = SequentialSampler if not shuffle else RandomSampler
                sampler = BatchSampler(
                    sampler=sampler_cls(self.dataset),
                    batch_size=batch_size,
                    drop_last=drop_last,
                )
            else:
                sampler = BatchDistributedSampler(
                    self.dataset,
                    batch_size=batch_size,
                    drop_last=drop_last,
                    drop_dataset_tail=drop_dataset_tail,
                    shuffle=shuffle,
                )
            # do not touch batch size here, sampler gives batched indices
            # This disables PyTorch automatic batching, which is necessary
            # for fast access to sparse matrices
            self.kwargs.update({"batch_size": None, "shuffle": False})

        self.kwargs.update({"sampler": sampler})

        if iter_ndarray:
            self.kwargs.update({"collate_fn": lambda x: x})

        super().__init__(self.dataset, **self.kwargs)

    def __len__(self) -> int:
        """Return the number of minibatches per epoch."""
        if not self._chunk_shuffle:
            return super().__len__()
        n_obs = len(self.indices)
        if self._chunk_drop_last:
            return n_obs // self._chunk_batch_size
        return ceil(n_obs / self._chunk_batch_size)

    def __iter__(self):
        """Iterate over minibatches."""
        if not self._chunk_shuffle:
            return super().__iter__()
        return self._iter_chunk_shuffle(super().__iter__())

    def _iter_chunk_shuffle(self, loaded_chunks):
        """Shuffle each group of loaded chunks in memory and split it into minibatches.

        Observations that do not fill a minibatch are carried over to the next group of chunks,
        so that only the last minibatch of an epoch can be smaller than ``batch_size``.
        """
        batch_size = self._chunk_batch_size
        remainder = None
        for loaded in loaded_chunks:
            n_loaded = len(next(iter(loaded.values())))
            permutation = torch.randperm(n_loaded)
            loaded = {key: _take(value, permutation) for key, value in loaded.items()}
            if remainder is not None:
                loaded = {key: _concatenate(remainder[key], loaded[key]) for key in loaded}
            n_loaded = len(next(iter(loaded.values())))
            n_full = (n_loaded // batch_size) * batch_size
            for start in range(0, n_full, batch_size):
                yield {key: value[start : start + batch_size] for key, value in loaded.items()}
            remainder = (
                {key: value[n_full:] for key, value in loaded.items()}
                if n_full < n_loaded
                else None
            )
        if remainder is not None and not self._chunk_drop_last:
            yield remainder


def _take(value, permutation: torch.Tensor):
    """Reorder the observations of a loaded array or tensor."""
    if isinstance(value, torch.Tensor):
        return value[permutation.to(value.device)]
    return value[permutation.numpy()]


def _concatenate(first, second):
    """Concatenate the observations of two loaded arrays or tensors."""
    if isinstance(first, torch.Tensor):
        return torch.cat([first, second])
    return np.concatenate([first, second])
