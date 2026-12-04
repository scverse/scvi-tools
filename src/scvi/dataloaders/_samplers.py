from math import ceil

import numpy as np
import torch
from torch.utils.data import Dataset, DistributedSampler, Sampler


class BatchDistributedSampler(DistributedSampler):
    """``EXPERIMENTAL`` Sampler that restricts to loading from a subset of the dataset.

    In contrast to :class:`~torch.utils.data.distributed.DistributedSampler`,
    retrieves a minibatch of data with one call to the dataset's `__getitem__`
    for efficient access to sparse data.

    Parameters
    ----------
    dataset
        :class:`~torch.utils.data.Dataset` instance to sample from.
    batch_size
        Minibatch size to load each iteration for each replica. Thus, the
        effective minibatch size is `batch_size` * `num_replicas`.
    drop_last
        If `True` and the dataset is not evenly divisible by `batch_size`, the last
        incomplete batch is dropped. If `False` and the dataset is not evenly divisible
        by `batch_size`, then the last batch will be smaller than `batch_size`.
    drop_dataset_tail
        If `True` the sampler will drop the tail of the dataset to make it evenly
        divisible by the number of replicas. If `False`, then the sampler will add extra
        indices to make the dataset evenly divisible by the number of replicas.
    **kwargs
        Additional keyword arguments passed into
        :class:`~torch.utils.data.distributed.DistributedSampler`.
    """

    def __init__(
        self,
        dataset: Dataset,
        batch_size: int = 128,
        drop_last: bool = False,
        drop_dataset_tail: bool = False,
        **kwargs,
    ):
        super().__init__(dataset, drop_last=drop_dataset_tail, **kwargs)
        self.batch_size = batch_size
        self.drop_last_batch = drop_last  # drop_last already defined in parent

    def __iter__(self):
        """Iterates over a subset of indices from the dataset.

        Based on :meth:`~torch.utils.data.BatchSampler.__iter__`.

        Notes
        -----
        `super().__iter__()` iterates over a subset of the dataset based on the current
        `rank` and `num_replicas`.
        """
        sampler_iter = super().__iter__()
        if self.drop_last_batch:
            while True:
                try:
                    batch = [next(sampler_iter) for _ in range(self.batch_size)]
                    yield batch
                except StopIteration:
                    break
        else:
            batch = [0] * self.batch_size
            idx_in_batch = 0
            for idx in sampler_iter:
                batch[idx_in_batch] = idx
                idx_in_batch += 1
                if idx_in_batch == self.batch_size:
                    yield batch
                    idx_in_batch = 0
                    batch = [0] * self.batch_size
            if idx_in_batch > 0:
                yield batch[:idx_in_batch]

    def __len__(self) -> int:
        """Return the number of batches (not individual samples) per replica.

        The parent :class:`~torch.utils.data.DistributedSampler` returns the
        number of *samples* assigned to this replica.  Since ``__iter__``
        groups those samples into batches of ``self.batch_size``, the
        DataLoader (which sets ``batch_size=None``) must report the correct
        number of *batches* so that Lightning can detect the last batch and
        trigger validation.
        """
        per_replica_samples = self.num_samples  # from DistributedSampler
        if self.drop_last_batch:
            return per_replica_samples // self.batch_size
        return ceil(per_replica_samples / self.batch_size)


class ChunkShuffleSampler(Sampler):
    """``EXPERIMENTAL`` Sampler that shuffles contiguous chunks of observations.

    Meant for data that is slow to access at random, e.g., an :class:`~anndata.AnnData` object
    backed on disk. The observations to load are split into chunks that are contiguous in the
    underlying data. Each iteration yields the positions of ``preload_nchunks`` randomly chosen
    chunks, which can be read with a few sequential reads. The consumer is expected to shuffle
    the observations of these chunks in memory and split them into minibatches, as
    :class:`~scvi.dataloaders.AnnDataLoader` does when given ``chunk_size``.

    The randomness of a minibatch is thus limited to ``chunk_size * preload_nchunks``
    observations drawn from ``preload_nchunks`` places of the data, instead of the whole data.

    Parameters
    ----------
    indices
        Indices of the observations to load in the underlying data, in the order of the dataset
        this sampler is used with (i.e., position ``i`` of the dataset is observation
        ``indices[i]``).
    chunk_size
        Number of observations per chunk.
    preload_nchunks
        Number of chunks yielded together.
    """

    def __init__(self, indices, chunk_size: int, preload_nchunks: int = 32):
        if not isinstance(chunk_size, int | np.integer) or chunk_size < 1:
            raise ValueError("`chunk_size` must be a positive integer.")
        if not isinstance(preload_nchunks, int | np.integer) or preload_nchunks < 1:
            raise ValueError("`preload_nchunks` must be a positive integer.")
        self.chunk_size = int(chunk_size)
        self.preload_nchunks = int(preload_nchunks)
        # positions of the dataset, ordered by where the observations are in the data
        self._order = np.argsort(np.asarray(indices), kind="stable")
        self.n_chunks = ceil(len(self._order) / self.chunk_size)

    def __iter__(self):
        """Iterates over lists of dataset positions, ``preload_nchunks`` chunks at a time."""
        chunk_order = torch.randperm(self.n_chunks).numpy()
        for start in range(0, self.n_chunks, self.preload_nchunks):
            chunks = np.sort(chunk_order[start : start + self.preload_nchunks])
            yield np.concatenate(
                [self._order[c * self.chunk_size : (c + 1) * self.chunk_size] for c in chunks]
            ).tolist()

    def __len__(self) -> int:
        """Return the number of groups of chunks yielded per epoch."""
        return ceil(self.n_chunks / self.preload_nchunks)
