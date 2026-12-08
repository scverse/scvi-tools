import numpy as np
import pandas as pd

from scvi import REGISTRY_KEYS
from scvi.data import AnnDataManager
from scvi.data._utils import get_anndata_attribute

from ._ann_dataloader import AnnDataLoader
from ._concat_dataloader import ConcatDataLoader


def _group_indices_by_label(
    labels: np.ndarray,
    indices,
    indices_array: np.ndarray,
    unlabeled_category,
) -> list[np.ndarray]:
    """Group the loaded observations by label.

    Returns one array per labeled category in ``np.unique(labels)`` order (i.e., over all
    observations, excluding ``unlabeled_category``), holding the elements of ``indices_array``
    whose label is that category, in their order of appearance. Categories with no observation
    in ``indices`` get an empty array.

    Parameters
    ----------
    labels
        Labels of all observations.
    indices
        Indexer of the loaded observations into ``labels``.
    indices_array
        ``indices`` as an array.
    unlabeled_category
        Category to leave out.
    """
    unique_labels = np.unique(labels)
    subset_labels = labels[indices]

    # One pass over the observations instead of one comparison pass per category.
    groups = None
    try:
        codes = pd.Index(unique_labels).get_indexer(subset_labels)
        # Only trust the grouping if it agrees with ``==``, which is what defines membership
        # (e.g., NaN is never equal to itself).
        if not (codes < 0).any() and bool(np.all(unique_labels[codes] == subset_labels)):
            order = np.argsort(codes, kind="stable")
            counts = np.bincount(codes, minlength=len(unique_labels))
            groups = np.split(order, np.cumsum(counts)[:-1])
    except (TypeError, ValueError, pd.errors.InvalidIndexError):
        groups = None

    labeled_locs = []
    for i, label in enumerate(unique_labels):
        if label != unlabeled_category:
            if groups is not None:
                label_loc_idx = groups[i]
            else:
                label_loc_idx = np.where(subset_labels == label)[0]
            labeled_locs.append(indices_array[label_loc_idx])
    return labeled_locs


class SemiSupervisedDataLoader(ConcatDataLoader):
    """DataLoader that supports semisupervised training.

    Parameters
    ----------
    adata_manager
        :class:`~scvi.data.AnnDataManager` object that has been created via ``setup_anndata``.
    n_samples_per_label
        Number of subsamples for each label class to sample per epoch. By default, there
        is no label subsampling.
    indices
        The indices of the observations in the adata to load
    shuffle
        Whether the data should be shuffled
    batch_size
        minibatch size to load each iteration
    data_and_attributes
        Dictionary with keys representing keys in data registry (`adata_manager.data_registry`)
        and value equal to desired numpy loading type (later made into torch tensor).
        If `None`, defaults to all registered data.
    data_loader_kwargs
        Keyword arguments for :class:`~torch.utils.data.DataLoader`
    """

    def __init__(
        self,
        adata_manager: AnnDataManager,
        n_samples_per_label: int | None = None,
        indices: list[int] | None = None,
        shuffle: bool = False,
        batch_size: int = 128,
        data_and_attributes: dict | None = None,
        drop_last: bool | int = False,
        **data_loader_kwargs,
    ):
        adata = adata_manager.adata
        if indices is None:
            indices = np.arange(adata.n_obs)

        self.indices = np.asarray(indices)
        self.data_loader_kwargs = data_loader_kwargs

        if len(self.indices) == 0:
            return None

        self.n_samples_per_label = n_samples_per_label

        labels_state_registry = adata_manager.get_state_registry(REGISTRY_KEYS.LABELS_KEY)
        labels = get_anndata_attribute(
            adata_manager.adata,
            adata_manager.data_registry.labels.attr_name,
            labels_state_registry.original_key,
            mod_key=getattr(adata_manager.data_registry.labels, "mod_key", None),
        ).ravel()

        # save a nested list of the indices per labeled category
        self.labeled_locs = _group_indices_by_label(
            labels, indices, self.indices, labels_state_registry.unlabeled_category
        )
        labelled_idx = self.subsample_labels()

        super().__init__(
            adata_manager=adata_manager,
            indices_list=[self.indices, labelled_idx],
            shuffle=shuffle,
            batch_size=batch_size,
            data_and_attributes=data_and_attributes,
            drop_last=drop_last,
            **self.data_loader_kwargs,
        )

    def resample_labels(self):
        """Resamples the labeled data."""
        labelled_idx = self.subsample_labels()
        # self.dataloaders[0] iterates over full_indices
        # self.dataloaders[1] iterates over the labelled_indices
        # change the indices of the labelled set
        self.dataloaders[1] = AnnDataLoader(
            self.adata_manager,
            indices=labelled_idx,
            shuffle=self._shuffle,
            batch_size=self._batch_size,
            data_and_attributes=self.data_and_attributes,
            drop_last=self._drop_last,
            **self.data_loader_kwargs,
        )

    def subsample_labels(self):
        """Subsamples each label class by taking up to n_samples_per_label samples per class."""
        if self.n_samples_per_label is None:
            return np.concatenate(self.labeled_locs)

        sample_idx = []
        for loc in self.labeled_locs:
            if len(loc) < self.n_samples_per_label:
                sample_idx.append(loc)
            else:
                label_subset = np.random.choice(loc, self.n_samples_per_label, replace=False)
                sample_idx.append(label_subset)
        sample_idx = np.concatenate(sample_idx)
        return sample_idx
