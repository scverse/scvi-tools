import numpy as np
import pytest

import scvi
from scvi.dataloaders import SemiSupervisedDataLoader
from scvi.dataloaders._semi_dataloader import _group_indices_by_label


def _reference(labels, indices, indices_array, unlabeled_category):
    """The original one-comparison-pass-per-category implementation."""
    labeled_locs = []
    for label in np.unique(labels):
        if label != unlabeled_category:
            label_loc_idx = np.where(labels[indices] == label)[0]
            labeled_locs.append(indices_array[label_loc_idx])
    return labeled_locs


def _assert_same(labels, indices, unlabeled_category):
    indices_array = np.asarray(indices)
    expected = _reference(labels, indices, indices_array, unlabeled_category)
    observed = _group_indices_by_label(labels, indices, indices_array, unlabeled_category)
    assert len(observed) == len(expected)
    for obs, exp in zip(observed, expected, strict=True):
        assert obs.dtype == exp.dtype
        np.testing.assert_array_equal(obs, exp)
    return observed


def _labels(kind: str, n: int, rng) -> np.ndarray:
    if kind == "str_object":
        return rng.choice(["Unknown", "B cell", "T cell", "NK", "mono"], size=n).astype(object)
    if kind == "str_unicode":
        return rng.choice(["Unknown", "B cell", "T cell", "NK", "mono"], size=n)
    if kind == "int":
        return rng.integers(0, 6, size=n)
    if kind == "float_nan":
        labels = rng.integers(0, 4, size=n).astype(float)
        labels[rng.random(n) < 0.2] = np.nan
        return labels
    if kind == "object_nan":
        labels = rng.choice(["Unknown", "a", "b"], size=n).astype(object)
        labels[::7] = np.nan
        return labels
    raise ValueError(kind)


@pytest.mark.parametrize("kind", ["str_object", "str_unicode", "int", "float_nan"])
@pytest.mark.parametrize("indices_kind", ["all", "shuffled_subset", "list", "empty_label"])
def test_group_indices_by_label_matches_reference(kind: str, indices_kind: str):
    rng = np.random.default_rng(0)
    n = 500
    labels = _labels(kind, n, rng)
    unlabeled = 0 if kind in ("int", "float_nan") else "Unknown"
    if indices_kind == "all":
        indices = np.arange(n)
    elif indices_kind == "shuffled_subset":
        indices = rng.permutation(n)[:200]
    elif indices_kind == "list":
        indices = rng.permutation(n)[:50].tolist()
    else:
        # one labeled category is absent from the loaded observations
        absent = np.unique(labels)[-1] if kind != "float_nan" else 3.0
        indices = np.where(labels != absent)[0][:150]
    observed = _assert_same(labels, indices, unlabeled)
    if indices_kind == "empty_label" and kind != "float_nan":
        assert len(observed[-1]) == 0


def test_group_indices_by_label_unorderable_labels():
    labels = _labels("object_nan", 300, np.random.default_rng(1))
    with pytest.raises(TypeError):
        np.unique(labels)  # the reference fails the same way; nothing to group


@pytest.mark.parametrize("n_samples_per_label", [None, 5])
def test_semisupervised_dataloader_labeled_locs(n_samples_per_label):
    adata = scvi.data.synthetic_iid(batch_size=100, n_batches=2, n_labels=4)
    scvi.model.SCANVI.setup_anndata(
        adata, batch_key="batch", labels_key="labels", unlabeled_category="label_0"
    )
    model = scvi.model.SCANVI(adata)
    labels = adata.obs["labels"].to_numpy()

    # drop every "label_3" cell from the loaded indices: its entry must be an empty array
    indices = np.random.default_rng(2).permutation(np.where(labels != "label_3")[0])
    dl = SemiSupervisedDataLoader(
        model.adata_manager,
        indices=indices,
        batch_size=32,
        n_samples_per_label=n_samples_per_label,
    )
    expected = _reference(labels, indices, indices, "label_0")
    assert len(dl.labeled_locs) == len(expected) == 3
    for obs, exp in zip(dl.labeled_locs, expected, strict=True):
        assert obs.dtype == exp.dtype
        np.testing.assert_array_equal(obs, exp)
    assert len(dl.labeled_locs[-1]) == 0
    for loc in dl.labeled_locs[:-1]:
        assert set(labels[loc]) <= {"label_1", "label_2"}
        assert len(set(labels[loc])) == 1
    labelled_idx = dl.dataloaders[1].indices
    if n_samples_per_label is None:
        np.testing.assert_array_equal(labelled_idx, np.concatenate(expected))
    else:
        assert len(labelled_idx) == 2 * n_samples_per_label
