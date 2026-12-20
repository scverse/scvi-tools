import gc
import weakref
from itertools import islice

import numpy as np

import scvi
from scvi import REGISTRY_KEYS
from scvi.dataloaders import ConcatDataLoader, SemiSupervisedDataLoader
from scvi.dataloaders._concat_dataloader import _cycle
from tests.data.utils import generic_setup_adata_manager


class _CountingIterable:
    def __init__(self, items):
        self.items = items
        self.n_iters = 0

    def __iter__(self):
        self.n_iters += 1
        return iter(self.items)


def test_cycle_reiterates_instead_of_caching():
    source = _CountingIterable([1, 2, 3])
    it = _cycle(source)
    assert [next(it) for _ in range(8)] == [1, 2, 3, 1, 2, 3, 1, 2]
    # ``itertools.cycle`` would iterate the source once and replay its saved copies.
    assert source.n_iters == 3


def test_cycle_empty_iterable_terminates():
    source = _CountingIterable([])
    assert list(_cycle(source)) == []
    assert source.n_iters == 1


def _manager():
    adata = scvi.data.synthetic_iid()
    return generic_setup_adata_manager(adata, batch_key="batch", labels_key="labels"), adata


def test_concat_dataloader_cycles_shorter_loader():
    manager, adata = _manager()
    large = np.arange(300)
    small = np.arange(300, 340)
    dl = ConcatDataLoader(manager, indices_list=[large, small], batch_size=20, shuffle=False)
    assert len(dl) == 15
    # consume exactly one epoch, as the trainer does (it never asks for a batch past len(dl))
    batches = list(islice(dl, len(dl)))
    assert len(batches) == 15
    x = np.asarray(adata.X)
    for i, (b_large, b_small) in enumerate(batches):
        np.testing.assert_array_equal(
            b_large[REGISTRY_KEYS.X_KEY].numpy(), x[large[i * 20 : (i + 1) * 20]]
        )
        # the two-batch small loader is cycled: 0, 1, 0, 1, ...
        j = i % 2
        np.testing.assert_array_equal(
            b_small[REGISTRY_KEYS.X_KEY].numpy(), x[small[j * 20 : (j + 1) * 20]]
        )


def test_concat_dataloader_does_not_retain_cycled_batches():
    manager, _ = _manager()
    dl = ConcatDataLoader(
        manager, indices_list=[np.arange(400), np.arange(100)], batch_size=20, shuffle=True
    )
    refs = []
    it = iter(dl)
    for _ in range(12):  # more than two passes over the 5-batch cycled loader
        _, b_small = next(it)
        refs.append(weakref.ref(b_small[REGISTRY_KEYS.X_KEY]))
        del b_small
    gc.collect()
    # Only the iterator is alive. It may still reference the batch it yielded last, but with
    # ``itertools.cycle`` every batch of the first pass would stay cached in it.
    assert sum(r() is not None for r in refs) <= 1
    del it


def test_semisupervised_dataloader_does_not_retain_labelled_batches():
    _, adata = _manager()
    scvi.model.SCANVI.setup_anndata(
        adata, batch_key="batch", labels_key="labels", unlabeled_category="label_0"
    )
    model = scvi.model.SCANVI(adata)
    dl = SemiSupervisedDataLoader(
        model.adata_manager, indices=np.arange(adata.n_obs), batch_size=20, shuffle=True
    )
    refs = []
    it = iter(dl)
    for _ in range(len(dl)):
        _, b_labelled = next(it)
        refs.append(weakref.ref(b_labelled[REGISTRY_KEYS.X_KEY]))
        del b_labelled
    gc.collect()
    assert sum(r() is not None for r in refs) <= 1
    del it
