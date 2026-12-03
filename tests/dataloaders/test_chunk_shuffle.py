import os
from math import ceil

import anndata
import numpy as np
import pytest
import scipy.sparse as sp
import torch

import scvi
from scvi import REGISTRY_KEYS
from scvi.dataloaders import AnnDataLoader, DataSplitter
from scvi.dataloaders._samplers import ChunkShuffleSampler
from tests.data.utils import generic_setup_adata_manager

N_OBS, N_VARS = 1000, 30


def _make_adata(sparse: bool = True) -> anndata.AnnData:
    rng = np.random.default_rng(0)
    x = rng.poisson(1.0, size=(N_OBS, N_VARS)).astype(np.float32)
    # first column identifies the observation, so batches can be traced back to rows
    x[:, 0] = np.arange(N_OBS)
    adata = anndata.AnnData(sp.csr_matrix(x) if sparse else x)
    adata.obs["batch"] = rng.choice(["a", "b"], size=N_OBS)
    adata.obs["row"] = np.arange(N_OBS)
    return adata


@pytest.fixture(params=["backed_sparse", "backed_dense", "memory"])
def manager_and_x(request, save_path):
    adata = _make_adata(sparse=request.param != "backed_dense")
    x = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
    if request.param != "memory":
        path = os.path.join(save_path, f"chunk_shuffle_{request.param}.h5ad")
        adata.write_h5ad(path)
        adata = anndata.read_h5ad(path, backed="r+")
        assert adata.isbacked
    manager = generic_setup_adata_manager(
        adata, batch_key="batch", continuous_covariate_keys=["row"]
    )
    yield manager, x
    if adata.isbacked:
        adata.file.close()


def _rows(batch) -> np.ndarray:
    return batch[REGISTRY_KEYS.X_KEY][:, 0].numpy().astype(int)


def test_chunk_shuffle_sampler():
    indices = np.random.default_rng(0).permutation(500)[:333]
    sampler = ChunkShuffleSampler(indices, chunk_size=20, preload_nchunks=4)
    assert len(sampler) == ceil(ceil(333 / 20) / 4)
    torch.manual_seed(0)
    groups = list(sampler)
    assert len(groups) == len(sampler)
    positions = np.concatenate(groups)
    # every position of the subset exactly once per epoch
    np.testing.assert_array_equal(np.sort(positions), np.arange(333))
    sorted_indices = np.sort(indices)
    for group in groups:
        assert isinstance(group, list)
        assert len(group) <= 20 * 4
        loaded = np.sort(indices[group])
        # each group is at most `preload_nchunks` runs that are contiguous in sorted `indices`
        ranks = np.searchsorted(sorted_indices, loaded)
        assert (np.diff(ranks) != 1).sum() <= 4 - 1
    # chunk order is reshuffled every epoch
    assert any(a != b for a, b in zip(groups, list(sampler), strict=True))


@pytest.mark.parametrize("bad", [{"chunk_size": 0}, {"preload_nchunks": 0}])
def test_chunk_shuffle_sampler_invalid(bad):
    kwargs = {"chunk_size": 16, "preload_nchunks": 2, **bad}
    with pytest.raises(ValueError):
        ChunkShuffleSampler(np.arange(10), **kwargs)


@pytest.mark.parametrize("drop_last", [False, True])
@pytest.mark.parametrize("batch_size", [64, 100])
def test_chunk_shuffle_loader_covers_indices_once(manager_and_x, drop_last, batch_size):
    manager, x = manager_and_x
    indices = np.random.default_rng(1).permutation(N_OBS)[:777]
    dl = AnnDataLoader(
        manager,
        indices=indices,
        batch_size=batch_size,
        shuffle=True,
        drop_last=drop_last,
        chunk_size=32,
        preload_nchunks=5,  # 160 rows per read: not a multiple of either batch size
    )
    n_expected = 777 // batch_size if drop_last else ceil(777 / batch_size)
    assert len(dl) == n_expected

    torch.manual_seed(0)
    batches = list(dl)
    assert len(batches) == n_expected
    sizes = [len(b[REGISTRY_KEYS.X_KEY]) for b in batches]
    if drop_last:
        assert sizes == [batch_size] * n_expected
    else:
        assert sizes[:-1] == [batch_size] * (n_expected - 1)
        assert sizes[-1] == 777 - batch_size * (n_expected - 1)

    rows = np.concatenate([_rows(b) for b in batches])
    assert len(np.unique(rows)) == len(rows)
    assert set(rows) <= set(indices)
    if not drop_last:
        np.testing.assert_array_equal(np.sort(rows), np.sort(indices))
    # shuffled: neither the order of `indices` nor sorted order
    assert not np.array_equal(rows, indices[: len(rows)])
    assert not np.array_equal(rows, np.sort(rows))

    # every key of a batch stays aligned with its observation
    batch_codes = manager.adata.obs["_scvi_batch"].to_numpy()
    for b in batches:
        r = _rows(b)
        assert isinstance(b[REGISTRY_KEYS.X_KEY], torch.Tensor)
        np.testing.assert_array_equal(b[REGISTRY_KEYS.X_KEY].numpy(), x[r])
        np.testing.assert_array_equal(b[REGISTRY_KEYS.BATCH_KEY].numpy().ravel(), batch_codes[r])
        np.testing.assert_array_equal(b[REGISTRY_KEYS.CONT_COVS_KEY].numpy().ravel(), r)

    # a second epoch is a different shuffle of the same observations
    rows2 = np.concatenate([_rows(b) for b in dl])
    assert not np.array_equal(rows, rows2)
    if not drop_last:
        np.testing.assert_array_equal(np.sort(rows2), np.sort(indices))


def test_chunk_shuffle_reads_contiguous_chunks(manager_and_x, monkeypatch):
    """Rows are requested from the dataset a few contiguous runs at a time."""
    manager, _ = manager_and_x
    dl = AnnDataLoader(manager, batch_size=50, shuffle=True, chunk_size=40, preload_nchunks=3)
    requests = []
    dataset = dl.dataset.dataset  # AnnTorchDataset under the Subset
    original = type(dataset).__getitem__

    def spy(self, indexes):
        requests.append(np.sort(np.asarray(indexes)))
        return original(self, indexes)

    monkeypatch.setattr(type(dataset), "__getitem__", spy)
    n_batches = sum(1 for _ in dl)
    assert n_batches == N_OBS // 50
    assert len(requests) == ceil((N_OBS / 40) / 3)  # far fewer reads than batches
    for req in requests:
        assert len(req) <= 120
        assert (np.diff(req) != 1).sum() <= 2


def test_chunk_shuffle_iter_ndarray(manager_and_x):
    manager, x = manager_and_x
    dl = AnnDataLoader(
        manager, batch_size=128, shuffle=True, chunk_size=64, preload_nchunks=2, iter_ndarray=True
    )
    rows = []
    for b in dl:
        assert isinstance(b[REGISTRY_KEYS.X_KEY], np.ndarray)
        r = b[REGISTRY_KEYS.X_KEY][:, 0].astype(int)
        np.testing.assert_array_equal(b[REGISTRY_KEYS.X_KEY], x[r])
        rows.append(r)
    np.testing.assert_array_equal(np.sort(np.concatenate(rows)), np.arange(N_OBS))


def test_chunk_shuffle_default_is_unchanged(manager_and_x):
    """Without `chunk_size`, the loader is the same sampler-per-minibatch loader as before."""
    manager, x = manager_and_x
    indices = np.random.default_rng(2).permutation(N_OBS)[:300]
    dl = AnnDataLoader(manager, indices=indices, batch_size=64, shuffle=True)
    assert isinstance(dl.sampler, torch.utils.data.BatchSampler)
    assert isinstance(dl.sampler.sampler, torch.utils.data.RandomSampler)
    assert len(dl) == ceil(300 / 64)

    torch.manual_seed(3)
    rows = np.concatenate([_rows(b) for b in dl])
    # the shuffled order is exactly the one a plain torch loader draws from this seed
    torch.manual_seed(3)
    reference = torch.utils.data.DataLoader(
        np.arange(300),
        sampler=torch.utils.data.BatchSampler(
            torch.utils.data.RandomSampler(range(300)), batch_size=64, drop_last=False
        ),
        batch_size=None,
    )
    expected = [indices[np.asarray(positions)] for positions in reference]
    if manager.adata.isbacked:  # backed batches are sorted within each minibatch
        expected = [np.sort(e) for e in expected]
    expected = np.concatenate(expected)
    np.testing.assert_array_equal(rows, expected)

    # `chunk_size` is ignored when not shuffling
    dl_seq = AnnDataLoader(manager, indices=np.arange(200), batch_size=64, chunk_size=32)
    assert isinstance(dl_seq.sampler.sampler, torch.utils.data.SequentialSampler)
    np.testing.assert_array_equal(np.concatenate([_rows(b) for b in dl_seq]), np.arange(200))


def test_chunk_shuffle_invalid_combinations(manager_and_x):
    manager, _ = manager_and_x
    sampler = torch.utils.data.SequentialSampler(range(N_OBS))
    with pytest.raises(ValueError, match="chunk_size"):
        AnnDataLoader(manager, shuffle=True, chunk_size=32, distributed_sampler=True)
    with pytest.raises(ValueError, match="chunk_size"):
        AnnDataLoader(manager, sampler=sampler, chunk_size=32)
    with pytest.raises(ValueError, match="chunk_size"):
        AnnDataLoader(manager, shuffle=True, chunk_size=32, load_sparse_tensor=True)
    with pytest.raises(ValueError):
        AnnDataLoader(manager, shuffle=True, chunk_size=-1)


def test_chunk_shuffle_datasplitter_and_training(save_path):
    adata = _make_adata()
    adata.X[:, 0] = 1.0  # plain counts for training
    path = os.path.join(save_path, "chunk_shuffle_train.h5ad")
    adata.write_h5ad(path)
    adata = anndata.read_h5ad(path, backed="r+")
    scvi.model.SCVI.setup_anndata(adata, batch_key="batch")
    model = scvi.model.SCVI(adata, n_latent=5)

    splitter = DataSplitter(
        model.adata_manager, train_size=0.8, batch_size=64, chunk_size=32, preload_nchunks=4
    )
    splitter.setup()
    train_dl = splitter.train_dataloader()
    assert isinstance(train_dl.sampler, ChunkShuffleSampler)
    assert len(train_dl) == ceil(splitter.n_train / 64)
    assert sum(len(b[REGISTRY_KEYS.X_KEY]) for b in train_dl) == splitter.n_train
    val_dl = splitter.val_dataloader()  # not shuffled: unaffected
    assert isinstance(val_dl.sampler.sampler, torch.utils.data.SequentialSampler)

    model.train(
        max_epochs=2,
        batch_size=64,
        train_size=0.8,
        check_val_every_n_epoch=1,
        datasplitter_kwargs={"chunk_size": 32, "preload_nchunks": 4},
    )
    assert len(model.history["elbo_train"]) == 2
    assert np.isfinite(model.history["elbo_train"].to_numpy().astype(float)).all()
    assert model.get_latent_representation().shape == (N_OBS, 5)
    adata.file.close()


def test_chunk_shuffle_semisupervised_training():
    # SemiSupervisedDataLoader wraps AnnDataLoaders in a ConcatDataLoader, which must not
    # forward the AnnDataLoader-only options to torch's DataLoader
    adata = _make_adata()
    adata.X[:, 0] = 1.0
    adata.obs["labels"] = np.random.default_rng(0).choice(["x", "y", "unknown"], size=N_OBS)
    scvi.model.SCANVI.setup_anndata(
        adata, batch_key="batch", labels_key="labels", unlabeled_category="unknown"
    )
    model = scvi.model.SCANVI(adata, n_latent=5)
    model.train(
        max_epochs=1,
        batch_size=64,
        datasplitter_kwargs={"chunk_size": 32, "preload_nchunks": 4},
    )
    assert len(model.history["elbo_train"]) == 1
