from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import torch

import scvi
from scvi import REGISTRY_KEYS
from scvi.dataloaders import AnnDataLoader
from tests.data.utils import generic_setup_adata_manager

N_OBS = 400  # synthetic_iid default: 2 batches x 200 cells


def _adata(x_format: str = "csr"):
    adata = scvi.data.synthetic_iid()
    rng = np.random.default_rng(0)
    dense = np.asarray(adata.X, dtype=np.float32)
    dense[rng.random(dense.shape) < 0.5] = 0  # make it actually sparse
    if x_format == "dense":
        adata.X = dense
    elif x_format == "dense_fortran":
        adata.X = np.asfortranarray(dense)
    else:
        adata.X = getattr(sp, x_format)(dense)
    adata.obs["cat1"] = rng.integers(0, 5, size=adata.n_obs)
    adata.obs["cat2"] = rng.choice(["a", "b", "c"], size=adata.n_obs)
    adata.obs["cont1"] = rng.normal(size=adata.n_obs)
    adata.obs["cont2"] = rng.integers(0, 10, size=adata.n_obs)  # mixed int/float frame
    return adata, dense


def _manager(adata):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return generic_setup_adata_manager(
            adata,
            batch_key="batch",
            labels_key="labels",
            categorical_covariate_keys=["cat1", "cat2"],
            continuous_covariate_keys=["cont1", "cont2"],
        )


def _expected(adata, dense, idx):
    """Reference batch computed straight from the AnnData, as the pre-cache code did."""
    return {
        REGISTRY_KEYS.X_KEY: dense[idx].astype(np.float32),
        REGISTRY_KEYS.BATCH_KEY: adata.obs["_scvi_batch"]
        .to_numpy()[idx]
        .reshape(-1, 1)
        .astype(np.int64),
        REGISTRY_KEYS.LABELS_KEY: adata.obs["_scvi_labels"]
        .to_numpy()[idx]
        .reshape(-1, 1)
        .astype(np.int64),
        REGISTRY_KEYS.CAT_COVS_KEY: adata.obsm["_scvi_extra_categorical_covs"]
        .iloc[idx, :]
        .to_numpy()
        .astype(np.int64),
        REGISTRY_KEYS.CONT_COVS_KEY: adata.obsm["_scvi_extra_continuous_covs"]
        .iloc[idx, :]
        .to_numpy()
        .astype(np.float32),
    }


def test_unsupported_data_type_raises():
    """An unsupported registered type must raise, not reuse the previous key's slice."""
    adata, _ = _adata("csr_matrix")
    manager = _manager(adata)
    dataset = manager.create_torch_dataset(
        data_and_attributes=[REGISTRY_KEYS.X_KEY, REGISTRY_KEYS.BATCH_KEY]
    )
    dataset.data[REGISTRY_KEYS.BATCH_KEY] = [0] * adata.n_obs  # a list is not supported
    with pytest.raises(TypeError, match="not a supported type"):
        dataset[[0, 1, 2]]


@pytest.mark.parametrize(
    "x_format",
    ["csr_matrix", "csc_matrix", "csr_array", "csc_array", "dense", "dense_fortran"],
)
@pytest.mark.parametrize("index_kind", ["list", "array", "slice", "int"])
def test_getitem_matches_reference(x_format: str, index_kind: str):
    adata, dense = _adata(x_format)
    manager = _manager(adata)
    dataset = manager.create_torch_dataset()

    rng = np.random.default_rng(1)
    idx = rng.choice(N_OBS, size=37, replace=False)  # unsorted, as a shuffled sampler yields
    if index_kind == "list":
        query, ref_idx = idx.tolist(), idx
    elif index_kind == "array":
        query, ref_idx = idx, idx
    elif index_kind == "slice":
        query, ref_idx = slice(10, 60, 3), np.arange(10, 60, 3)
    else:
        query, ref_idx = 7, np.array([7])

    out = dataset[query]
    expected = _expected(adata, dense, ref_idx)
    assert set(out) == set(expected)
    for key, ref in expected.items():
        assert isinstance(out[key], np.ndarray)
        assert out[key].dtype == ref.dtype, key
        np.testing.assert_array_equal(out[key], ref, err_msg=key)


@pytest.mark.parametrize("x_format", ["csc_matrix", "csc_array"])
def test_non_csr_converted_once_without_mutating_adata(x_format: str):
    adata, _ = _adata(x_format)
    manager = _manager(adata)
    original = adata.X
    original_format = original.format
    dataset = manager.create_torch_dataset()

    cached = dataset.data[REGISTRY_KEYS.X_KEY]
    assert sp.issparse(cached)
    assert cached.format == "csr"
    assert dataset.data[REGISTRY_KEYS.X_KEY] is cached  # converted once, then reused
    # the user's AnnData is left untouched
    assert adata.X is original
    assert adata.X.format == original_format


def test_csr_is_not_copied():
    adata, _ = _adata("csr_matrix")
    manager = _manager(adata)
    dataset = manager.create_torch_dataset()
    assert dataset.data[REGISTRY_KEYS.X_KEY] is adata.X


@pytest.mark.parametrize("x_format", ["csr_matrix", "csc_matrix", "csr_array", "csc_array"])
def test_non_csr_warns(x_format: str):
    adata, _ = _adata(x_format)
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        generic_setup_adata_manager(adata, batch_key="batch")
    csr_warnings = [w for w in record if "formatted as CSR" in str(w.message)]
    assert len(csr_warnings) == (0 if x_format.startswith("csr") else 1)


@pytest.mark.parametrize("x_format", ["csr_matrix", "csc_matrix", "csr_array", "csc_array"])
def test_load_sparse_tensor_keeps_layout(x_format: str):
    adata, dense = _adata(x_format)
    manager = _manager(adata)
    dataset = manager.create_torch_dataset(load_sparse_tensor=True)
    idx = np.random.default_rng(2).choice(N_OBS, size=20, replace=False)
    x = dataset[idx][REGISTRY_KEYS.X_KEY]
    expected_layout = torch.sparse_csr if x_format.startswith("csr") else torch.sparse_csc
    assert x.layout is expected_layout
    np.testing.assert_array_equal(x.to_dense().numpy(), dense[idx])


def test_dataframe_covariates_cached_as_contiguous_ndarray():
    adata, _ = _adata("csr_matrix")
    manager = _manager(adata)
    dataset = manager.create_torch_dataset()
    for key, dtype in (
        (REGISTRY_KEYS.CAT_COVS_KEY, np.int64),
        (REGISTRY_KEYS.CONT_COVS_KEY, np.float32),
    ):
        cached = dataset.data[key]
        assert isinstance(cached, np.ndarray)
        assert cached.flags["C_CONTIGUOUS"]
        assert cached.dtype == dtype
    # the registered DataFrames are untouched
    assert isinstance(adata.obsm["_scvi_extra_categorical_covs"], pd.DataFrame)
    assert isinstance(adata.obsm["_scvi_extra_continuous_covs"], pd.DataFrame)


def test_cache_invalidated_when_keys_and_dtypes_reassigned():
    adata, dense = _adata("csr_matrix")
    manager = _manager(adata)
    dataset = manager.create_torch_dataset()
    idx = [5, 3, 9]
    assert dataset[idx][REGISTRY_KEYS.CONT_COVS_KEY].dtype == np.float32
    first_cache = dataset.data

    dataset.keys_and_dtypes = {
        REGISTRY_KEYS.X_KEY: np.float64,
        REGISTRY_KEYS.CONT_COVS_KEY: np.float64,
    }
    assert dataset.data is not first_cache
    assert set(dataset.data) == {REGISTRY_KEYS.X_KEY, REGISTRY_KEYS.CONT_COVS_KEY}
    out = dataset[idx]
    assert out[REGISTRY_KEYS.X_KEY].dtype == np.float64
    assert out[REGISTRY_KEYS.CONT_COVS_KEY].dtype == np.float64
    np.testing.assert_array_equal(out[REGISTRY_KEYS.X_KEY], dense[idx].astype(np.float64))
    np.testing.assert_array_equal(
        out[REGISTRY_KEYS.CONT_COVS_KEY],
        adata.obsm["_scvi_extra_continuous_covs"].iloc[idx, :].to_numpy().astype(np.float64),
    )


@pytest.mark.parametrize("x_format", ["csr_matrix", "csc_matrix", "dense"])
def test_anndataloader_batches_match_reference(x_format: str):
    adata, dense = _adata(x_format)
    manager = _manager(adata)
    indices = np.random.default_rng(3).permutation(N_OBS)[:250]
    dl = AnnDataLoader(manager, indices=indices, batch_size=64, shuffle=False)
    seen = 0
    for batch in dl:
        n = batch[REGISTRY_KEYS.X_KEY].shape[0]
        ref_idx = indices[seen : seen + n]
        expected = _expected(adata, dense, ref_idx)
        for key, ref in expected.items():
            assert isinstance(batch[key], torch.Tensor)
            np.testing.assert_array_equal(batch[key].numpy(), ref, err_msg=key)
        seen += n
    assert seen == len(indices)
