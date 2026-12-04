"""Regression tests for the model-level inference performance / correctness audit."""

from __future__ import annotations

import numpy as np
import pytest
import torch

import scvi
from scvi.data import synthetic_iid
from scvi.model import AUTOZI, SCVI, TOTALVI

# --------------------------------------------------------------------------------------
# A. correctness bugs
# --------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def totalvi_model():
    adata = synthetic_iid(n_batches=3)
    TOTALVI.setup_anndata(
        adata,
        batch_key="batch",
        protein_expression_obsm_key="protein_expression",
        protein_names_uns_key="protein_names",
    )
    model = TOTALVI(adata, n_latent=5)
    model.train(1, train_size=0.5)
    return model


def test_totalvi_library_size_with_transform_batch_list(totalvi_model):
    """``library_size`` must scale the batch-averaged expression exactly once."""
    model = totalvi_model
    tb = ["batch_0", "batch_1", "batch_2"]
    torch.manual_seed(0)
    ref, _ = model.get_normalized_expression(transform_batch=tb, library_size=1, return_numpy=True)
    torch.manual_seed(0)
    out, _ = model.get_normalized_expression(
        transform_batch=tb, library_size=10, return_numpy=True
    )
    np.testing.assert_allclose(out, 10 * ref, rtol=1e-5)
    # scale sums to one over genes, hence rows sum to library_size
    np.testing.assert_allclose(out.sum(1), 10.0, rtol=1e-4)


def test_autozi_summary_string():
    adata = synthetic_iid()
    AUTOZI.setup_anndata(adata, batch_key="batch", labels_key="labels")
    model = AUTOZI(adata)
    assert "AutoZI Model with the following params" in model._model_summary_string
    assert "AutoZI Model with the following params" in model.summary_string


def test_get_marginal_ll_mean_is_weighted_by_batch_size():
    """``return_mean=True`` must be the mean over cells, not over minibatches."""
    adata = synthetic_iid()  # 400 cells
    SCVI.setup_anndata(adata, batch_key="batch")
    model = SCVI(adata)
    model.train(1)

    def fake_marginal_ll(tensors, n_mc_samples, return_mean=False, **kwargs):
        # deterministic per-cell "log-likelihood"
        ll = tensors[scvi.REGISTRY_KEYS.X_KEY].sum(dim=1).float().cpu()
        return ll.mean().item() if return_mean else ll

    model.module.marginal_ll = fake_marginal_ll
    # 400 cells, batch_size 150 -> minibatches of 150, 150, 100
    per_cell = model.get_marginal_ll(n_mc_samples=1, batch_size=150, return_mean=False)
    assert per_cell.shape == (adata.n_obs,)
    mean = model.get_marginal_ll(n_mc_samples=1, batch_size=150, return_mean=True)
    np.testing.assert_allclose(mean, per_cell.numpy().mean(), rtol=1e-6)
    # equal-sized minibatches: identical to the plain mean of minibatch means
    mean_eq = model.get_marginal_ll(n_mc_samples=1, batch_size=100, return_mean=True)
    np.testing.assert_allclose(mean_eq, per_cell.numpy().mean(), rtol=1e-6)
    assert isinstance(mean, float)


# --------------------------------------------------------------------------------------
# finding 12: minification without copying the counts
# --------------------------------------------------------------------------------------


def _legacy_minified_adata(adata_manager, keep_count_data):
    from scipy.sparse import csr_matrix

    adata = adata_manager.adata.copy()
    if not keep_count_data:
        del adata.raw
        counts = adata_manager.get_from_registry(scvi.REGISTRY_KEYS.X_KEY)
        all_zeros = csr_matrix(counts.shape)
        adata.X = all_zeros
        adata.layers = {layer: all_zeros.copy() for layer in adata_manager.adata.layers}
    return adata


def _assert_anndata_equal(a, b):
    import pandas as pd
    import scipy.sparse as sp

    assert a.shape == b.shape

    def dense(x):
        return x.toarray() if sp.issparse(x) else np.asarray(x)

    assert type(a.X) is type(b.X)
    assert a.X.dtype == b.X.dtype
    np.testing.assert_array_equal(dense(a.X), dense(b.X))
    assert set(a.layers) == set(b.layers)
    for k in a.layers:
        assert type(a.layers[k]) is type(b.layers[k])
        assert a.layers[k].dtype == b.layers[k].dtype
        np.testing.assert_array_equal(dense(a.layers[k]), dense(b.layers[k]))
    pd.testing.assert_frame_equal(a.obs, b.obs)
    pd.testing.assert_frame_equal(a.var, b.var)
    assert set(a.obsm) == set(b.obsm)
    for k in a.obsm:
        np.testing.assert_array_equal(np.asarray(a.obsm[k]), np.asarray(b.obsm[k]))
    assert set(a.uns) == set(b.uns)
    assert (a.raw is None) == (b.raw is None)


@pytest.mark.parametrize("keep_count_data", [False, True])
def test_minified_adata_matches_full_copy(keep_count_data):
    from scvi.model.utils import get_minified_adata_scrna

    adata = synthetic_iid()
    adata.layers["counts"] = adata.X.copy()
    adata.raw = adata.copy()
    adata.obsm["X_latent_qzm"] = np.random.rand(adata.n_obs, 3)
    SCVI.setup_anndata(adata, batch_key="batch", layer="counts")
    model = SCVI(adata)
    expected = _legacy_minified_adata(model.adata_manager, keep_count_data)
    result = get_minified_adata_scrna(model.adata_manager, keep_count_data=keep_count_data)
    _assert_anndata_equal(result, expected)
    # result is independent of the original object
    result.obs["new_col"] = 1
    result.obsm["X_latent_qzm"][0, 0] = -1.0
    result.uns["new_key"] = 1
    assert "new_col" not in adata.obs
    assert adata.obsm["X_latent_qzm"][0, 0] != -1.0
    assert "new_key" not in adata.uns


def test_minified_mudata_matches_full_copy():
    from scipy.sparse import csr_matrix

    from scvi.model.utils import get_minified_mudata

    mdata = synthetic_iid(return_mudata=True)
    mdata.mod["rna"].layers["counts"] = mdata.mod["rna"].X.copy()
    mdata.mod["rna"].raw = mdata.mod["rna"].copy()
    TOTALVI.setup_mudata(
        mdata,
        modalities={"rna_layer": "rna", "protein_layer": "protein_expression"},
    )
    model = TOTALVI(mdata)
    manager = model.adata_manager

    expected = manager.adata.copy()
    for modality in expected.mod_names:
        del expected[modality].raw
        all_zeros = csr_matrix(expected[modality].X.shape)
        expected[modality].X = all_zeros.copy()
        if len(expected[modality].layers) > 0:
            expected[modality].layers = {
                layer: all_zeros.copy() for layer in expected[modality].layers
            }
    result = get_minified_mudata(manager, keep_count_data=False)
    assert result.mod_names == expected.mod_names
    for modality in expected.mod_names:
        _assert_anndata_equal(result[modality], expected[modality])
    import pandas as pd

    pd.testing.assert_frame_equal(result.obs, expected.obs)
    pd.testing.assert_frame_equal(result.var, expected.var)
    assert set(result.obsm) == set(expected.obsm)


# --------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------


@pytest.fixture
def deterministic_normal(monkeypatch):
    """Make every ``Normal`` sample its mean, so that posterior samples are deterministic."""
    from torch.distributions import Normal

    def _mean_sample(self, sample_shape=torch.Size()):
        return self.loc.expand(self._extended_shape(sample_shape)).clone()

    monkeypatch.setattr(Normal, "rsample", _mean_sample)
    monkeypatch.setattr(Normal, "sample", _mean_sample)


@pytest.fixture(scope="module")
def scvi_model():
    adata = synthetic_iid(batch_size=150, n_genes=60, n_batches=3, sparse_format="csr_matrix")
    SCVI.setup_anndata(adata, batch_key="batch", labels_key="labels")
    model = SCVI(adata, n_latent=5)
    model.train(2)
    return model


# --------------------------------------------------------------------------------------
# finding 2: mean over samples on the device + preallocated outputs
# --------------------------------------------------------------------------------------


def test_normalized_expression_return_mean_matches_mean_of_samples(scvi_model):
    scvi.settings.seed = 0
    samples = scvi_model.get_normalized_expression(n_samples=4, return_mean=False)
    scvi.settings.seed = 0
    mean = scvi_model.get_normalized_expression(n_samples=4, return_mean=True, return_numpy=True)
    assert samples.shape == (4, scvi_model.adata.n_obs, scvi_model.adata.n_vars)
    assert mean.shape == samples.shape[1:]
    assert mean.dtype == samples.dtype == np.float32
    np.testing.assert_allclose(mean, samples.mean(0), rtol=1e-5, atol=1e-8)
    # DataFrame output, batch size that does not divide the number of cells
    scvi.settings.seed = 0
    samples = scvi_model.get_normalized_expression(n_samples=4, return_mean=False, batch_size=37)
    scvi.settings.seed = 0
    df = scvi_model.get_normalized_expression(n_samples=4, batch_size=37)
    np.testing.assert_allclose(df.to_numpy(), samples.mean(0), rtol=1e-5, atol=1e-8)
    assert df.index.equals(scvi_model.adata.obs_names)


@pytest.mark.parametrize("gene_likelihood", ["nb", "zinb"])
@pytest.mark.parametrize("dispersion", ["gene", "gene-cell"])
def test_likelihood_parameters_give_mean_matches_mean_of_samples(gene_likelihood, dispersion):
    adata = synthetic_iid(batch_size=100, n_genes=30)
    SCVI.setup_anndata(adata, batch_key="batch")
    model = SCVI(adata, gene_likelihood=gene_likelihood, dispersion=dispersion)
    model.train(1)
    scvi.settings.seed = 0
    samples = model.get_likelihood_parameters(n_samples=3, give_mean=False, batch_size=64)
    scvi.settings.seed = 0
    mean = model.get_likelihood_parameters(n_samples=3, give_mean=True, batch_size=64)
    assert samples.keys() == mean.keys()
    for key in samples:
        expected = samples[key].mean(0)
        assert mean[key].shape == expected.shape, key
        assert mean[key].dtype == samples[key].dtype, key
        np.testing.assert_allclose(mean[key], expected, rtol=1e-5, atol=1e-8)


def test_output_buffer():
    from scvi.model._utils import _OutputBuffer

    chunks = [np.random.rand(3, k, 4).astype(np.float32) for k in (5, 5, 2)]
    for n_obs in (12, None, 10, 20):  # exact, unknown, too small, too large
        buf = _OutputBuffer(n_obs)
        for c in chunks:
            buf.add(c)
        np.testing.assert_array_equal(buf.get(), np.concatenate(chunks, axis=1))
    chunks = [np.random.rand(k, 4) for k in (5, 5, 2)]
    buf = _OutputBuffer(12)
    for c in chunks:
        buf.add(c)
    out = buf.get()
    np.testing.assert_array_equal(out, np.concatenate(chunks))
    assert out.dtype == np.float64


# --------------------------------------------------------------------------------------
# finding 8: decode several batches from a single encoder pass
# --------------------------------------------------------------------------------------


def test_transform_batch_list_encodes_once_scvi(scvi_model, deterministic_normal, monkeypatch):
    model = scvi_model
    batches = ["batch_0", "batch_1", "batch_2"]
    per_batch = [
        model.get_normalized_expression(transform_batch=b, return_numpy=True) for b in batches
    ]
    calls = {"inference": 0}
    orig_inference = model.module.inference

    def counting_inference(*args, **kwargs):
        calls["inference"] += 1
        return orig_inference(*args, **kwargs)

    monkeypatch.setattr(model.module, "inference", counting_inference)
    averaged = model.get_normalized_expression(
        transform_batch=batches, return_numpy=True, batch_size=100
    )
    np.testing.assert_allclose(averaged, np.mean(per_batch, axis=0), rtol=1e-5, atol=1e-8)
    # one encoder pass per minibatch (2 minibatches of 450 cells), not one per batch
    assert calls["inference"] == int(np.ceil(model.adata.n_obs / 100))


def test_transform_batch_list_encodes_once_totalvi(totalvi_model, deterministic_normal):
    model = totalvi_model
    batches = ["batch_0", "batch_1", "batch_2"]
    per_batch = [
        model.get_normalized_expression(transform_batch=b, return_numpy=True) for b in batches
    ]
    genes, proteins = model.get_normalized_expression(transform_batch=batches, return_numpy=True)
    np.testing.assert_allclose(genes, np.mean([g for g, _ in per_batch], 0), rtol=1e-5)
    np.testing.assert_allclose(proteins, np.mean([p for _, p in per_batch], 0), rtol=1e-5)
    per_batch_fg = [
        model.get_protein_foreground_probability(transform_batch=b, return_numpy=True)
        for b in batches
    ]
    fg = model.get_protein_foreground_probability(transform_batch=batches, return_numpy=True)
    np.testing.assert_allclose(fg, np.mean(per_batch_fg, 0), rtol=1e-5, atol=1e-7)


def test_transform_batch_list_statistical(scvi_model):
    """Without deterministic sampling the average agrees in distribution."""
    model = scvi_model
    batches = ["batch_0", "batch_1", "batch_2"]
    scvi.settings.seed = 0
    new = model.get_normalized_expression(
        transform_batch=batches, n_samples=200, return_mean=True, return_numpy=True
    )
    scvi.settings.seed = 1
    legacy = np.mean(
        [
            model.get_normalized_expression(
                transform_batch=b, n_samples=200, return_mean=True, return_numpy=True
            )
            for b in batches
        ],
        axis=0,
    )
    np.testing.assert_allclose(new, legacy, rtol=0.1, atol=1e-4)


# --------------------------------------------------------------------------------------
# finding 1: pre-subsampling of cells for ``n_samples_overall`` (uniform weights)
# --------------------------------------------------------------------------------------


def test_n_samples_overall_presampling_rows_follow_selection(scvi_model, deterministic_normal):
    model = scvi_model
    full = model.get_normalized_expression()  # deterministic, DataFrame
    indices = np.arange(10, 400)
    scvi.settings.seed = 0
    out = model.get_normalized_expression(indices=indices, n_samples_overall=100)
    assert out.shape == (100, model.adata.n_vars)
    # every returned row is the expression of the cell named in the index
    np.testing.assert_allclose(out.to_numpy(), full.loc[out.index].to_numpy(), rtol=1e-6)
    assert set(out.index).issubset(set(model.adata.obs_names[indices]))
    arr = model.get_normalized_expression(
        indices=indices, n_samples_overall=100, return_numpy=True
    )
    assert isinstance(arr, np.ndarray)
    assert arr.shape == (100, model.adata.n_vars)


def test_n_samples_overall_presampling_runs_on_selected_cells_only(scvi_model, monkeypatch):
    model = scvi_model
    seen = []
    orig = model._make_data_loader

    def spy(*args, **kwargs):
        seen.append(len(kwargs["indices"]))
        return orig(*args, **kwargs)

    monkeypatch.setattr(model, "_make_data_loader", spy)
    model.get_normalized_expression(n_samples_overall=50, return_numpy=True)
    assert seen[-1] <= 50
    # importance weights keep the previous path (all cells)
    model.get_normalized_expression(n_samples_overall=50, weights="importance", return_numpy=True)
    assert seen[-1] == model.adata.n_obs


def test_n_samples_overall_presampling_uniform_over_cells(scvi_model, deterministic_normal):
    """Rows are drawn uniformly with replacement from the cells."""
    model = scvi_model
    full = model.get_normalized_expression()
    position = {name: i for i, name in enumerate(full.index)}
    indices = np.arange(0, 450, 3)  # 150 cells
    scvi.settings.seed = 0
    out = model.get_normalized_expression(indices=indices, n_samples_overall=30_000)
    counts = np.bincount([position[n] // 3 for n in out.index], minlength=150)
    expected = 30_000 / 150
    chi2 = ((counts - expected) ** 2 / expected).sum()
    # 149 degrees of freedom: mean 149, sd ~17
    assert chi2 < 149 + 5 * 17.3


def test_differential_expression_presampling_statistical(scvi_model):
    model = scvi_model
    adata = model.adata
    labels = adata.obs["labels"].to_numpy()
    idx1 = np.where(labels == "label_0")[0]
    idx2 = np.where(labels != "label_0")[0]
    n = 20_000
    scvi.settings.seed = 0
    new = model.get_normalized_expression(indices=idx2, n_samples_overall=n, return_numpy=True)
    # legacy: one sample for every cell, then subsample the rows
    scvi.settings.seed = 1
    full = model.get_normalized_expression(
        indices=idx2, n_samples=n // len(idx2) + 1, return_mean=False, return_numpy=True
    ).reshape(-1, adata.n_vars)
    legacy = full[np.random.choice(full.shape[0], n, replace=True)]
    se = np.sqrt(full.var(0) / n * 2) + 1e-12
    z = (new.mean(0) - legacy.mean(0)) / se
    assert np.abs(z).max() < 5
    np.testing.assert_allclose(new.std(0), legacy.std(0), rtol=0.1, atol=1e-5)

    scvi.settings.seed = 0
    de = model.differential_expression(idx1=idx1, idx2=idx2, mode="change", silent=True)
    assert de.shape[0] == adata.n_vars
    assert np.isfinite(de["proba_de"]).all()


# --------------------------------------------------------------------------------------
# finding 3: posterior predictive samples built from scipy CSR
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("n_samples", [1, 3])
@pytest.mark.parametrize("gene_subset", [False, True])
def test_posterior_predictive_sample_matches_legacy(scvi_model, n_samples, gene_subset):
    import sparse

    model = scvi_model
    genes = list(model.adata.var_names[::4]) if gene_subset else None
    gene_mask = slice(None) if genes is None else model.adata.var_names.isin(genes)
    scvi.settings.seed = 0
    result = model.posterior_predictive_sample(n_samples=n_samples, gene_list=genes, batch_size=97)
    scvi.settings.seed = 0
    chunks = [
        sparse.GCXS.from_numpy(model.module.sample(t, n_samples=n_samples)[:, gene_mask].numpy())
        for t in model._make_data_loader(model.adata, batch_size=97)
    ]
    legacy = sparse.concatenate(chunks, axis=0)
    assert isinstance(result, sparse.GCXS)
    assert result.shape == legacy.shape
    assert result.dtype == legacy.dtype
    assert tuple(result.compressed_axes) == tuple(legacy.compressed_axes) == (0,)
    assert result.fill_value == legacy.fill_value
    np.testing.assert_array_equal(result.todense(), legacy.todense())


def test_feature_mask():
    from scvi.model._utils import _get_feature_mask

    names = np.array([f"g{i}" for i in range(50)])
    wanted = ["g3", "g10", "missing", "g49"]
    np.testing.assert_array_equal(_get_feature_mask(names, wanted), [n in wanted for n in names])
    assert _get_feature_mask(names, []).sum() == 0


# --------------------------------------------------------------------------------------
# finding 6: raw count statistics without slicing every sub-population
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("fmt", ["csr", "csc", "dense"])
def test_raw_counts_properties_match_slicing(fmt):
    import scipy.sparse as sp

    from scvi.model._utils import (
        _scrna_raw_counts_properties_by_slicing,
        _sparse_group_mean,
        scatac_raw_counts_properties,
        scrna_raw_counts_properties,
    )

    adata = synthetic_iid(batch_size=100, n_genes=40)
    x = sp.csr_matrix(adata.X.astype(np.float32))
    # explicitly stored zeros must not be counted as non-zero entries
    x.data[::7] = 0
    assert (x.data == 0).any()
    adata.X = {"csr": x, "csc": x.tocsc(), "dense": x.toarray()}[fmt]
    SCVI.setup_anndata(adata, batch_key="batch")
    manager = SCVI(adata).adata_manager
    labels = adata.obs["labels"].to_numpy()
    rng = np.random.default_rng(0)
    selections = [
        (labels == "label_0", labels != "label_0"),
        (np.where(labels == "label_1")[0], np.where(labels == "label_2")[0]),
        (rng.choice(adata.n_obs, 50), rng.choice(adata.n_obs, 80)),  # repeated indices
    ]
    for idx1, idx2 in selections:
        for var_idx in (None, np.array([0, 5, 7])):
            if "_scvi_raw_norm_scaling" in adata.obs:
                del adata.obs["_scvi_raw_norm_scaling"]
            expected = _scrna_raw_counts_properties_by_slicing(manager, idx1, idx2, var_idx)
            del adata.obs["_scvi_raw_norm_scaling"]
            result = scrna_raw_counts_properties(manager, idx1, idx2, var_idx)
            assert result.keys() == expected.keys()
            for key in expected:
                assert result[key].shape == expected[key].shape, key
                assert result[key].dtype == expected[key].dtype, key
                np.testing.assert_allclose(result[key], expected[key], rtol=1e-6, err_msg=key)
        data = manager.get_from_registry("X")
        expected_atac = {
            "emp_mean1": np.asarray((data[idx1] > 0).mean(axis=0)).ravel(),
            "emp_mean2": np.asarray((data[idx2] > 0).mean(axis=0)).ravel(),
        }
        result_atac = scatac_raw_counts_properties(manager, idx1, idx2)
        for key, val in expected_atac.items():
            assert result_atac[key].dtype == val.dtype
            np.testing.assert_allclose(result_atac[key], val, rtol=1e-12)
        mean = _sparse_group_mean(data, idx1)
        legacy = np.asarray(np.mean(data[idx1], 0)).flatten()
        assert mean.dtype == legacy.dtype
        np.testing.assert_allclose(mean, legacy, rtol=1e-6)


# --------------------------------------------------------------------------------------
# finding 14: float32 pseudocounts keep output dtypes
# --------------------------------------------------------------------------------------


def test_change_mode_output_dtypes_unchanged(scvi_model):
    from scvi.model.base._differential import (
        _cast_scalar_like,
        _legacy_change_dtype,
        _restore_dtype,
    )

    scales = np.random.rand(5, 3).astype(np.float32)
    assert _cast_scalar_like(np.float64(1e-3), scales).dtype == np.float32
    assert _legacy_change_dtype(scales, np.float64(1e-3)) == np.float64
    assert _restore_dtype(np.ones(3, dtype=np.float32), np.float64).dtype == np.float64

    de = scvi_model.differential_expression(
        groupby="labels", group1="label_0", mode="change", silent=True, pseudocounts=None
    )
    for col in ("lfc_mean", "lfc_median", "lfc_std", "lfc_min", "lfc_max"):
        assert de[col].dtype == np.float64, col


# --------------------------------------------------------------------------------------
# finding 7: Monte Carlo samples per pass for the marginal log-likelihood
# --------------------------------------------------------------------------------------


def _spy_marginal_ll(model, monkeypatch, seen):
    import functools

    orig = model.module.marginal_ll

    @functools.wraps(orig)  # keeps the signature visible to ``get_marginal_ll``
    def spy(*args, **kwargs):
        seen.append(kwargs.get("n_mc_samples_per_pass"))
        return orig(*args, **kwargs)

    monkeypatch.setattr(model.module, "marginal_ll", spy)


def test_marginal_ll_samples_per_pass_default_cpu(monkeypatch):
    adata = synthetic_iid(batch_size=50)
    SCVI.setup_anndata(adata, batch_key="batch")
    model = SCVI(adata)
    model.train(1, accelerator="cpu")
    assert model.device.type == "cpu"
    seen = []
    _spy_marginal_ll(model, monkeypatch, seen)
    model.get_marginal_ll(n_mc_samples=10, indices=np.arange(20))
    assert seen
    assert all(s is None for s in seen)
    model.get_marginal_ll(n_mc_samples=10, indices=np.arange(20), n_mc_samples_per_pass=5)
    assert seen[-1] == 5


@pytest.mark.skipif(not torch.cuda.is_available(), reason="requires CUDA")
def test_marginal_ll_samples_per_pass_default_cuda(monkeypatch):
    adata = synthetic_iid(batch_size=100)
    SCVI.setup_anndata(adata, batch_key="batch")
    model = SCVI(adata)
    model.train(1, accelerator="gpu", devices=1)
    seen = []
    _spy_marginal_ll(model, monkeypatch, seen)
    idx = np.arange(64)
    scvi.settings.seed = 0
    fast = model.get_marginal_ll(n_mc_samples=100, indices=idx, return_mean=False)
    assert set(seen) == {25}
    model.get_marginal_ll(n_mc_samples=21, indices=idx)
    assert seen[-1] == 21  # largest divisor <= 25
    model.get_marginal_ll(n_mc_samples=97, indices=idx)
    assert seen[-1] == 1  # prime: one sample per pass
    scvi.settings.seed = 1
    slow = model.get_marginal_ll(
        n_mc_samples=100, indices=idx, return_mean=False, n_mc_samples_per_pass=1
    )
    np.testing.assert_allclose(fast.numpy(), slow.numpy(), rtol=0.02)


# --------------------------------------------------------------------------------------
# finding 10: scArches query preparation
# --------------------------------------------------------------------------------------


def test_pad_query_anndata_matches_dense_padding():
    import anndata
    import scipy.sparse as sp

    from scvi.model.base._archesmixin import _pad_and_sort_query_anndata

    ref = synthetic_iid(batch_size=20, n_genes=30)
    query = synthetic_iid(batch_size=20, n_genes=30)[:, 5:].copy()
    query.X = sp.csr_matrix(query.X)
    query.layers["counts"] = query.X.copy()
    out = _pad_and_sort_query_anndata(query, ref.var_names, inplace=False)

    # previous implementation of the padding
    genes_to_add = ref.var_names.difference(query.var_names)
    padding = sp.csr_matrix(np.zeros((query.n_obs, len(genes_to_add))))
    pad = anndata.AnnData(X=padding.copy(), layers={"counts": padding.copy()})
    pad.var_names = genes_to_add
    pad.obs_names = query.obs_names
    legacy = anndata.concat([query, pad], axis=1, join="outer", index_unique=None, merge="unique")
    legacy._inplace_subset_var(ref.var_names)

    assert out.var_names.equals(legacy.var_names)
    assert type(out.X) is type(legacy.X)
    assert out.X.dtype == legacy.X.dtype
    np.testing.assert_array_equal(out.X.toarray(), legacy.X.toarray())
    np.testing.assert_array_equal(
        out.layers["counts"].toarray(), legacy.layers["counts"].toarray()
    )
    assert out.layers["counts"].dtype == legacy.layers["counts"].dtype


def test_load_query_data_does_not_modify_reference():
    adata = synthetic_iid()
    SCVI.setup_anndata(adata, batch_key="batch")
    ref = SCVI(adata, n_latent=5)
    ref.train(1)
    before = {k: v.detach().clone() for k, v in ref.module.state_dict().items()}

    query = synthetic_iid()
    query.obs["batch"] = query.obs["batch"].cat.rename_categories(["q0", "q1"])
    model = SCVI.load_query_data(query, ref)
    model.train(1, plan_kwargs={"weight_decay": 0.0})
    for key, value in ref.module.state_dict().items():
        torch.testing.assert_close(value, before[key], msg=key)
    # the query model starts from the reference weights (for shared, unpadded parameters)
    q_state = model.module.state_dict()
    assert q_state.keys() == before.keys()


# --------------------------------------------------------------------------------------
# finding 5 (partial): one streaming pass for the raw statistics of all groups
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("sparse_x", [False, True])
def test_annbatch_group_raw_counts_cache_matches_streaming(sparse_x):
    import pandas as pd
    import scipy.sparse as sp

    from scvi.model.utils._annbatch_de_core import (
        _GroupRawCountsCache,
        _stream_raw_counts_properties_from_dataloader,
    )

    rng = np.random.default_rng(0)
    n_obs, n_vars = 230, 17
    x = rng.poisson(1.0, size=(n_obs, n_vars)).astype(np.float32)
    x[:, 0] = 0  # all-zero feature
    x[5] = 0
    x[5, 3] = 1  # nearly empty cell
    groups = rng.choice(["a", "b", "c", None], size=n_obs).astype(object)

    def make_loader():
        batches = []
        for start in range(0, n_obs, 64):
            chunk = x[start : start + 64]
            batches.append({"X": sp.csr_matrix(chunk) if sparse_x else torch.from_numpy(chunk)})
        return batches

    passes = {"n": 0}

    class CountingLoader:
        def __iter__(self):
            passes["n"] += 1
            return iter(make_loader())

    cache = _GroupRawCountsCache(CountingLoader(), groups, n_vars)
    labels = pd.Series(groups)
    comparisons = []
    for g in ["a", "b", "c"]:
        m1 = (labels == g).to_numpy()
        comparisons.append((m1, ~m1))  # one vs rest (rest includes missing labels)
        comparisons.append(
            (m1, (labels == "a").to_numpy() if g != "a" else (labels == "b").to_numpy())
        )
    for m1, m2 in comparisons:
        result = cache.properties(m1, m2)
        expected = _stream_raw_counts_properties_from_dataloader(make_loader(), m1, m2, n_vars)
        assert result is not None
        assert result.keys() == expected.keys()
        for key in expected:
            assert result[key].dtype == expected[key].dtype, key
            # the streaming reference sums float32 products in float32
            rtol = 1e-6 if key.startswith("raw_normalized") else 1e-10
            np.testing.assert_allclose(result[key], expected[key], rtol=rtol, err_msg=key)
    assert passes["n"] == 1  # a single pass over the data for all comparisons
    # masks that are not unions of groups are not handled by the cache
    arbitrary = np.zeros(n_obs, dtype=bool)
    arbitrary[:10] = True
    assert cache.properties(arbitrary, ~arbitrary) is None


def test_multi_sample_marginal_ll_only_for_vae_computation():
    from scvi.external.scar._module import SCAR_VAE
    from scvi.model.base._vaemixin import _supports_multi_sample_marginal_ll
    from scvi.module import LDVAE, SCANVAE, VAE

    def instance(cls):
        # only the class of the module matters, skip the module initialization
        return cls.__new__(cls)

    assert _supports_multi_sample_marginal_ll(instance(VAE))
    assert _supports_multi_sample_marginal_ll(instance(LDVAE))
    # modules that override parts of the computation keep one sample per pass
    assert not _supports_multi_sample_marginal_ll(instance(SCANVAE))
    assert not _supports_multi_sample_marginal_ll(instance(SCAR_VAE))
