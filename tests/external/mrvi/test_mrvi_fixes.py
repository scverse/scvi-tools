"""Regression and equivalence tests for MrVI bug fixes and performance rewrites."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
import torch
from torch.distributions import Categorical, Independent, MixtureSameFamily, Normal

from scvi.data import synthetic_iid
from scvi.external import MRVI
from scvi.external.mrvi._types import MRVIReduction
from scvi.external.mrvi._utils import rowwise_max_excluding_diagonal

N_SAMPLE = 40


@pytest.fixture(scope="module")
def adata():
    rng = np.random.default_rng(0)
    adata = synthetic_iid()
    sample = np.arange(adata.n_obs) % N_SAMPLE
    rng.shuffle(sample)
    adata.obs["sample"] = sample
    adata.obs["sample_str"] = [f"s{i:02d}" for i in sample]
    meta1 = rng.integers(0, 2, size=N_SAMPLE)
    meta1[:2] = [0, 1]
    adata.obs["meta1_cat"] = pd.Categorical([f"CAT_{i}" for i in meta1[sample]])
    # Plain (non-categorical) string covariates.
    adata.obs["meta1_str"] = np.array([f"STR_{i}" for i in meta1[sample]], dtype=object)
    adata.obs["meta1_string"] = adata.obs["meta1_str"].astype("string")
    return adata


@pytest.fixture(scope="module")
def model(adata):
    MRVI.setup_anndata(adata, sample_key="sample_str", batch_key="batch")
    model = MRVI(adata)
    model.train(max_epochs=1, train_size=0.5)
    return model


def _first_batch(model, adata, n=64):
    x = torch.as_tensor(np.asarray(adata.X[:n]), dtype=torch.float32, device=model.device)
    sample_index = torch.as_tensor(
        adata.obs["_scvi_sample"].to_numpy()[:n, None], device=model.device
    )
    return x, sample_index


# --------------------------------------------------------------------------------------
# A. correctness bugs
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("normalize_distances", [False, True])
@pytest.mark.parametrize("use_vmap", [True, False])
def test_sampled_distances(model, adata, normalize_distances, use_vmap):
    """Sampled / normalized distances with many samples, with and without ``use_vmap``.

    ``use_vmap=True`` used to crash on CUDA (attention under vmap without autograd) and
    ``use_vmap=False`` used to crash everywhere (3-d permute on a 4-d tensor).
    """
    dists = model.get_local_sample_distances(
        use_mean=False,
        normalize_distances=normalize_distances,
        use_vmap=use_vmap,
        mc_samples=10,
    )
    if normalize_distances:
        assert dists["cell"].shape == (adata.n_obs, N_SAMPLE, N_SAMPLE)
    else:
        assert dists["cell"].shape == (adata.n_obs, 10, N_SAMPLE, N_SAMPLE)
    assert np.isfinite(dists["cell"].values).all()


@pytest.mark.parametrize("use_vmap", [True, False])
def test_sampled_representations_shape(model, adata, use_vmap):
    reps = model.get_local_sample_representation(use_mean=False, use_vmap=use_vmap)
    assert reps.dims == ("cell_name", "mc_sample", "sample", "latent_dim")
    assert reps.shape == (adata.n_obs, 10, N_SAMPLE, model.module.n_latent)


def _run_counterfactual_method(model, method):
    if method == "distances":
        return model.get_local_sample_distances(use_vmap=True)
    return model.differential_expression(
        sample_cov_keys=["meta1_cat"], use_vmap=True, mc_samples=2
    )


@pytest.mark.parametrize("method", ["distances", "de"])
def test_runtime_error_not_reported_as_oom(model, monkeypatch, method):
    """Only genuine out-of-memory errors may be rewritten to the OOM hint."""

    def boom(*args, **kwargs):
        raise RuntimeError("unrelated failure")

    monkeypatch.setattr(model.module.qu, "forward", boom)
    with pytest.raises(RuntimeError, match="unrelated failure"):
        _run_counterfactual_method(model, method)


@pytest.mark.parametrize("method", ["distances", "de"])
def test_oom_error_gets_hint(model, monkeypatch, method):
    def boom(*args, **kwargs):
        raise torch.OutOfMemoryError("CUDA out of memory. Tried to allocate 1.00 GiB")

    monkeypatch.setattr(model.module.qu, "forward", boom)
    with pytest.raises(RuntimeError, match="use_vmap=False"):
        _run_counterfactual_method(model, method)


@pytest.mark.parametrize("key", ["meta1_str", "meta1_string"])
def test_design_matrix_string_covariate(model, adata, key):
    """String (non-categorical) sample covariates are one-hot encoded like categoricals."""
    model.update_sample_info(adata)
    sample_mask = np.ones(N_SAMPLE, dtype=bool)
    kwargs = {
        "sample_mask": sample_mask,
        "normalize_design_matrix": True,
        "add_batch_specific_offsets": False,
        "store_lfc": False,
    }
    xmat, names, _, _ = model._construct_design_matrix(sample_cov_keys=[key], **kwargs)
    xmat_ref, names_ref, _, _ = model._construct_design_matrix(
        sample_cov_keys=["meta1_cat"], **kwargs
    )
    assert list(names) == [f"{key}_STR_1"]
    assert list(names_ref) == ["meta1_cat_CAT_1"]
    np.testing.assert_allclose(xmat.numpy(), xmat_ref.numpy())

    res = model.differential_expression(sample_cov_keys=[key], mc_samples=2)
    assert res["beta"].shape[1] == 1


def test_outlier_pairs_batch_size_larger_than_n_obs(model, adata):
    res = model.get_outlier_cell_sample_pairs(batch_size=10 * adata.n_obs)
    assert res["log_probs"].shape == (adata.n_obs, N_SAMPLE)


def test_no_deprecation_warning_on_init(adata):
    MRVI.setup_anndata(adata, sample_key="sample_str", batch_key="batch")
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        MRVI(adata)


# --------------------------------------------------------------------------------------
# B. performance rewrites: equivalence with the previous formulas
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("norm", ["l2", "l1", "linf"])
@pytest.mark.parametrize("ndim", [3, 4])
def test_distances_match_pairwise_difference_formula(model, norm, ndim):
    torch.manual_seed(0)
    shape = (7, 9, 30) if ndim == 3 else (7, 4, 9, 30)
    reps = torch.randn(shape, device=model.device)
    cell_names = np.arange(7).astype(str)
    model_sample_order = model.sample_order
    dists = model._compute_distances_from_representations(reps, cell_names, norm=norm).values

    delta = reps.unsqueeze(-2) - reps.unsqueeze(-3)  # previous implementation
    if norm == "l2":
        expected = torch.sqrt((delta**2).sum(-1))
    elif norm == "l1":
        expected = delta.abs().sum(-1)
    else:
        expected = delta.abs().amax(-1)
    np.testing.assert_allclose(dists, expected.cpu().numpy(), rtol=1e-5, atol=1e-5)
    assert dists.dtype == np.float32
    assert model.sample_order is model_sample_order


@pytest.mark.parametrize("chunk_size", [None, 1, 7])
def test_counterfactual_inference_matches_per_sample_inference(model, adata, chunk_size):
    """Deterministic counterfactuals equal one ``module.inference`` call per sample."""
    module = model.module
    x, sample_index = _first_batch(model, adata)
    cf_ids = torch.arange(N_SAMPLE, device=model.device)
    with torch.inference_mode():
        out = module.inference_counterfactual(
            x, sample_index, cf_ids, use_mean=True, chunk_size=chunk_size
        )
        ref = [
            module.inference(
                x, sample_index, cf_sample=torch.full_like(sample_index, s), use_mean=True
            )
            for s in range(N_SAMPLE)
        ]
    for key in ("z", "eps", "z_base"):
        expected = torch.stack([r[key] for r in ref], dim=1)  # (n_cells, n_sample, n_latent)
        assert out[key].shape == expected.shape
        np.testing.assert_allclose(
            out[key].cpu().numpy(), expected.cpu().numpy(), rtol=1e-5, atol=1e-5
        )


def test_counterfactual_inference_sampled_equal_in_distribution(model, adata):
    """Sampled counterfactuals: same marginals as per-sample inference, independent noise."""
    module = model.module
    x, sample_index = _first_batch(model, adata, n=16)
    samples = [0, 3, 11]
    cf_ids = torch.as_tensor(samples, device=model.device)
    mc = 4000
    torch.manual_seed(0)
    with torch.inference_mode():
        new = module.inference_counterfactual(
            x, sample_index, cf_ids, use_mean=False, mc_samples=mc, chunk_size=2
        )["z"]  # (mc, n_cells, n_sample, n_latent)
        ref = torch.stack(
            [
                module.inference(
                    x,
                    sample_index,
                    cf_sample=torch.full_like(sample_index, s),
                    use_mean=False,
                    mc_samples=mc,
                )["z"]
                for s in samples
            ],
            dim=2,
        )
    assert new.shape == ref.shape == (mc, 16, 3, module.n_latent)
    new, ref = new.double().cpu(), ref.double().cpu()
    sd = ref.std(0)
    # means agree within 6 standard errors of the difference, spreads within 15%
    assert ((new.mean(0) - ref.mean(0)).abs() <= 6 * sd * np.sqrt(2 / mc) + 1e-6).all()
    np.testing.assert_allclose(new.std(0).numpy(), sd.numpy(), rtol=0.15, atol=1e-6)
    # distances between two counterfactual samples have the same distribution as before,
    # i.e. the noise is drawn independently for every counterfactual sample.
    d_new = (new[:, :, 0] - new[:, :, 1]).norm(dim=-1)
    d_ref = (ref[:, :, 0] - ref[:, :, 1]).norm(dim=-1)
    np.testing.assert_allclose(d_new.mean(0).numpy(), d_ref.mean(0).numpy(), rtol=0.05)
    np.testing.assert_allclose(d_new.std(0).numpy(), d_ref.std(0).numpy(), rtol=0.2)


def test_eval_attention_matches_scaled_dot_product_attention(model):
    """The eval-mode attention used for vmap-safety equals torch's reference op."""
    block = model.module.qz.attention_block
    assert not block.training
    torch.manual_seed(0)
    q = torch.randn(32, block.query_dim, device=model.device)
    kv = torch.randn(32, block.kv_dim, device=model.device)
    with torch.inference_mode():
        out = block(query_embed=q, kv_embed=kv)
        block.train()
        dropout_rate, block.dropout_rate = block.dropout_rate, 0.0
        try:
            ref = block(query_embed=q, kv_embed=kv)  # training branch, dropout disabled
        finally:
            block.dropout_rate = dropout_rate
            block.eval()
    np.testing.assert_allclose(out.cpu().numpy(), ref.cpu().numpy(), rtol=1e-5, atol=1e-6)


def _reference_aggregated_posterior(model, adata, idx):
    loc, scale = [], []
    dl = model._make_data_loader(adata=adata, indices=idx, batch_size=128, iter_ndarray=True)
    for tensors in dl:
        inputs = model.module._get_inference_input(tensors)
        qu = model.module.inference(**inputs, use_mean=True)["qu"]
        loc.append(qu.loc)
        scale.append(qu.scale)
    loc, scale = torch.cat(loc), torch.cat(scale)
    return MixtureSameFamily(
        Categorical(probs=torch.ones(loc.shape[0], device=loc.device) / loc.shape[0]),
        Independent(Normal(loc, scale), 1),
    )


def test_differential_abundance_matches_mixture_log_prob(model, adata):
    res = model.differential_abundance(batch_size=64)
    us = torch.as_tensor(
        model.get_latent_representation(adata, use_mean=True, give_z=False), device=model.device
    )
    samples = adata.obs["sample_str"].unique()
    assert list(res["sample"].values) == list(samples)
    assert res["log_probs"].dtype == np.float32
    with torch.inference_mode():
        for sample in samples[:6]:
            idx = np.where(adata.obs["sample_str"] == sample)[0]
            expected = _reference_aggregated_posterior(model, adata, idx).log_prob(us)
            np.testing.assert_allclose(
                res["log_probs"].sel(sample=sample).values,
                expected.cpu().numpy(),
                rtol=1e-4,
                atol=1e-4,
            )


def test_differential_abundance_covariates_match_reference(model, adata):
    from scipy.special import logsumexp

    res = model.differential_abundance(
        sample_cov_keys=["meta1_cat"], compute_log_enrichment=True, batch_size=64
    )
    log_probs = res["log_probs"]
    for value in ("CAT_0", "CAT_1"):
        cov_samples = model.sample_info[model.sample_info["meta1_cat"] == value][
            model.sample_key
        ].to_numpy()
        lp = log_probs.loc[{"sample": cov_samples}].values
        own = np.stack([(adata.obs["sample_str"] == s).to_numpy() for s in cov_samples], axis=1)
        expected = logsumexp(np.where(own, -np.inf, lp), axis=1) - np.log((~own).sum(1))
        np.testing.assert_allclose(
            res["meta1_cat_log_probs"].sel(meta1_cat=value).values, expected, rtol=1e-5, atol=1e-5
        )


def test_outlier_cell_sample_pairs_match_reference(model, adata):
    res = model.get_outlier_cell_sample_pairs(batch_size=64, quantile_threshold=0.05)
    us = torch.as_tensor(
        model.get_latent_representation(adata, use_mean=True, give_z=False), device=model.device
    )
    samples = adata.obs["sample_str"].unique()
    log_probs, threshs = [], []
    with torch.inference_mode():
        for sample in samples:
            idx = np.where(adata.obs["sample_str"] == sample)[0]
            comp = _reference_aggregated_posterior(model, adata, idx).component_distribution
            threshs.append(
                rowwise_max_excluding_diagonal(comp.log_prob(us[idx].unsqueeze(-2))).cpu().numpy()
            )
            log_probs.append(comp.log_prob(us.unsqueeze(-2)).max(dim=1).values.cpu().numpy())
    log_probs = np.stack(log_probs, axis=1)
    thresh = np.quantile(np.concatenate(threshs), q=0.05)
    np.testing.assert_allclose(res["log_probs"].values, log_probs, rtol=1e-4, atol=1e-4)
    np.testing.assert_allclose(res["log_ratios"].values, log_probs - thresh, rtol=1e-4, atol=1e-3)
    assert res["log_probs"].dtype == np.float32
    assert res["is_admissible"].dtype == bool


@pytest.mark.parametrize("input_", ["mean_representations", "mean_distances"])
def test_grouped_statistics_device_path_matches_xarray_path(model, adata, input_):
    """Built-in grouped reductions (on device) equal the generic xarray code path."""
    reductions = [
        MRVIReduction(name="builtin", input=input_, group_by="labels"),
        # a user-supplied ``fn`` always goes through xarray
        MRVIReduction(name="custom", input=input_, fn=lambda x: x, group_by="labels"),
    ]
    with torch.inference_mode():
        res = model.compute_local_statistics(reductions, batch_size=64)
    assert res["builtin"].dims == res["custom"].dims
    for coord in res["custom"].coords:
        assert coord in res["builtin"].coords
        np.testing.assert_array_equal(res["builtin"][coord].values, res["custom"][coord].values)
    np.testing.assert_allclose(res["builtin"].values, res["custom"].values, rtol=1e-4, atol=1e-5)
    assert res["builtin"].dtype == res["custom"].dtype


def test_grouped_distances_match_cell_average(model, adata):
    dists = model.get_local_sample_distances(groupby="labels", batch_size=64)
    cell = dists["cell"]
    for label in dists["labels"]["labels_name"].values:
        mask = (adata.obs["labels"] == label).to_numpy()
        np.testing.assert_allclose(
            dists["labels"].sel(labels_name=label).values,
            cell.values[mask].mean(0),
            rtol=1e-4,
            atol=1e-5,
        )
    assert dists["labels"].dims == ("labels_name", "sample_x", "sample_y")


def test_grouped_sampled_and_normalized_distances(model, adata):
    for kwargs in ({"use_mean": False}, {"normalize_distances": True}):
        dists = model.get_local_sample_distances(
            groupby="labels", keep_cell=False, mc_samples=4, **kwargs
        )
        assert set(dists.data_vars) == {"labels"}
        arr = dists["labels"]
        if "normalize_distances" in kwargs:
            assert arr.dims == ("labels_name", "sample_x", "sample_y")
        else:
            assert arr.dims == ("labels_name", "mc_sample", "sample_x", "sample_y")
            np.testing.assert_array_equal(arr["mc_sample"].values, np.arange(4))
        assert np.isfinite(arr.values).all()


def test_differential_expression_runs_without_autograd(model, monkeypatch):
    """DE must not build autograd graphs (it used to retain them for every minibatch)."""
    seen = []
    orig = model.module.qu.forward

    def spy(*args, **kwargs):
        seen.append(torch.is_grad_enabled())
        return orig(*args, **kwargs)

    monkeypatch.setattr(model.module.qu, "forward", spy)
    res = model.differential_expression(
        sample_cov_keys=["meta1_cat"], store_lfc=True, mc_samples=3, delta=0.3
    )
    assert seen
    assert not any(seen)
    for key in ("beta", "effect_size", "pvalue", "padj", "lfc", "lfc_std", "pde"):
        assert np.isfinite(res[key].values).all(), key
    assert res["lfc"].shape[0] == model.adata.n_obs


def test_differential_expression_effect_sizes_equal_in_distribution(model, adata):
    """Flattened-sample DE gives the same test statistics as the per-sample (old) path."""
    torch.manual_seed(0)
    a = model.differential_expression(sample_cov_keys=["meta1_cat"], mc_samples=400)
    torch.manual_seed(1)
    b = model.differential_expression(
        sample_cov_keys=["meta1_cat"], mc_samples=400, use_vmap=False
    )
    # Monte-Carlo noise only: both paths estimate the same quantities.
    np.testing.assert_allclose(a["beta"].values, b["beta"].values, atol=0.05)
    np.testing.assert_allclose(a["effect_size"].values, b["effect_size"].values, rtol=0.35)
