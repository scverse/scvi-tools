"""Regression tests for MrVI bug fixes."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
import torch

from scvi.data import synthetic_iid
from scvi.external import MRVI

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
