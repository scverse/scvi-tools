"""Regression tests for model-level bug fixes."""

from __future__ import annotations

import numpy as np
import pytest
import torch

import scvi
from scvi.data import synthetic_iid
from scvi.model import AUTOZI, SCVI, TOTALVI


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


@pytest.mark.parametrize("n_mc_samples_per_pass", [1, 3, 4, 5, 10])
def test_marginal_ll_draws_exactly_n_mc_samples(n_mc_samples_per_pass, monkeypatch):
    """The estimator normalizes by ``n_mc_samples``, so exactly that many samples are drawn."""
    adata = synthetic_iid(batch_size=20, n_genes=20, n_batches=1)
    SCVI.setup_anndata(adata)
    model = SCVI(adata, n_latent=3)
    model.train(1, accelerator="cpu")

    drawn = []
    forward = model.module.forward

    def spy(*args, **kwargs):
        drawn.append(kwargs.get("inference_kwargs", {}).get("n_samples", 1))
        return forward(*args, **kwargs)

    monkeypatch.setattr(model.module, "forward", spy)
    ll = model.get_marginal_ll(
        indices=np.arange(8), n_mc_samples=10, n_mc_samples_per_pass=n_mc_samples_per_pass
    )
    assert sum(drawn) == 10
    assert np.isfinite(ll)


def test_totalvi_marginal_ll_per_cell(totalvi_model):
    model = totalvi_model
    idx = np.arange(10)
    per_cell = model.get_marginal_ll(indices=idx, n_mc_samples=3, return_mean=False)
    assert per_cell.shape == (10,)
    assert torch.isfinite(per_cell).all()
