"""Equivalence tests for the memory-bounded VIVS computations."""

import numpy as np
import pytest
import torch

from scvi import REGISTRY_KEYS
from scvi.data import synthetic_iid
from scvi.external.vivs import _model as vivs_model
from scvi.external.vivs._constants import VIVS_REGISTRY_KEYS
from scvi.external.vivs._model import VIVS


@pytest.fixture(scope="module")
def model():
    adata = synthetic_iid(n_genes=50)
    VIVS.setup_anndata(adata, y_obsm_key="protein_expression", batch_key="batch")
    model = VIVS(adata, n_hidden=8, n_latent=4)
    model.train(max_epochs=1)
    return model


def _batch(model, n=32):
    dl = model._make_data_loader(adata=model.adata, indices=np.arange(n), batch_size=n)
    tensors = next(iter(dl))
    device = model.module.device
    return (
        tensors[REGISTRY_KEYS.X_KEY].to(device),
        tensors[VIVS_REGISTRY_KEYS.Y_KEY].to(device),
        tensors[REGISTRY_KEYS.BATCH_KEY].to(device),
    )


def test_gene_correlations_match_outer_product_formula(model):
    torch.manual_seed(0)
    corr = model.get_gene_correlations(batch_size=64)

    # previous implementation: explicit per-cell outer products
    torch.manual_seed(0)
    module = model.module
    device = module.device
    n_genes = model.summary_stats.n_vars
    x_sum = torch.zeros(n_genes, device=device)
    xx_sum = torch.zeros(n_genes, n_genes, device=device)
    n_obs = 0
    with torch.inference_mode():
        for tensors in model._make_data_loader(adata=model.adata, batch_size=64):
            x = tensors[REGISTRY_KEYS.X_KEY].to(device)
            batch_index = tensors[REGISTRY_KEYS.BATCH_KEY].to(device)
            inf = module.inference(x=x, batch_index=batch_index)
            scale = module.generative(z=inf["z"], library=inf["library"], batch_index=batch_index)[
                "px"
            ].scale
            x_sum += scale.sum(0)
            xx_sum += torch.bmm(scale.unsqueeze(-1), scale.unsqueeze(1)).sum(0)
            n_obs += x.shape[0]
        x_mean = (x_sum / n_obs).unsqueeze(0)
        cov = xx_sum / n_obs - x_mean.T @ x_mean
        d = torch.diag(1.0 / torch.sqrt(torch.diag(cov)))
        expected = (d @ cov @ d).cpu().numpy()

    assert corr.dtype == expected.dtype
    np.testing.assert_allclose(corr, expected, rtol=1e-3, atol=1e-3)


def test_chunked_gene_vmap_matches_unchunked_and_loop(model, monkeypatch):
    x, y, batch_index = _batch(model)
    torch.manual_seed(0)
    x_tilde = torch.poisson(x + 1.0)
    n_genes = x.shape[1]
    with torch.inference_mode():
        full = model._get_importance_vmap(x, x_tilde, batch_index, y)
        monkeypatch.setattr(vivs_model, "_VMAP_MAX_ELEMENTS", 7 * x.shape[0] * n_genes)
        assert vivs_model._vmap_chunk_size(x.shape[0], n_genes) == 7
        chunked = model._get_importance_vmap(x, x_tilde, batch_index, y)
        loop = torch.stack(
            [
                model._compute_gene_statistic(x, x_tilde[:, g], g, batch_index, y)
                for g in range(n_genes)
            ]
        )
    assert chunked.shape == full.shape == loop.shape
    np.testing.assert_allclose(chunked.cpu().numpy(), full.cpu().numpy(), rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(chunked.cpu().numpy(), loop.cpu().numpy(), rtol=1e-4, atol=1e-4)


def test_chunked_group_vmap_matches_unchunked_and_loop(model, monkeypatch):
    x, y, batch_index = _batch(model)
    torch.manual_seed(0)
    x_tilde = torch.poisson(x + 1.0)
    n_genes = x.shape[1]
    groups = torch.arange(n_genes, device=x.device) % 11
    group_oh = torch.nn.functional.one_hot(groups).float()
    with torch.inference_mode():
        full = model._compute_group_statistics(x, x_tilde, group_oh, batch_index, y, True)
        monkeypatch.setattr(vivs_model, "_VMAP_MAX_ELEMENTS", 4 * x.shape[0] * n_genes)
        chunked = model._compute_group_statistics(x, x_tilde, group_oh, batch_index, y, True)
        loop = model._compute_group_statistics(x, x_tilde, group_oh, batch_index, y, False)
    assert chunked.shape == full.shape == loop.shape == (11, y.shape[1])
    np.testing.assert_allclose(chunked.cpu().numpy(), full.cpu().numpy(), rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(chunked.cpu().numpy(), loop.cpu().numpy(), rtol=1e-4, atol=1e-4)
