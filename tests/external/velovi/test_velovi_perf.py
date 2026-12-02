"""Equivalence tests for the batched / vectorized veloVI downstream methods."""

import numpy as np
import pandas as pd
import pytest
import torch
from scipy.stats import ttest_ind

from scvi.data import synthetic_iid
from scvi.external.velovi import VELOVI
from scvi.external.velovi._constants import VELOVI_REGISTRY_KEYS
from scvi.external.velovi._model import (
    _directional_statistics,
    _directional_statistics_per_cell,
)


@pytest.fixture(scope="module")
def model():
    adata = synthetic_iid(batch_size=150, n_genes=40)
    adata.layers["spliced"] = adata.X.copy()
    adata.layers["unspliced"] = adata.X.copy()
    VELOVI.setup_anndata(adata, unspliced_layer="unspliced", spliced_layer="spliced")
    model = VELOVI(adata, n_latent=5)
    model.train(2, train_size=0.8)
    return model


def test_directional_statistics_match_per_cell_reference():
    rng = np.random.default_rng(0)
    velocities = rng.normal(size=(30, 25, 40)).astype(np.float32)
    stats = _directional_statistics(torch.from_numpy(velocities))
    ref = [_directional_statistics_per_cell(velocities[:, i, :]) for i in range(25)]

    np.testing.assert_allclose(
        stats["cosine_sims"].numpy(), np.stack([r[0] for r in ref]), rtol=1e-5, atol=1e-6
    )
    names = [
        "directional_cosine_sim_variance",
        "directional_cosine_sim_difference",
        "directional_variance",
        "directional_difference",
        "directional_cosine_sim_mean",
    ]
    for j, name in enumerate(names, start=1):
        np.testing.assert_allclose(
            stats[name].numpy(), np.array([r[j] for r in ref]), rtol=1e-4, atol=1e-5
        )


def test_posterior_samples_batched_decoding_matches_per_sample(model):
    """Folding posterior samples into the batch axis decodes each sample like before."""
    module = model.module
    dl = model._make_data_loader(adata=model.adata, indices=np.arange(64), batch_size=64)
    tensors = next(iter(dl))
    n_samples = 6
    with torch.inference_mode():
        torch.manual_seed(0)
        chunks = list(model._iter_posterior_samples(tensors, n_samples))
        torch.manual_seed(0)
        inference_outputs = module.inference(
            **module._get_inference_input(tensors), n_samples=n_samples
        )
        z = inference_outputs["z"]
        assert sum(k for *_, k in chunks) == n_samples
        start = 0
        for _, generative_outputs, k in chunks:
            for i in range(k):
                ref = module.generative(
                    **{
                        **module._get_generative_input(
                            tensors, {**inference_outputs, "z": z[start + i]}
                        )
                    }
                )
                rows = slice(i * 64, (i + 1) * 64)
                for key in ("px_pi_alpha", "px_rho", "px_tau"):
                    np.testing.assert_allclose(
                        generative_outputs[key][rows].cpu().numpy(),
                        ref[key].cpu().numpy(),
                        rtol=1e-5,
                        atol=1e-6,
                    )
            start += k


def test_posterior_sample_chunking(model, monkeypatch):
    """Small decode chunks give the same output shapes as a single chunk."""
    import scvi.external.velovi._model as velovi_model

    monkeypatch.setattr(velovi_model, "_POSTERIOR_SAMPLE_MAX_ELEMENTS", 100 * 40 * 4)
    velos = model.get_velocity(n_samples=7, return_mean=False, batch_size=64)
    assert velos.shape == (7, model.adata.n_obs, model.adata.n_vars)
    times = model.get_latent_time(n_samples=3, return_mean=False, batch_size=64)
    assert times.shape == (3, model.adata.n_obs, model.adata.n_vars)
    fit_s, fit_u = model.get_expression_fit(n_samples=3, return_mean=False, return_numpy=True)
    assert fit_s.shape == fit_u.shape == (3, model.adata.n_obs, model.adata.n_vars)
    # get_state_assignment(return_mean=False) concatenates minibatches along the sample axis
    # (pre-existing behaviour), so use a single minibatch here.
    states, _ = model.get_state_assignment(n_samples=3, return_mean=False, batch_size=1000)
    assert states.shape == (3, model.adata.n_obs, model.adata.n_vars, 4)


def _old_velocity_samples(model, n_samples):
    """Previous implementation: one full forward pass per posterior sample."""
    module = model.module
    out = []
    with torch.inference_mode():
        for tensors in model._make_data_loader(adata=model.adata, batch_size=128):
            per = []
            for _ in range(n_samples):
                inf, gen = module.forward(tensors=tensors, compute_loss=False)
                pi = gen["px_pi"]
                switch_time = torch.nn.functional.softplus(module.switch_time_unconstr)
                ind_time = switch_time * gen["px_rho"]
                u_0, s_0 = module._get_induction_unspliced_spliced(
                    inf["alpha"],
                    inf["alpha_1"],
                    inf["lambda_alpha"],
                    inf["beta"],
                    inf["gamma"],
                    switch_time,
                )
                rep_time = (module.t_max - switch_time) * gen["px_tau"]
                mu_rep, ms_rep = module._get_repression_unspliced_spliced(
                    u_0, s_0, inf["beta"], inf["gamma"], rep_time
                )
                velo_rep = inf["beta"] * mu_rep - inf["gamma"] * ms_rep
                mu_ind, ms_ind = module._get_induction_unspliced_spliced(
                    inf["alpha"],
                    inf["alpha_1"],
                    inf["lambda_alpha"],
                    inf["beta"],
                    inf["gamma"],
                    ind_time,
                )
                velo_ind = inf["beta"] * mu_ind - inf["gamma"] * ms_ind
                per.append((pi[..., 0] * velo_ind + pi[..., 2] * velo_rep).cpu().numpy())
            out.append(np.stack(per))
    velos = np.concatenate(out, axis=1)
    spliced = model.adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY)
    return np.clip(velos, -np.asarray(spliced), None)


def test_velocity_equal_in_distribution(model):
    n = 300
    torch.manual_seed(0)
    new = model.get_velocity(n_samples=n, return_mean=False)
    torch.manual_seed(1)
    old = _old_velocity_samples(model, n)
    assert new.shape == old.shape
    sd = np.sqrt((new.var(0) + old.var(0)) / n) + 1e-6
    # per-entry means agree within 5 standard errors (all entries) ...
    assert (np.abs(new.mean(0) - old.mean(0)) <= 5 * sd).mean() > 0.999
    # ... and spreads agree
    np.testing.assert_allclose(new.std(0).mean(), old.std(0).mean(), rtol=0.05)


def test_directional_uncertainty_equal_in_distribution(model):
    n = 200
    torch.manual_seed(0)
    df, cos = model.get_directional_uncertainty(n_samples=n, n_jobs=1)
    assert list(df.columns) == [
        "directional_variance",
        "directional_difference",
        "directional_cosine_sim_variance",
        "directional_cosine_sim_difference",
        "directional_cosine_sim_mean",
    ]
    assert (df.index == model.adata.obs_names).all()
    assert df.dtypes.eq(np.float64).all()
    assert cos.shape == (model.adata.n_obs, n)

    torch.manual_seed(1)
    old = _old_velocity_samples(model, n)
    ref = [_directional_statistics_per_cell(old[:, i, :]) for i in range(old.shape[1])]
    ref_mean = np.array([r[5] for r in ref])
    ref_var = np.array([r[1] for r in ref])
    np.testing.assert_allclose(
        df["directional_cosine_sim_mean"].mean(), ref_mean.mean(), rtol=0.05
    )
    np.testing.assert_allclose(
        df["directional_cosine_sim_variance"].mean(), ref_var.mean(), rtol=0.15
    )


def test_permutation_scores_match_previous_algorithm(model):
    adata = model.adata
    np.random.seed(0)
    torch.manual_seed(0)
    dyn, bdata = model.get_permutation_scores(labels_key="labels")

    # previous algorithm: two successive AnnData copies, gene-by-gene t-tests
    np.random.seed(0)
    manager = model.get_anndata_manager(adata)
    b1 = model._shuffle_layer_celltype(manager, "labels", VELOVI_REGISTRY_KEYS.X_KEY)
    b2 = model._shuffle_layer_celltype(
        model.get_anndata_manager(b1), "labels", VELOVI_REGISTRY_KEYS.U_KEY
    )
    for layer in ("spliced", "unspliced"):
        np.testing.assert_array_equal(bdata.layers[layer], b2.layers[layer])

    b2_manager = model.get_anndata_manager(b2)
    torch.manual_seed(0)
    s_, u_ = model.get_expression_fit(adata, n_samples=10)
    err = np.abs(s_ - manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY))
    err += np.abs(u_ - manager.get_from_registry(VELOVI_REGISTRY_KEYS.U_KEY))
    s_p, u_p = model.get_expression_fit(b2, n_samples=10)
    err_p = np.abs(s_p - b2_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY))
    err_p += np.abs(u_p - b2_manager.get_from_registry(VELOVI_REGISTRY_KEYS.U_KEY))
    celltypes = np.unique(adata.obs["labels"])
    ref = pd.DataFrame(index=adata.var_names, columns=celltypes, data=0.0)
    for ct in celltypes:
        for g in adata.var_names.tolist():
            x = err_p[g][adata.obs["labels"] == ct]
            y = err[g][adata.obs["labels"] == ct]
            ref.loc[g, ct] = ttest_ind(x[:200], y[:200])[0]

    pd.testing.assert_index_equal(dyn.index, ref.index)
    pd.testing.assert_index_equal(dyn.columns, ref.columns)
    np.testing.assert_allclose(dyn.values, ref.values, rtol=1e-5, atol=1e-6)


@pytest.mark.parametrize("time_statistic", ["mean", "max"])
def test_latent_time_keeps_sample_axis(model, time_statistic):
    # several posterior samples and minibatches: samples must not be flattened into cells
    n_cells, n_genes = model.adata.n_obs, model.adata.n_vars
    mean = model.get_latent_time(n_samples=3, batch_size=64, time_statistic=time_statistic)
    assert isinstance(mean, pd.DataFrame)
    assert mean.shape == (n_cells, n_genes)
    samples = model.get_latent_time(
        n_samples=3, batch_size=64, time_statistic=time_statistic, return_mean=False
    )
    assert samples.shape == (3, n_cells, n_genes)
