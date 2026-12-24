import pytest
import torch

import scvi.module._vae as vae_module
from scvi import REGISTRY_KEYS
from scvi.module import VAE


@pytest.mark.parametrize("n_samples", [1, 2, 3])
@pytest.mark.parametrize("gene_likelihood", ["zinb", "nb", "poisson"])
@pytest.mark.parametrize("n_input", [100])
@pytest.mark.parametrize("batch_size", [10])
def test_sample(
    n_samples: int,
    gene_likelihood: str,
    n_input: int,
    batch_size: int,
):
    vae = VAE(n_input=n_input, gene_likelihood=gene_likelihood)
    x = torch.randint(0, 100, (batch_size, n_input), dtype=torch.float32)
    batch = torch.zeros(batch_size, dtype=torch.long)
    labels = torch.zeros(batch_size, dtype=torch.long)
    tensors = {
        REGISTRY_KEYS.X_KEY: x,
        REGISTRY_KEYS.BATCH_KEY: batch,
        REGISTRY_KEYS.LABELS_KEY: labels,
    }

    x_hat = vae.sample(tensors, n_samples=n_samples)
    assert x_hat.dtype == torch.float32
    if n_samples > 1:
        assert x_hat.shape == (batch_size, n_input, n_samples)
    else:
        assert x_hat.shape == (batch_size, n_input)


def test_sample_poisson_cpu_detour_forced(monkeypatch):
    """Forces the CPU detour the way a torch without the 'aten::poisson' MPS kernel would."""
    monkeypatch.setattr(vae_module, "_needs_cpu_detour", lambda on_mps, op: True)

    n_input, batch_size = 100, 10
    vae = VAE(n_input=n_input, gene_likelihood="poisson")
    x = torch.randint(0, 100, (batch_size, n_input), dtype=torch.float32)
    batch = torch.zeros(batch_size, dtype=torch.long)
    labels = torch.zeros(batch_size, dtype=torch.long)
    tensors = {
        REGISTRY_KEYS.X_KEY: x,
        REGISTRY_KEYS.BATCH_KEY: batch,
        REGISTRY_KEYS.LABELS_KEY: labels,
    }

    x_hat = vae.sample(tensors, n_samples=1)
    assert x_hat.shape == (batch_size, n_input)
    assert (x_hat >= 0).all()


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_sample_poisson_stays_on_mps():
    n_input, batch_size = 100, 10
    vae = VAE(n_input=n_input, gene_likelihood="poisson").to("mps")
    x = torch.randint(0, 100, (batch_size, n_input), dtype=torch.float32, device="mps")
    batch = torch.zeros(batch_size, dtype=torch.long, device="mps")
    labels = torch.zeros(batch_size, dtype=torch.long, device="mps")
    tensors = {
        REGISTRY_KEYS.X_KEY: x,
        REGISTRY_KEYS.BATCH_KEY: batch,
        REGISTRY_KEYS.LABELS_KEY: labels,
    }

    x_hat = vae.sample(tensors, n_samples=1)
    assert x_hat.shape == (batch_size, n_input)


def test_kl_divergence_helper_matches_torch_for_normals_and_defers_otherwise(monkeypatch):
    from torch.distributions import Categorical, Normal, kl_divergence

    import scvi.module._utils as module_utils
    from scvi.distributions import Normal as ScviNormal
    from scvi.module._utils import _kl_divergence

    torch.manual_seed(0)
    loc_q, scale_q = torch.randn(6, 4), torch.rand(6, 4) + 0.1
    loc_p, scale_p = torch.randn(6, 4), torch.rand(6, 4) + 0.1
    pairs = [
        (Normal(loc_q, scale_q), Normal(loc_p, scale_p)),
        (Normal(loc_q, scale_q), Normal(torch.zeros(6, 4), torch.ones(6, 4))),
        (Normal(loc_q, scale_q), ScviNormal(loc_p, scale_p)),
        (ScviNormal(loc_q, scale_q), Normal(loc_p[0], scale_p[0])),  # broadcasting prior
    ]
    for q, p in pairs:
        torch.testing.assert_close(_kl_divergence(q, p), kl_divergence(q, p), rtol=0, atol=0)

    # the closed form is not reached through torch's dispatcher ...
    calls = []

    def spy(q, p):
        calls.append((type(q), type(p)))
        return kl_divergence(q, p)

    monkeypatch.setattr(module_utils, "kl_divergence", spy)
    _kl_divergence(*pairs[0])
    assert calls == []

    # ... while anything that is not exactly a Normal still is, subclasses included
    class MyNormal(Normal):
        pass

    q_cat = Categorical(logits=torch.randn(5, 3))
    p_cat = Categorical(logits=torch.randn(5, 3))
    torch.testing.assert_close(_kl_divergence(q_cat, p_cat), kl_divergence(q_cat, p_cat))
    _kl_divergence(MyNormal(loc_q, scale_q), Normal(loc_p, scale_p))
    assert calls == [(Categorical, Categorical), (MyNormal, Normal)]


@pytest.mark.parametrize("use_observed_lib_size", [True, False])
def test_loss_kl_terms_equal_torch_kl_divergence(use_observed_lib_size):
    import numpy as np
    from torch.distributions import kl_divergence

    from scvi.module._constants import MODULE_KEYS

    torch.manual_seed(0)
    n_input, n_batch, batch_size = 30, 2, 12
    vae = VAE(
        n_input=n_input,
        n_batch=n_batch,
        use_observed_lib_size=use_observed_lib_size,
        library_log_means=np.array([[1.0, 2.0]], dtype=np.float32),
        library_log_vars=np.array([[0.5, 1.5]], dtype=np.float32),
    )
    tensors = {
        REGISTRY_KEYS.X_KEY: torch.randint(0, 20, (batch_size, n_input), dtype=torch.float32),
        REGISTRY_KEYS.BATCH_KEY: torch.randint(0, n_batch, (batch_size, 1)),
        REGISTRY_KEYS.LABELS_KEY: torch.zeros(batch_size, 1, dtype=torch.long),
    }
    inference_outputs, generative_outputs, losses = vae(tensors, loss_kwargs={"kl_weight": 0.4})

    kl_z = kl_divergence(
        inference_outputs[MODULE_KEYS.QZ_KEY], generative_outputs[MODULE_KEYS.PZ_KEY]
    ).sum(dim=-1)
    torch.testing.assert_close(losses.kl_local[MODULE_KEYS.KL_Z_KEY], kl_z, rtol=0, atol=0)
    if use_observed_lib_size:
        kl_l = torch.zeros_like(kl_z)
    else:
        kl_l = kl_divergence(
            inference_outputs[MODULE_KEYS.QL_KEY], generative_outputs[MODULE_KEYS.PL_KEY]
        ).sum(dim=1)
    torch.testing.assert_close(losses.kl_local[MODULE_KEYS.KL_L_KEY], kl_l, rtol=0, atol=0)
    x = tensors[REGISTRY_KEYS.X_KEY]
    reconst = -generative_outputs[MODULE_KEYS.PX_KEY].log_prob(x).sum(-1)
    torch.testing.assert_close(
        losses.loss, torch.mean(reconst + (0.4 * kl_z + kl_l)), rtol=0, atol=0
    )


def test_negative_binomial_is_alias_for_nb():
    assert VAE(n_input=10, gene_likelihood="negative_binomial").gene_likelihood == "nb"


def test_generative_raises_on_unknown_gene_likelihood():
    vae = VAE(n_input=10, gene_likelihood="unknown")
    with pytest.raises(ValueError, match="`gene_likelihood` must be one of"):
        vae.generative(torch.randn(4, 10), torch.zeros(4, 1), torch.zeros(4, 1))
