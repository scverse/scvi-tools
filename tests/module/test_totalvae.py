import numpy as np
import pytest
import torch

from scvi import REGISTRY_KEYS
from scvi.module import TOTALVAE

N_GENES, N_PROTEINS, N_BATCH, N_OBS = 12, 7, 3, 16


def _protein_batch_mask(seed=0):
    rng = np.random.default_rng(seed)
    mask = {str(b): rng.random(N_PROTEINS) > 0.4 for b in range(N_BATCH)}
    mask["0"][:] = True
    return mask


def _module(protein_batch_mask, **kwargs):
    torch.manual_seed(0)
    return TOTALVAE(
        N_GENES,
        N_PROTEINS,
        n_batch=N_BATCH,
        n_panel=N_BATCH,
        n_latent=4,
        n_hidden=16,
        protein_batch_mask=protein_batch_mask,
        **kwargs,
    )


def _tensors(seed=0):
    generator = torch.Generator().manual_seed(seed)
    batch = torch.randint(0, N_BATCH, (N_OBS, 1), generator=generator)
    batch[:N_BATCH, 0] = torch.arange(N_BATCH)  # every panel present
    return {
        REGISTRY_KEYS.X_KEY: torch.poisson(3 * torch.rand(N_OBS, N_GENES, generator=generator)),
        REGISTRY_KEYS.PROTEIN_EXP_KEY: torch.poisson(
            20 * torch.rand(N_OBS, N_PROTEINS, generator=generator)
        ),
        REGISTRY_KEYS.BATCH_KEY: batch,
        REGISTRY_KEYS.LABELS_KEY: torch.zeros(N_OBS, 1, dtype=torch.long),
    }


def _reference_mask_minibatch(protein_batch_mask, panel_index, y):
    """The per-panel loop ``TOTALVAE.loss`` used before the lookup table."""
    pro_batch_mask_minibatch = torch.zeros_like(y)
    for b in torch.unique(panel_index):
        b_indices = (panel_index == b).reshape(-1)
        pro_batch_mask_minibatch[b_indices] = torch.tensor(
            protein_batch_mask[str(int(b.item()))].astype(np.float32), device=y.device
        )
    return pro_batch_mask_minibatch


def test_protein_mask_lookup_matches_the_per_panel_loop():
    mask = _protein_batch_mask()
    module = _module(mask)
    tensors = _tensors()
    panel_index = tensors[REGISTRY_KEYS.BATCH_KEY]
    y = tensors[REGISTRY_KEYS.PROTEIN_EXP_KEY]

    assert module.protein_batch_mask is mask
    assert module._protein_batch_mask_table.shape == (N_BATCH, N_PROTEINS)
    result = module._get_protein_batch_mask_minibatch(panel_index, y)
    expected = _reference_mask_minibatch(mask, panel_index, y)
    assert result.dtype == expected.dtype
    torch.testing.assert_close(result, expected, rtol=0, atol=0)
    # also for a float, 1-D panel index and a float64 target
    result = module._get_protein_batch_mask_minibatch(panel_index.float().squeeze(-1), y.double())
    assert result.dtype == torch.float64
    torch.testing.assert_close(result, expected.double(), rtol=0, atol=0)


def test_protein_mask_table_is_not_part_of_the_state_dict():
    with_mask = _module(_protein_batch_mask())
    without_mask = _module(None)
    assert without_mask.protein_batch_mask is None
    assert without_mask._protein_batch_mask_table is None
    assert (
        without_mask._get_protein_batch_mask_minibatch(torch.zeros(2, 1), torch.zeros(2, 7))
        is None
    )
    assert set(with_mask.state_dict()) == set(without_mask.state_dict())
    assert not any("protein_batch_mask" in key for key in with_mask.state_dict())
    # a state dict saved without the table loads strictly into a module that has one
    with_mask.load_state_dict(without_mask.state_dict(), strict=True)
    # the table follows the module across dtype / device moves like any buffer
    assert "_protein_batch_mask_table" in dict(with_mask.named_buffers())


def test_protein_mask_table_follows_reassignment_and_falls_back_when_unstackable():
    module = _module(_protein_batch_mask(seed=0))
    tensors = _tensors()
    panel_index = tensors[REGISTRY_KEYS.BATCH_KEY]
    y = tensors[REGISTRY_KEYS.PROTEIN_EXP_KEY]

    new_mask = _protein_batch_mask(seed=1)
    module.protein_batch_mask = new_mask
    torch.testing.assert_close(
        module._get_protein_batch_mask_minibatch(panel_index, y),
        _reference_mask_minibatch(new_mask, panel_index, y),
        rtol=0,
        atol=0,
    )

    # keys that are not 0..n-1 cannot be stacked into a table: the loop is used instead
    sparse_keys = {"0": new_mask["0"], "2": new_mask["2"]}
    module.protein_batch_mask = sparse_keys
    assert module._protein_batch_mask_table is None
    only_known = panel_index[(panel_index != 1).reshape(-1)]
    torch.testing.assert_close(
        module._get_protein_batch_mask_minibatch(only_known, y[: len(only_known)]),
        _reference_mask_minibatch(sparse_keys, only_known, y[: len(only_known)]),
        rtol=0,
        atol=0,
    )
    with pytest.raises(KeyError):
        module._get_protein_batch_mask_minibatch(panel_index, y)

    module.protein_batch_mask = None
    assert module._protein_batch_mask_table is None


@pytest.mark.parametrize("gene_likelihood", ["nb", "zinb"])
def test_loss_with_lookup_table_equals_loss_with_per_panel_loop(gene_likelihood):
    mask = _protein_batch_mask()
    module = _module(mask, gene_likelihood=gene_likelihood)
    tensors = _tensors()

    def run(use_table):
        table = module._protein_batch_mask_table
        if not use_table:
            module._protein_batch_mask_table = None  # forces the per-panel loop
        try:
            torch.manual_seed(1)
            _, _, losses = module(tensors, loss_kwargs={"kl_weight": 0.3})
        finally:
            module._protein_batch_mask_table = table
        return losses

    new, old = run(True), run(False)
    torch.testing.assert_close(new.loss, old.loss, rtol=0, atol=0)
    for key in old.reconstruction_loss:
        torch.testing.assert_close(
            new.reconstruction_loss[key], old.reconstruction_loss[key], rtol=0, atol=0
        )
    for key in old.kl_local:
        torch.testing.assert_close(new.kl_local[key], old.kl_local[key], rtol=0, atol=0)
    # the mask really is applied: an unmasked module gives a different protein loss
    torch.manual_seed(1)
    module.protein_batch_mask = None
    _, _, unmasked = module(tensors, loss_kwargs={"kl_weight": 0.3})
    assert not torch.equal(
        unmasked.reconstruction_loss["reconst_loss_protein"],
        new.reconstruction_loss["reconst_loss_protein"],
    )


def test_efficiency_prior_with_scalar_parameters_matches_tensor_parameters():
    """``LogNormal(0.0, 1.0)`` replaces a pair of one-element tensors moved to the device."""
    value = torch.rand(N_OBS, N_PROTEINS) * 3 + 1e-3
    old = -torch.distributions.LogNormal(
        torch.tensor([0.0]).to(value.device), torch.tensor([1.0]).to(value.device)
    ).log_prob(value)
    new = -torch.distributions.LogNormal(0.0, 1.0).log_prob(value)
    assert new.shape == old.shape
    torch.testing.assert_close(new, old, rtol=0, atol=0)


@pytest.mark.parametrize(
    ("gene_dispersion", "protein_dispersion"),
    [("gene", "protein"), ("gene-batch", "protein-batch"), ("gene-label", "protein-label")],
)
def test_inference_outputs_and_dispersions_are_unchanged(gene_dispersion, protein_dispersion):
    """``inference`` never returned the dispersions; ``generative`` still computes them."""
    module = _module(
        None, gene_dispersion=gene_dispersion, protein_dispersion=protein_dispersion, n_labels=2
    )
    tensors = _tensors()
    inference_outputs, generative_outputs, losses = module(tensors)
    assert set(inference_outputs) == {
        "z",
        "qz",
        "ql",
        "library_gene",
        "untran_z",
        "untran_l",
        "back_mean_prior",
    }
    px_r = generative_outputs["px_"]["r"]
    py_r = generative_outputs["py_"]["r"]
    batch = tensors[REGISTRY_KEYS.BATCH_KEY].squeeze(-1)
    label = tensors[REGISTRY_KEYS.LABELS_KEY].squeeze(-1)
    if gene_dispersion == "gene":
        torch.testing.assert_close(px_r, torch.exp(module.px_r))
        torch.testing.assert_close(py_r, torch.exp(module.py_r))
    elif gene_dispersion == "gene-batch":
        torch.testing.assert_close(px_r, torch.exp(module.px_r.t()[batch]))
        torch.testing.assert_close(py_r, torch.exp(module.py_r.t()[batch]))
    else:
        torch.testing.assert_close(px_r, torch.exp(module.px_r.t()[label]))
        torch.testing.assert_close(py_r, torch.exp(module.py_r.t()[label]))
    assert torch.isfinite(losses.loss)
