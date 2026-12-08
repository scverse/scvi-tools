"""Decoding only the requested contrastiveVI output gives the same values as before."""

import numpy as np
import pandas as pd
import pytest
import torch

from scvi.external import ContrastiveVI


@pytest.fixture
def model(mock_contrastive_adata, mock_background_indices, mock_target_indices):
    ContrastiveVI.setup_anndata(
        mock_contrastive_adata, layer="raw_counts", batch_key="batch", labels_key="labels"
    )
    model = ContrastiveVI(
        mock_contrastive_adata,
        n_hidden=16,
        n_background_latent=4,
        n_salient_latent=4,
        n_layers=2,
    )
    model.train(
        background_indices=mock_background_indices,
        target_indices=mock_target_indices,
        max_epochs=1,
        batch_size=20,
    )
    return model


@pytest.mark.parametrize("n_samples", [1, 3])
def test_salient_expression_matches_full_decoding(model, n_samples):
    kwargs = {"n_samples": n_samples, "batch_size": 32, "transform_batch": ["batch_0", "batch_1"]}
    torch.manual_seed(0)
    full = model.get_normalized_expression(**kwargs)
    torch.manual_seed(0)
    salient = model.get_salient_normalized_expression(**kwargs)
    assert set(full) == {"background", "salient"}
    pd.testing.assert_frame_equal(salient, full["salient"])


@pytest.mark.parametrize("expression_type", ["background", "salient"])
def test_specific_expression_matches_full_decoding(model, expression_type):
    torch.manual_seed(0)
    full = model.get_normalized_expression(n_samples=2, return_numpy=True)
    torch.manual_seed(0)
    specific = model.get_specific_normalized_expression(
        n_samples=2, return_numpy=True, expression_type=expression_type
    )
    np.testing.assert_array_equal(specific, full[expression_type])


def test_indices_to_return_salient_selection(model):
    target = np.arange(10, 30)
    for indices, key in ((np.arange(12, 20), "salient"), (np.arange(0, 20), "background")):
        torch.manual_seed(0)
        full = model.get_normalized_expression(indices=indices, return_numpy=True)
        torch.manual_seed(0)
        specific = model.get_specific_normalized_expression(
            indices=indices, return_numpy=True, indices_to_return_salient=target
        )
        np.testing.assert_array_equal(specific, full[key])


def test_unknown_expression_type_still_raises_key_error(model):
    with pytest.raises(KeyError):
        model.get_specific_normalized_expression(expression_type="unknown")


def test_decoder_called_once_per_batch_for_single_output(model, monkeypatch):
    calls = []
    original = model.module._generic_generative

    def spy(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(model.module, "_generic_generative", spy)
    n_batches = len(model._make_data_loader(adata=model.adata, batch_size=32))
    model.get_salient_normalized_expression(batch_size=32)
    assert len(calls) == n_batches
    calls.clear()
    model.get_normalized_expression(batch_size=32)
    assert len(calls) == 2 * n_batches
