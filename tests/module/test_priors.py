import pytest
import torch

from scvi.module.base import GaussianPrior, MogPrior, VampPrior


def test_gaussian_prior_deprecated():
    with pytest.warns(DeprecationWarning, match="GaussianPrior.*removed in scvi-tools 1.6"):
        GaussianPrior()


def test_mog_prior_deprecated():
    with pytest.warns(DeprecationWarning, match="MogPrior.*removed in scvi-tools 1.6"):
        MogPrior(n_components=3, n_latent=2)


def test_vamp_prior_deprecated():
    pseudoinputs = {
        "x": torch.rand(2, 3),
        "batch_index": torch.zeros(2, 1),
        "cat_covs": None,
        "cont_covs": None,
    }
    with pytest.warns(DeprecationWarning, match="VampPrior.*removed in scvi-tools 1.6"):
        VampPrior(
            n_components=2,
            n_cat_list=[1],
            inference=lambda *args, **kwargs: None,
            encoder=torch.nn.Linear(3, 2),
            pseudoinputs=pseudoinputs,
        )
