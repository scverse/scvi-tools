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


def test_vamp_prior_get_prior_with_several_categorical_covariates():
    from scvi.module._constants import MODULE_KEYS

    n_components, n_latent = 4, 3
    seen = {}

    def inference(x, **kwargs):
        seen.update(kwargs)
        return {
            MODULE_KEYS.QZ_KEY: torch.distributions.Normal(
                torch.zeros(n_components, n_latent), torch.ones(n_components, n_latent)
            )
        }

    pseudoinputs = {
        "x": torch.rand(n_components, 5),
        "batch_index": torch.zeros(n_components, 1),
        "cat_covs": [torch.ones(n_components, 1), torch.zeros(n_components, 1)],
        "cont_covs": None,
    }
    with pytest.warns(DeprecationWarning, match="VampPrior"):
        prior = VampPrior(
            n_components=n_components,
            n_cat_list=[2, 3, 2],
            inference=inference,
            encoder=torch.nn.Linear(5, n_latent),
            pseudoinputs=pseudoinputs,
        )
    dist = prior.get_prior()

    assert dist.sample().shape == (n_latent,)
    assert seen["batch_index"].shape == (n_components, 1)
    assert len(seen["cat_covs"]) == 2
