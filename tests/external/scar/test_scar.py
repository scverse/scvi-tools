import pytest
import scipy

from scvi.data import synthetic_iid
from scvi.external import SCAR


def test_scar():
    n_latent = 5
    adata = synthetic_iid()

    adata.obs["batch"] = adata.obs["batch"].cat.rename_categories(["batch_2", "batch_3"])

    adata.X = scipy.sparse.csr_matrix(adata.X)
    SCAR.setup_anndata(adata, batch_key="batch", labels_key="labels")

    _ = SCAR.get_ambient_profile(adata, adata, prob=0.0, iterations=1, sample=100)
    model = SCAR(adata, ambient_profile=None, n_latent=n_latent)
    model.train(1, check_val_every_n_epoch=1, train_size=0.5)
    model.get_elbo()
    model.get_latent_representation()
    model.get_marginal_ll(n_mc_samples=5)
    model.get_reconstruction_error()
    model.get_denoised_counts(adata, n_samples=1)
    _ = model.history

    # tests __repr__
    print(model)


@pytest.mark.parametrize(
    ("gene_likelihood", "expected"),
    [
        ("b", "b"),
        ("nb", "nb"),
        ("zinb", "zinb"),
        ("poisson", "poisson"),
        ("negative_binomial", "nb"),
    ],
)
def test_scar_gene_likelihood(gene_likelihood: str, expected: str):
    adata = synthetic_iid(batch_size=50, n_genes=20)
    SCAR.setup_anndata(adata)
    model = SCAR(adata, gene_likelihood=gene_likelihood)
    assert model.module.gene_likelihood == expected
    model.train(1, train_size=0.5)


def test_scar_unknown_gene_likelihood_raises():
    adata = synthetic_iid(batch_size=50, n_genes=20)
    SCAR.setup_anndata(adata)
    model = SCAR(adata, gene_likelihood="unknown")
    with pytest.raises(ValueError, match="`gene_likelihood` must be one of"):
        model.train(1, train_size=0.5)
