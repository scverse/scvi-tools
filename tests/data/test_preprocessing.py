import pytest
import torch


def test_poisson_gene_selection():
    import numpy as np
    import pytest

    from scvi.data import poisson_gene_selection, synthetic_iid

    n_top_genes = 10
    adata = synthetic_iid()
    poisson_gene_selection(adata, batch_key="batch", n_top_genes=n_top_genes)
    keys = [
        "highly_variable",
        "observed_fraction_zeros",
        "expected_fraction_zeros",
        "prob_zero_enriched_nbatches",
        "prob_zero_enrichment",
        "prob_zero_enrichment_rank",
    ]
    for key in keys:
        assert key in adata.var.keys()
    assert np.sum(adata.var["highly_variable"]) == n_top_genes
    adata = synthetic_iid(sparse_format="csr_matrix")
    poisson_gene_selection(adata, batch_key="batch", n_top_genes=n_top_genes)
    assert np.sum(adata.var["highly_variable"]) == n_top_genes

    X = adata.X
    adata.X = -X
    with pytest.raises(ValueError):
        poisson_gene_selection(adata, batch_key="batch", n_top_genes=n_top_genes)
    adata.X = 0.25 * X
    with pytest.raises(ValueError):
        poisson_gene_selection(adata, batch_key="batch", n_top_genes=n_top_genes)


def test_poisson_gene_selection_closed_form():
    """The zero-enrichment probability is exact: no sampling, so no noise and no seed."""
    import numpy as np

    from scvi.data import poisson_gene_selection, synthetic_iid

    adata = synthetic_iid(sparse_format="csr_matrix")
    kwargs = {"n_top_genes": 10, "inplace": False, "accelerator": "cpu"}
    df = poisson_gene_selection(adata, **kwargs)
    np.testing.assert_allclose(
        df["prob_zero_enrichment"].to_numpy(),
        df["observed_fraction_zeros"].to_numpy()
        * (1.0 - df["expected_fraction_zeros"].to_numpy()),
        rtol=1e-5,
        atol=1e-7,
    )
    assert df["prob_zero_enrichment"].between(0, 1).all()
    assert df["highly_variable"].sum() == 10

    # deterministic, and independent of the (now unused) ``n_samples`` and ``silent``
    for extra in ({}, {"n_samples": 3}, {"n_samples": 50000, "silent": True}):
        other = poisson_gene_selection(adata, **kwargs, **extra)
        np.testing.assert_array_equal(
            other["prob_zero_enrichment"].to_numpy(), df["prob_zero_enrichment"].to_numpy()
        )
        np.testing.assert_array_equal(
            other["highly_variable"].to_numpy(), df["highly_variable"].to_numpy()
        )


def test_poisson_gene_selection_matches_sampling_estimate():
    """The closed form is what the former Monte Carlo estimate converged to."""
    import numpy as np

    from scvi.data import poisson_gene_selection, synthetic_iid

    adata = synthetic_iid()
    # make zeros common enough for the probabilities to be away from 0
    rng = np.random.default_rng(0)
    adata.X = (adata.X * (rng.random(adata.shape) < 0.3)).astype(np.float32)
    df = poisson_gene_selection(adata, n_top_genes=10, inplace=False, accelerator="cpu")

    generator = torch.Generator().manual_seed(0)
    p_obs = torch.from_numpy(df["observed_fraction_zeros"].to_numpy()).float()
    p_exp = torch.from_numpy(df["expected_fraction_zeros"].to_numpy()).float()
    n_samples = 20000
    obs = torch.bernoulli(p_obs.expand(n_samples, -1), generator=generator)
    exp = torch.bernoulli(p_exp.expand(n_samples, -1), generator=generator)
    estimate = (obs > exp).float().mean(0).numpy()
    assert df["prob_zero_enrichment"].max() > 0.05
    # 5 standard errors of a Bernoulli mean at n_samples = 20000 is below 0.018
    np.testing.assert_allclose(df["prob_zero_enrichment"].to_numpy(), estimate, atol=0.018)


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_poisson_gene_selection_on_mps():
    import numpy as np

    from scvi.data import poisson_gene_selection, synthetic_iid

    n_top_genes = 10
    adata = synthetic_iid()
    poisson_gene_selection(adata, batch_key="batch", n_top_genes=n_top_genes, accelerator="mps")
    assert np.sum(adata.var["highly_variable"]) == n_top_genes


@pytest.mark.internet
def test_add_dna_sequence(save_path: str):
    from scvi.data import add_dna_sequence, synthetic_iid

    adata = synthetic_iid()
    adata = adata[:, :2].copy()
    adata.var["chr"] = "chr1"
    adata.var["start"] = [2, 20]
    adata.var["end"] = [30, 80]
    seq_len = 6
    add_dna_sequence(
        adata,
        seq_len=seq_len,
        genome_name="test_genome",
        genome_dir=save_path,
        install_genome=False,
    )
    assert "dna_sequence" in adata.varm.keys()
    assert "dna_code" in adata.varm.keys()
    assert adata.varm["dna_code"].values.shape[1] == seq_len


class _FakeGenome:
    """Stands in for ``genomepy.Genome``: deterministic sequences, no download."""

    chrom_len = 40

    def __init__(self, *args, **kwargs):
        pass

    def get_seq(self, chrom: str, start: int, end: int) -> str:
        import numpy as np

        rng = np.random.default_rng(sum(map(ord, chrom)))
        # lower-case and non-ACGT characters must be handled like the per-nucleotide encoder
        full = "".join(rng.choice(list("ACGTacgtNnRY"), size=self.chrom_len))
        return full[max(start - 1, 0) : end]  # shorter than requested at the chromosome end


def _reference_dna_sequence(adata, seq_len: int):
    """The original construction of the sequence frame."""
    import pandas as pd

    genome = _FakeGenome()
    df = adata.var[["chr", "start", "end"]]
    seq_dfs = []
    for chrom in adata.var["chr"].unique():
        chrom_df = df[df["chr"] == chrom]
        block_mid = (chrom_df["start"] + chrom_df["end"]) // 2
        block_starts = block_mid - (seq_len // 2)
        block_ends = block_starts + seq_len
        seqs = [
            list(str(genome.get_seq(chrom, start, end)).upper())
            for start, end in zip(block_starts, block_ends - 1, strict=True)
        ]
        seq_dfs.append(pd.DataFrame(seqs, index=chrom_df.index))
    return pd.concat(seq_dfs, axis=0).loc[adata.var_names]


@pytest.mark.parametrize("truncated", [False, True])
def test_add_dna_sequence_matches_per_nucleotide_encoding(monkeypatch, truncated: bool):
    import sys
    from types import SimpleNamespace

    import numpy as np
    import pandas as pd

    from scvi.data import add_dna_sequence, synthetic_iid
    from scvi.data._preprocessing import _dna_to_code

    # Stub the whole module: importing the real genomepy fails on Python builds without
    # ssl.PROTOCOL_TLSv1 (through its mysql-connector-python<=8.4 dependency).
    monkeypatch.setitem(sys.modules, "genomepy", SimpleNamespace(Genome=_FakeGenome))

    adata = synthetic_iid()
    adata = adata[:, :6].copy()
    # interleaved chromosomes, so the per-chromosome blocks have to be put back in var order
    adata.var["chr"] = ["chr1", "chr2", "chr1", "chrX", "chr2", "chr1"]
    adata.var["start"] = [5, 8, 12, 6, 15, 20]
    adata.var["end"] = [15, 18, 22, 16, 25, 30]
    if truncated:
        adata.var.loc[adata.var_names[-1], ["start", "end"]] = [34, 44]  # runs off the end
    seq_len = 8

    add_dna_sequence(adata, seq_len=seq_len, genome_name="fake", install_genome=False)

    sequence_df = adata.varm["dna_sequence"]
    expected_sequence_df = _reference_dna_sequence(adata, seq_len)
    pd.testing.assert_frame_equal(sequence_df, expected_sequence_df)
    assert sequence_df.shape == (adata.n_vars, seq_len)
    assert sequence_df.isna().any().any() == truncated

    code_df = adata.varm["dna_code"]
    np.random.seed(0)
    expected_code_df = expected_sequence_df.map(_dna_to_code)
    assert isinstance(code_df, pd.DataFrame)
    assert code_df.shape == expected_code_df.shape
    pd.testing.assert_index_equal(code_df.index, expected_code_df.index)
    pd.testing.assert_index_equal(code_df.columns, expected_code_df.columns)
    assert list(code_df.dtypes) == list(expected_code_df.dtypes)

    known = sequence_df.isin(list("ACGT")).to_numpy()
    assert known.any()
    assert not known.all()
    observed, expected = code_df.to_numpy(), expected_code_df.to_numpy()
    np.testing.assert_array_equal(observed[known], expected[known])
    # anything else (N, ambiguity codes, missing) gets a random draw from {0, 1, 2}
    assert set(np.unique(observed[~known])) <= {0, 1, 2}


def test_dna_seqs_to_codes():
    import numpy as np

    from scvi.data._preprocessing import _dna_seqs_to_codes

    codes = _dna_seqs_to_codes(["ACGT", "TTGCA", "AN"], 5)
    assert codes.shape == (3, 5)
    assert codes.dtype == np.int64
    np.testing.assert_array_equal(codes[0, :4], [0, 1, 2, 3])
    np.testing.assert_array_equal(codes[1], [3, 3, 2, 1, 0])
    assert codes[2, 0] == 0
    assert set(codes[2, 1:]) <= {0, 1, 2}
    assert codes[0, 4] in {0, 1, 2}
    assert _dna_seqs_to_codes([], 3).shape == (0, 3)


def test_reads_to_fragments():
    from scvi.data import reads_to_fragments, synthetic_iid

    adata = synthetic_iid()
    reads_to_fragments(adata)

    assert "fragments" in adata.layers.keys()

    adata = synthetic_iid(sparse_format="csr_matrix")
    reads_to_fragments(adata)

    assert "fragments" in adata.layers.keys()

    adata = synthetic_iid()
    adata.layers["reads"] = adata.X
    reads_to_fragments(adata, read_layer="reads")

    assert "fragments" in adata.layers.keys()
