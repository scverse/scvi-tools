import numpy as np
import pandas as pd
import pytest

from scvi.dataloaders._custom_dataloaders import _join_obs_columns


def _reference(obs_df: pd.DataFrame, column_names: list[str], sep: str) -> pd.Series:
    """The original row-wise implementation."""
    return obs_df[column_names].astype(str).agg(sep.join, axis=1)


def _obs(n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    obs = pd.DataFrame(
        {
            "cat": pd.Categorical(rng.choice(["d1", "d2", "d3"], size=n)),
            "obj": rng.choice(["x", "y//z", ""], size=n).astype(object),
            "int": rng.integers(0, 5, size=n),
            "float": rng.choice([0.5, 1.0, np.nan], size=n),
            "bool": rng.random(n) < 0.5,
            "obj_none": rng.choice(np.array(["a", None, np.nan], dtype=object), size=n),
        },
        index=rng.permutation(n) + 1000,  # non-default index, as a sliced obs frame has
    )
    return obs


@pytest.mark.parametrize(
    "column_names",
    [
        ["cat"],
        ["obj"],
        ["int"],
        ["float"],
        ["bool"],
        ["obj_none"],
        ["cat", "obj"],
        ["cat", "int", "float", "bool", "obj_none"],
        ["int", "int"],
    ],
)
def test_join_obs_columns_matches_rowwise_join(column_names: list[str]):
    obs = _obs()
    try:
        expected = _reference(obs, column_names, "//")
    except TypeError:
        # Depending on the pandas version, ``astype(str)`` keeps missing values missing, which
        # the row-wise join rejects. The vectorized version must reject them too.
        with pytest.raises(TypeError):
            _join_obs_columns(obs, column_names, "//")
        return
    observed = _join_obs_columns(obs, column_names, "//")
    pd.testing.assert_series_equal(observed, expected)
    assert all(isinstance(v, str) for v in observed)
    np.testing.assert_array_equal(observed.unique(), expected.unique())
    # the frame handed in is left untouched
    pd.testing.assert_frame_equal(obs, _obs())


def test_join_obs_columns_assignable_as_column():
    obs = _obs(20)
    obs["_scvi_batch"] = _join_obs_columns(obs, ["cat", "int"], "//")
    assert obs["_scvi_batch"].tolist() == [
        f"{c}//{i}" for c, i in zip(obs["cat"], obs["int"], strict=True)
    ]
