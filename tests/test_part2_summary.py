"""Part 2: per-sample relative frequency table."""
import numpy as np
import pandas as pd

from cellcount.config import POPULATIONS
from cellcount.summary import SUMMARY_COLUMNS, summary_table


def test_columns_exact(con):
    assert list(summary_table(con).columns) == SUMMARY_COLUMNS


def test_one_row_per_sample_population(con, csv_df):
    df = summary_table(con)
    assert len(df) == len(csv_df) * len(POPULATIONS)
    assert not df.duplicated(["sample", "population"]).any()
    assert set(df["population"]) == set(POPULATIONS)


def test_percentages_sum_to_100(con):
    sums = summary_table(con).groupby("sample")["percentage"].sum()
    assert np.allclose(sums, 100.0)


def test_matches_independent_pandas_computation(con, csv_df):
    """Recompute straight from the CSV and compare every value."""
    exp = csv_df[["sample"] + POPULATIONS].copy()
    exp["total_count"] = exp[POPULATIONS].sum(axis=1)
    exp = exp.melt(id_vars=["sample", "total_count"], var_name="population", value_name="count")
    exp["percentage"] = exp["count"] / exp["total_count"] * 100
    got = summary_table(con)
    merged = got.merge(exp, on=["sample", "population"], suffixes=("", "_exp"))
    assert len(merged) == len(got)
    assert (merged["total_count"] == merged["total_count_exp"]).all()
    assert (merged["count"] == merged["count_exp"]).all()
    assert np.allclose(merged["percentage"], merged["percentage_exp"])


def test_known_sample_values(con):
    # sample00000: 10908, 24440, 20491, 13864, 23511 -> total 93214
    s = summary_table(con).query("sample == 'sample00000'").set_index("population")
    assert (s["total_count"] == 93214).all()
    assert s.loc["b_cell", "count"] == 10908
    assert abs(s.loc["b_cell", "percentage"] - 10908 / 93214 * 100) < 1e-9


def test_population_order_is_stable(con):
    first = summary_table(con).head(5)
    assert list(first["population"]) == POPULATIONS
