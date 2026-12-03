"""Part 3: responder vs non-responder statistics."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from cellcount.config import POPULATIONS
from cellcount.stats import (boxplot_png, compare_responders, responder_frequencies,
                             significance_statement)


@pytest.fixture()
def freq(con):
    return responder_frequencies(con)


@pytest.fixture()
def cohort_csv(csv_df):
    return csv_df[(csv_df.condition == "melanoma") & (csv_df.treatment == "miraclib")
                  & (csv_df.sample_type == "PBMC") & csv_df.response.isin(["yes", "no"])]


def test_cohort_filter_matches_csv(freq, cohort_csv):
    assert set(freq["sample"]) == set(cohort_csv["sample"])
    assert len(freq) == len(cohort_csv) * len(POPULATIONS)
    assert set(freq["response"]) == {"yes", "no"}


def test_cohort_excludes_other_groups(freq, csv_df):
    excluded = csv_df[(csv_df.sample_type == "WB") | (csv_df.treatment != "miraclib")
                      | (csv_df.condition != "melanoma")]["sample"]
    assert not set(freq["sample"]) & set(excluded)


def test_p_values_match_independent_scipy(freq, cohort_csv):
    result = compare_responders(freq).set_index("population")
    c = cohort_csv.copy()
    total = c[POPULATIONS].sum(axis=1)
    for pop in POPULATIONS:
        pct = c[pop] / total * 100
        p = stats.mannwhitneyu(pct[c.response == "yes"], pct[c.response == "no"]).pvalue
        assert result.loc[pop, "p_value"] == pytest.approx(p)
        assert result.loc[pop, "n_responder_samples"] == (c.response == "yes").sum()


def test_fdr_properties(freq):
    r = compare_responders(freq)
    assert (r["q_value_fdr"] >= r["p_value"] - 1e-12).all()
    assert (r["q_value_fdr"] <= 1).all()
    # BH preserves order of p-values
    ordered = r.sort_values("p_value")
    assert ordered["q_value_fdr"].is_monotonic_increasing


def test_expected_finding_on_real_data(freq):
    """cd4_t_cell is the only nominally significant population and holds at subject level."""
    r = compare_responders(freq).set_index("population")
    assert list(r.index[r["significant"]]) == ["cd4_t_cell"]
    assert r.loc["cd4_t_cell", "robust_subject_level"]
    assert r.loc["cd4_t_cell", "median_diff"] > 0
    assert not r["significant_fdr"].any()


def _synthetic(shift: float, n_subjects: int = 60) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    rows = []
    for i in range(n_subjects):
        resp = "yes" if i % 2 else "no"
        for t in (0, 7, 14):
            for pop in POPULATIONS:
                base = 20 + (shift if (pop == "b_cell" and resp == "yes") else 0)
                rows.append({"sample": f"s{i}_{t}", "subject": f"sbj{i}", "response": resp,
                             "time_from_treatment_start": t, "population": pop,
                             "percentage": base + rng.normal(0, 1)})
    return pd.DataFrame(rows)


def test_detects_planted_effect():
    r = compare_responders(_synthetic(shift=5)).set_index("population")
    assert r.loc["b_cell", "significant_fdr"] and r.loc["b_cell", "robust_subject_level"]
    assert r.loc["b_cell", "rank_biserial"] > 0.9


def test_no_false_positive_without_effect():
    r = compare_responders(_synthetic(shift=0))
    assert not r["significant_fdr"].any()


def test_timepoint_filter(con, cohort_csv):
    f0 = responder_frequencies(con, timepoint=0)
    assert set(f0["time_from_treatment_start"]) == {0}
    assert f0["sample"].nunique() == (cohort_csv.time_from_treatment_start == 0).sum()


def test_statement_mentions_significant_population(freq):
    text = significance_statement(compare_responders(freq))
    assert "cd4_t_cell" in text and "does not survive" in text


def test_boxplot_written(freq, tmp_path):
    out = tmp_path / "box.png"
    boxplot_png(freq, out)
    assert out.exists() and out.stat().st_size > 10_000
