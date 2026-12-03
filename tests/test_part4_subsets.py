"""Part 4: subset queries - each checked against an independent pandas filter on the CSV."""
import pytest

from cellcount.subsets import (avg_b_cell_melanoma_male_responders_t0, baseline_samples,
                               samples_per_project, subjects_by_response, subjects_by_sex)


@pytest.fixture()
def baseline_csv(csv_df):
    return csv_df[(csv_df.condition == "melanoma") & (csv_df.sample_type == "PBMC")
                  & (csv_df.time_from_treatment_start == 0) & (csv_df.treatment == "miraclib")]


def test_baseline_samples_match_csv(con, baseline_csv):
    got = baseline_samples(con)
    assert set(got["sample"]) == set(baseline_csv["sample"])
    assert (got["condition"] == "melanoma").all()
    assert (got["sample_type"] == "PBMC").all()
    assert (got["time_from_treatment_start"] == 0).all()
    assert (got["treatment"] == "miraclib").all()


def test_samples_per_project(con, baseline_csv):
    got = samples_per_project(con).set_index("project")["n_samples"].to_dict()
    assert got == baseline_csv.groupby("project")["sample"].nunique().to_dict()
    assert got == {"prj1": 384, "prj3": 272}


def test_subjects_by_response(con, baseline_csv):
    got = subjects_by_response(con).set_index("response")["n_subjects"].to_dict()
    exp = baseline_csv.groupby("response")["subject"].nunique()
    assert got == {"responder": exp["yes"], "non-responder": exp["no"]}
    assert got == {"responder": 331, "non-responder": 325}


def test_subjects_by_sex(con, baseline_csv):
    got = subjects_by_sex(con).set_index("sex")["n_subjects"].to_dict()
    exp = baseline_csv.groupby("sex")["subject"].nunique()
    assert got == {"male": exp["M"], "female": exp["F"]}
    assert got == {"male": 344, "female": 312}


def test_breakdowns_sum_to_total(con):
    n = baseline_samples(con)["subject"].nunique()
    assert subjects_by_response(con)["n_subjects"].sum() == n
    assert subjects_by_sex(con)["n_subjects"].sum() == n


def test_avg_b_cell_male_melanoma_responders(con, csv_df):
    sub = csv_df[(csv_df.condition == "melanoma") & (csv_df.sex == "M")
                 & (csv_df.response == "yes") & (csv_df.time_from_treatment_start == 0)]
    expected = round(sub["b_cell"].mean(), 2)
    got = avg_b_cell_melanoma_male_responders_t0(con)
    assert got == expected == 10206.15
    assert f"{got:.2f}" == "10206.15"


def test_avg_includes_all_sample_and_treatment_types(con, csv_df):
    """Guard against accidentally reusing the PBMC/miraclib filter."""
    sub = csv_df[(csv_df.condition == "melanoma") & (csv_df.sex == "M")
                 & (csv_df.response == "yes") & (csv_df.time_from_treatment_start == 0)]
    assert sub["sample_type"].nunique() > 1 and sub["treatment"].nunique() > 1


def test_filters_are_overridable(con, csv_df):
    wb = baseline_samples(con, sample_type="WB")
    exp = csv_df[(csv_df.condition == "melanoma") & (csv_df.sample_type == "WB")
                 & (csv_df.time_from_treatment_start == 0) & (csv_df.treatment == "miraclib")]
    assert set(wb["sample"]) == set(exp["sample"])
