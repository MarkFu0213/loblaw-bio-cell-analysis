"""End-to-end: pipeline writes outputs; dashboard renders Parts 2-4 from the DB without errors."""
import subprocess
import sys

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from tests.conftest import ROOT


@pytest.fixture(scope="module")
def pipeline_outputs():
    res = subprocess.run([sys.executable, "run_pipeline.py"], cwd=ROOT, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return ROOT / "outputs", res.stdout


def test_pipeline_writes_all_outputs(pipeline_outputs):
    out, _ = pipeline_outputs
    for name in ["summary_table.csv", "responder_stats.csv", "responder_boxplot.png", "part3_conclusion.txt",
                 "baseline_samples.csv", "baseline_samples_per_project.csv",
                 "baseline_subjects_by_response.csv", "baseline_subjects_by_sex.csv", "part4_answers.txt"]:
        assert (out / name).exists(), name


def test_pipeline_summary_csv_format(pipeline_outputs):
    out, _ = pipeline_outputs
    df = pd.read_csv(out / "summary_table.csv")
    assert list(df.columns) == ["sample", "total_count", "population", "count", "percentage"]
    assert len(df) == 52500


def test_pipeline_reports_answer(pipeline_outputs):
    out, stdout = pipeline_outputs
    assert "10206.15" in stdout
    assert "10206.15" in (out / "part4_answers.txt").read_text()


@pytest.fixture(scope="module")
def app(pipeline_outputs):
    at = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=60)
    at.run()
    return at


def test_dashboard_renders_without_exceptions(app):
    assert not app.exception, [e.value for e in app.exception]
    assert not app.error


def test_dashboard_has_three_part_tabs(app):
    labels = [t.label for t in app.tabs]
    assert any("Part 2" in l for l in labels)
    assert any("Part 3" in l for l in labels)
    assert any("Part 4" in l for l in labels)


def test_dashboard_part2_table_columns(app):
    df = app.dataframe[0].value
    assert list(df.columns) == ["sample", "total_count", "population", "count", "percentage"]
    assert len(df) == 52500


def _markdown(app) -> str:
    return "\n".join(m.value for m in app.markdown)


def test_dashboard_shows_part3_conclusion_and_part4_answer(app):
    md = _markdown(app)
    assert "**cd4_t_cell** differs significantly" in md
    assert any(m.value == "10206.15" for m in app.metric)


def test_dashboard_part4_counts(app):
    frames = [d.value for d in app.dataframe]
    by_col = {tuple(f.columns): f for f in frames}
    proj = by_col[("Project", "Samples")].set_index("Project")["Samples"].to_dict()
    resp = by_col[("Response", "Subjects")].set_index("Response")["Subjects"].to_dict()
    sex = by_col[("Sex", "Subjects")].set_index("Sex")["Subjects"].to_dict()
    assert proj == {"prj1": 384, "prj3": 272}
    assert resp == {"responder": 331, "non-responder": 325}
    assert sex == {"male": 344, "female": 312}


def test_dashboard_timepoint_filter(app):
    app.radio[0].set_value("Day 0").run()
    assert not app.exception
    assert any(c.value.startswith("656 samples") for c in app.caption)


def test_dashboard_part2_filter(app):
    app.multiselect[4].set_value(["b_cell"]).run()
    assert not app.exception
    df = app.dataframe[0].value
    assert set(df["population"]) == {"b_cell"} and len(df) == 10500


@pytest.mark.parametrize("target", ["setup", "pipeline", "dashboard"])
def test_makefile_targets_exist(target):
    res = subprocess.run(["make", "-n", target], cwd=ROOT, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


def test_dashboard_builds_db_when_missing(tmp_path, monkeypatch):
    """Hosted deployments start without the .db (it is gitignored); the dashboard must build it."""
    import cellcount.config as cfg
    missing = tmp_path / "fresh.db"
    monkeypatch.setattr(cfg, "DB_PATH", missing)
    at = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert missing.exists()
    assert any(m.value == "10206.15" for m in at.metric)
