"""Part 1: schema + loader."""
import sqlite3
import subprocess
import sys

import pandas as pd
import pytest

import load_data
from cellcount.config import POPULATIONS
from tests.conftest import ROOT


def test_tables_exist(con):
    names = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type IN ('table','view')")}
    assert {"projects", "subjects", "samples", "populations", "cell_counts", "sample_cell_counts"} <= names


def test_row_counts_match_csv(con, csv_df):
    assert con.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == len(csv_df)
    assert con.execute("SELECT COUNT(*) FROM subjects").fetchone()[0] == csv_df["subject"].nunique()
    assert con.execute("SELECT COUNT(*) FROM projects").fetchone()[0] == csv_df["project"].nunique()
    assert con.execute("SELECT COUNT(*) FROM cell_counts").fetchone()[0] == len(csv_df) * len(POPULATIONS)


def test_round_trip_reproduces_csv_exactly(con, csv_df):
    """Every value in the CSV can be rebuilt from the database."""
    long = pd.read_sql("SELECT * FROM sample_cell_counts", con)
    wide = long.pivot(index="sample_id", columns="population", values="count").reset_index()
    meta = long.drop(columns=["population", "count"]).drop_duplicates("sample_id")
    rebuilt = meta.merge(wide, on="sample_id").rename(
        columns={"sample_id": "sample", "subject_id": "subject", "project_id": "project"}
    )
    rebuilt = rebuilt[csv_df.columns].sort_values("sample").reset_index(drop=True)
    rebuilt["response"] = rebuilt["response"].fillna(float("nan"))  # SQL NULL -> NaN like read_csv
    expected = csv_df.sort_values("sample").reset_index(drop=True)
    pd.testing.assert_frame_equal(rebuilt, expected, check_dtype=False)


def test_missing_response_is_null_not_string(con, csv_df):
    n_null = con.execute("SELECT COUNT(*) FROM subjects WHERE response IS NULL").fetchone()[0]
    assert n_null == csv_df.loc[csv_df["response"].isna(), "subject"].nunique()
    assert con.execute("SELECT COUNT(*) FROM subjects WHERE response = 'nan'").fetchone()[0] == 0


def test_foreign_keys_hold(con):
    con.execute("PRAGMA foreign_keys = ON")
    assert con.execute("PRAGMA foreign_key_check").fetchall() == []


def test_constraints_reject_bad_rows(con):
    con.execute("PRAGMA foreign_keys = ON")
    with pytest.raises(sqlite3.IntegrityError):
        con.execute("INSERT INTO cell_counts VALUES ('sample00000', 'b_cell', 1)")  # duplicate PK
    with pytest.raises(sqlite3.IntegrityError):
        con.execute("INSERT INTO cell_counts VALUES ('no_such_sample', 'b_cell', 1)")  # FK
    with pytest.raises(sqlite3.IntegrityError):
        con.execute("INSERT INTO subjects VALUES ('x', 'prj1', 'melanoma', 1, 'M', 'miraclib', 'maybe')")


def test_reload_is_idempotent(csv_df, tmp_path):
    from cellcount.config import CSV_PATH
    db = tmp_path / "again.db"
    load_data.load(CSV_PATH, db)
    load_data.load(CSV_PATH, db)  # second run must replace, not duplicate
    with sqlite3.connect(db) as c:
        assert c.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == len(csv_df)


def test_inconsistent_subject_metadata_is_rejected(csv_df, tmp_path):
    bad = csv_df.head(3).copy()
    bad.loc[1, "sex"] = "F" if bad.loc[0, "sex"] == "M" else "M"  # same subject, two sexes
    p = tmp_path / "bad.csv"
    bad.to_csv(p, index=False)
    with pytest.raises(ValueError, match="Subject-level"):
        load_data.load(p, tmp_path / "bad.db")


def test_script_runs_from_root_without_args():
    """`python load_data.py` creates a .db in the repo root."""
    result = subprocess.run([sys.executable, "load_data.py"], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert list(ROOT.glob("*.db")), "no .db file created in repo root"
