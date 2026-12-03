#!/usr/bin/env python
"""Part 1 - Initialise the SQLite database and load cell-count.csv into it.

Usage:
    python load_data.py

Creates ``cell_counts.db`` in the repository root. The script is idempotent:
an existing database file is replaced so reruns always reflect the CSV.

Schema (normalised; one fact per table):

    projects    (project_id PK)
    subjects    (subject_id PK, project_id FK, condition, age, sex,
                 treatment, response)            -- one row per patient
    samples     (sample_id PK, subject_id FK, sample_type,
                 time_from_treatment_start)      -- one row per biological sample
    populations (population PK)                  -- the 5 immune cell populations
    cell_counts (sample_id FK, population FK, count, PK(sample_id, population))
                                                 -- long format: one row per sample x population

Subject-level attributes (condition, age, sex, treatment, response) live on
``subjects`` because they are constant across a subject's samples; the loader
verifies that and fails loudly if the CSV ever violates it. Counts are stored
long so new populations can be added without a schema change.
"""
from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import pandas as pd

from cellcount.config import CSV_PATH, DB_PATH, POPULATIONS

SCHEMA = """
PRAGMA foreign_keys = ON;

CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project_id TEXT NOT NULL REFERENCES projects(project_id),
    condition  TEXT NOT NULL,
    age        INTEGER,
    sex        TEXT CHECK (sex IN ('M', 'F')),
    treatment  TEXT NOT NULL,
    response   TEXT CHECK (response IN ('yes', 'no'))   -- NULL = not applicable (e.g. healthy)
);

CREATE TABLE samples (
    sample_id                 TEXT PRIMARY KEY,
    subject_id                TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type               TEXT NOT NULL,
    time_from_treatment_start INTEGER NOT NULL
);

CREATE TABLE populations (
    population TEXT PRIMARY KEY
);

CREATE TABLE cell_counts (
    sample_id  TEXT    NOT NULL REFERENCES samples(sample_id),
    population TEXT    NOT NULL REFERENCES populations(population),
    count      INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_subjects_filter ON subjects(condition, treatment, response);
CREATE INDEX idx_samples_subject ON samples(subject_id);
CREATE INDEX idx_samples_filter  ON samples(sample_type, time_from_treatment_start);

-- Convenience view: one row per sample x population with all metadata joined.
CREATE VIEW sample_cell_counts AS
SELECT s.sample_id, s.subject_id, sub.project_id, sub.condition, sub.age, sub.sex,
       sub.treatment, sub.response, s.sample_type, s.time_from_treatment_start,
       c.population, c.count
FROM cell_counts c
JOIN samples  s   ON s.sample_id   = c.sample_id
JOIN subjects sub ON sub.subject_id = s.subject_id;
"""

SUBJECT_COLS = ["subject", "project", "condition", "age", "sex", "treatment", "response"]


def _validate(df: pd.DataFrame) -> None:
    required = set(SUBJECT_COLS) | {"sample", "sample_type", "time_from_treatment_start"} | set(POPULATIONS)
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"CSV is missing columns: {sorted(missing)}")
    if df["sample"].duplicated().any():
        raise ValueError("Duplicate sample ids in CSV")
    inconsistent = df[SUBJECT_COLS].drop_duplicates().groupby("subject").size()
    inconsistent = inconsistent[inconsistent > 1]
    if not inconsistent.empty:
        raise ValueError(f"Subject-level attributes differ across samples for: {list(inconsistent.index[:10])}")


def load(csv_path: Path = CSV_PATH, db_path: Path = DB_PATH) -> Path:
    """Create a fresh database at ``db_path`` and load every row of ``csv_path``."""
    df = pd.read_csv(csv_path)
    _validate(df)

    db_path = Path(db_path)
    if db_path.exists():
        db_path.unlink()

    subjects = df[SUBJECT_COLS].drop_duplicates()
    subjects = subjects.astype(object).where(subjects.notna(), None)  # NaN -> NULL
    counts = df.melt(id_vars="sample", value_vars=POPULATIONS, var_name="population", value_name="count")

    con = sqlite3.connect(db_path)
    try:
        con.executescript(SCHEMA)
        with con:
            con.executemany("INSERT INTO projects VALUES (?)", [(p,) for p in sorted(df["project"].unique())])
            con.executemany(
                "INSERT INTO subjects (subject_id, project_id, condition, age, sex, treatment, response) "
                "VALUES (?, ?, ?, ?, ?, ?, ?)",
                [(r.subject, r.project, r.condition, int(r.age), r.sex, r.treatment, r.response)
                 for r in subjects.itertuples(index=False)],
            )
            con.executemany(
                "INSERT INTO samples VALUES (?, ?, ?, ?)",
                df[["sample", "subject", "sample_type", "time_from_treatment_start"]]
                .astype({"time_from_treatment_start": int}).itertuples(index=False, name=None),
            )
            con.executemany("INSERT INTO populations VALUES (?)", [(p,) for p in POPULATIONS])
            con.executemany(
                "INSERT INTO cell_counts VALUES (?, ?, ?)",
                ((s, p, int(c)) for s, p, c in counts.itertuples(index=False, name=None)),
            )
    finally:
        con.close()
    return db_path


def main() -> int:
    path = load()
    con = sqlite3.connect(path)
    n_samples = con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]
    n_subjects = con.execute("SELECT COUNT(*) FROM subjects").fetchone()[0]
    n_counts = con.execute("SELECT COUNT(*) FROM cell_counts").fetchone()[0]
    con.close()
    print(f"Loaded {n_samples} samples, {n_subjects} subjects, {n_counts} cell-count rows into {path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
