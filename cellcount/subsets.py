"""Part 4 - data subset queries (all executed in SQL against the database)."""
from __future__ import annotations

import sqlite3

import pandas as pd

_BASELINE_FILTER = """
FROM samples s
JOIN subjects sub ON sub.subject_id = s.subject_id
WHERE sub.condition = :condition
  AND s.sample_type = :sample_type
  AND s.time_from_treatment_start = :timepoint
  AND sub.treatment = :treatment
"""

DEFAULTS = {"condition": "melanoma", "sample_type": "PBMC", "timepoint": 0, "treatment": "miraclib"}


def _params(**overrides) -> dict:
    return {**DEFAULTS, **{k: v for k, v in overrides.items() if v is not None}}


def baseline_samples(con: sqlite3.Connection, **filters) -> pd.DataFrame:
    """All melanoma PBMC samples at time 0 from miraclib-treated patients."""
    sql = f"""
        SELECT s.sample_id AS sample, s.subject_id AS subject, sub.project_id AS project,
               sub.condition, sub.age, sub.sex, sub.treatment, sub.response,
               s.sample_type, s.time_from_treatment_start
        {_BASELINE_FILTER}
        ORDER BY s.sample_id
    """
    return pd.read_sql(sql, con, params=_params(**filters))


def samples_per_project(con: sqlite3.Connection, **filters) -> pd.DataFrame:
    sql = f"""
        SELECT sub.project_id AS project, COUNT(DISTINCT s.sample_id) AS n_samples
        {_BASELINE_FILTER}
        GROUP BY sub.project_id ORDER BY sub.project_id
    """
    return pd.read_sql(sql, con, params=_params(**filters))


def subjects_by_response(con: sqlite3.Connection, **filters) -> pd.DataFrame:
    sql = f"""
        SELECT CASE sub.response WHEN 'yes' THEN 'responder' WHEN 'no' THEN 'non-responder'
                                 ELSE 'unknown' END AS response,
               COUNT(DISTINCT sub.subject_id) AS n_subjects
        {_BASELINE_FILTER}
        GROUP BY sub.response ORDER BY sub.response DESC
    """
    return pd.read_sql(sql, con, params=_params(**filters))


def subjects_by_sex(con: sqlite3.Connection, **filters) -> pd.DataFrame:
    sql = f"""
        SELECT CASE sub.sex WHEN 'M' THEN 'male' WHEN 'F' THEN 'female' END AS sex,
               COUNT(DISTINCT sub.subject_id) AS n_subjects
        {_BASELINE_FILTER}
        GROUP BY sub.sex ORDER BY sub.sex DESC
    """
    return pd.read_sql(sql, con, params=_params(**filters))


def avg_b_cell_melanoma_male_responders_t0(con: sqlite3.Connection) -> float:
    """Mean b_cell count for melanoma males, responders, time 0 — all sample types and treatments."""
    sql = """
        SELECT AVG(c.count)
        FROM cell_counts c
        JOIN samples  s   ON s.sample_id    = c.sample_id
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE c.population = 'b_cell'
          AND sub.condition = 'melanoma'
          AND sub.sex = 'M'
          AND sub.response = 'yes'
          AND s.time_from_treatment_start = 0
    """
    return round(con.execute(sql).fetchone()[0], 2)
