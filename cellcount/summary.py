"""Part 2 - relative frequency of each cell population in each sample."""
import sqlite3

import pandas as pd

from cellcount.config import POPULATIONS

SUMMARY_COLUMNS = ["sample", "total_count", "population", "count", "percentage"]

_SUMMARY_SQL = """
SELECT sample_id                                       AS sample,
       SUM(count) OVER (PARTITION BY sample_id)        AS total_count,
       population,
       count,
       100.0 * count / SUM(count) OVER (PARTITION BY sample_id) AS percentage
FROM cell_counts
"""


def summary_table(con: sqlite3.Connection) -> pd.DataFrame:
    """One row per (sample, population) with total_count, count and percentage."""
    df = pd.read_sql(_SUMMARY_SQL, con)
    df["population"] = pd.Categorical(df["population"], categories=POPULATIONS, ordered=True)
    df = df.sort_values(["sample", "population"]).reset_index(drop=True)
    df["population"] = df["population"].astype(str)
    return df[SUMMARY_COLUMNS]
