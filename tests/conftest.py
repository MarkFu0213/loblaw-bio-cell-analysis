import sqlite3
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cellcount.config import CSV_PATH  # noqa: E402
import load_data  # noqa: E402


@pytest.fixture(scope="session")
def csv_df() -> pd.DataFrame:
    return pd.read_csv(CSV_PATH)


@pytest.fixture(scope="session")
def db_path(tmp_path_factory) -> Path:
    """A freshly loaded database in a temp dir, so tests never depend on repo state."""
    return load_data.load(CSV_PATH, tmp_path_factory.mktemp("db") / "test.db")


@pytest.fixture()
def con(db_path):
    c = sqlite3.connect(db_path)
    yield c
    c.close()
