"""Database connection helper."""
import sqlite3
from pathlib import Path

from cellcount.config import DB_PATH


def connect(db_path: Path | str = DB_PATH) -> sqlite3.Connection:
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"{db_path} not found - run `python load_data.py` (or `make pipeline`) first")
    return sqlite3.connect(db_path)
