"""Shared paths and constants."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"
OUTPUT_DIR = ROOT / "outputs"

# Order matters: used for table/plot ordering everywhere.
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

# Two-group categorical palette (validated default slots 1 and 2).
RESPONDER_COLORS = {"yes": "#257de0", "no": "#f47230"}
RESPONDER_LABELS = {"yes": "Responder", "no": "Non-responder"}
