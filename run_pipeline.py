#!/usr/bin/env python
"""Run the full pipeline end to end: load DB (Part 1) -> Parts 2-4 -> outputs/.

Usage:
    python run_pipeline.py
"""
from __future__ import annotations

import sys

import load_data
from cellcount.config import DB_PATH, OUTPUT_DIR
from cellcount.db import connect
from cellcount.stats import (boxplot_png, compare_responders, responder_frequencies,
                             significance_statement)
from cellcount.subsets import (avg_b_cell_melanoma_male_responders_t0, baseline_samples,
                               samples_per_project, subjects_by_response, subjects_by_sex)
from cellcount.summary import summary_table


def run(output_dir=OUTPUT_DIR, db_path=DB_PATH) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)

    print("[Part 1] Loading cell-count.csv into SQLite ...")
    load_data.load(db_path=db_path)
    con = connect(db_path)
    try:
        print("[Part 2] Building relative-frequency summary table ...")
        summary = summary_table(con)
        summary.to_csv(output_dir / "summary_table.csv", index=False)

        print("[Part 3] Responders vs non-responders (melanoma, miraclib, PBMC) ...")
        freq = responder_frequencies(con)
        result = compare_responders(freq)
        result.to_csv(output_dir / "responder_stats.csv", index=False)
        boxplot_png(freq, output_dir / "responder_boxplot.png", result)
        conclusion = significance_statement(result)
        (output_dir / "part3_conclusion.txt").write_text(conclusion + "\n")

        print("[Part 4] Baseline subset queries ...")
        baseline_samples(con).to_csv(output_dir / "baseline_samples.csv", index=False)
        per_project = samples_per_project(con)
        by_response = subjects_by_response(con)
        by_sex = subjects_by_sex(con)
        per_project.to_csv(output_dir / "baseline_samples_per_project.csv", index=False)
        by_response.to_csv(output_dir / "baseline_subjects_by_response.csv", index=False)
        by_sex.to_csv(output_dir / "baseline_subjects_by_sex.csv", index=False)
        avg_b = avg_b_cell_melanoma_male_responders_t0(con)
    finally:
        con.close()

    answers = "\n".join([
        "Part 4 - melanoma PBMC baseline (t=0) samples, miraclib-treated",
        "Samples per project:", per_project.to_string(index=False),
        "Subjects by response:", by_response.to_string(index=False),
        "Subjects by sex:", by_sex.to_string(index=False),
        "",
        f"Average B cells, melanoma males, responders, t=0 (all sample/treatment types): {avg_b:.2f}",
    ])
    (output_dir / "part4_answers.txt").write_text(answers + "\n")

    print("\n" + conclusion + "\n\n" + answers)
    print(f"\nOutputs written to {output_dir}/  |  database: {db_path.name}")
    return {"summary": summary, "stats": result, "avg_b_cell": avg_b}


if __name__ == "__main__":
    run()
    sys.exit(0)
