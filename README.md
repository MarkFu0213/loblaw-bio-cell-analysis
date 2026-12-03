# Loblaw Bio — Immune Cell Population Analysis

Analysis pipeline and interactive dashboard for the miraclib clinical-trial cell-count data
(`cell-count.csv`). It loads the data into SQLite (Part 1) and answers Parts 2–4 from that database.

## Quick start (GitHub Codespaces)

```bash
make setup       # install dependencies from requirements.txt
make pipeline    # load DB + run Parts 2–4, writes outputs/
make dashboard   # start the dashboard on port 8501
```

Codespaces forwards port 8501. Open it from the **Ports** tab, or from the "Open in Browser" pop-up.
Run `make test` to run the test suite (47 tests).

## Dashboard

**Live dashboard:** https://loblaw-bio-cell-analysis-3hdunvo3eaottsx4ysqsw9.streamlit.app/

This is hosted on Streamlit Community Cloud from this repository. It builds the same SQLite database
from `cell-count.csv` on startup. If it has been idle, click "Yes, get this app back up!" and wait
about a minute.

**Run it yourself:** `make dashboard` serves the dashboard on port 8501 and prints the exact link to open. It reads the
database built by `make pipeline`.

- **GitHub Codespaces:** the dashboard runs inside the codespace, so open the forwarded URL that
  `make dashboard` prints: `https://<your-codespace-name>-8501.app.github.dev`. You can also click
  **Open in Browser** in the pop-up, or use the **Ports** tab → port 8501 → globe icon.
- **Running locally:** http://localhost:8501

The dashboard has one tab per part:

| Tab | Contents |
|---|---|
| Part 2: Cell frequencies | Per-sample frequency table (`sample, total_count, population, count, percentage`), filterable by project, condition, treatment, sample type, population and sample id, with a CSV download. |
| Part 3: Responders vs non-responders | Boxplots of responders vs non-responders for each population, a time-point selector (all / day 0 / 7 / 14), the written result and a statistics table. |
| Part 4: Baseline subset | Baseline melanoma PBMC miraclib samples, broken down by project, response and sex, plus the average B-cell answer. |

## Repository layout

```
load_data.py          Part 1: schema + loader (run as `python load_data.py`, creates cell_counts.db)
run_pipeline.py       Runs Parts 1–4 end to end and writes outputs/
dashboard.py          Streamlit dashboard (reads cell_counts.db; builds it from the CSV if missing)
.streamlit/config.toml  dashboard theme (light)
cellcount/
  config.py           paths, population order, colours
  db.py               connection helper
  summary.py          Part 2: relative-frequency table (SQL window functions)
  stats.py            Part 3: cohort query, Mann-Whitney + FDR, boxplot
  subsets.py          Part 4: subset queries (pure SQL)
tests/                pytest suite, one file per part + end-to-end pipeline/dashboard tests
Makefile              setup / pipeline / dashboard / test
```

Pipeline outputs (`outputs/`): `summary_table.csv`, `responder_stats.csv`, `responder_boxplot.png`,
`part3_conclusion.txt`, `baseline_samples.csv`, `baseline_samples_per_project.csv`,
`baseline_subjects_by_response.csv`, `baseline_subjects_by_sex.csv`, `part4_answers.txt`.

## Part 1 — Database schema

```
projects    (project_id PK)
subjects    (subject_id PK, project_id FK, condition, age, sex, treatment, response)
samples     (sample_id PK, subject_id FK, sample_type, time_from_treatment_start)
populations (population PK)
cell_counts (sample_id FK, population FK, count)   PK(sample_id, population)
view sample_cell_counts   all of the above joined, one row per sample × population
```

**Design rationale**

- **Normalised by level of observation.** Condition, age, sex, treatment and response describe the
  *patient* and are constant across a patient's samples. The loader checks this and refuses
  inconsistent input. So they live once on `subjects`, while time point and sample type live on `samples`.
  Nothing is duplicated, so nothing can become inconsistent.
- **Counts stored long (`cell_counts`), not as five columns.** Adding a new population (e.g. Tregs) is
  an `INSERT` into `populations`, not a schema migration. Per-sample totals and percentages are a
  single `GROUP BY` / window function, and every analysis filters by population the same way.
- **Constraints guard data quality.** Primary keys, foreign keys and `CHECK`s on `sex`, `response` and
  non-negative counts are all in place. A missing response (healthy controls) is stored as `NULL`, not
  as a string.
- **Scaling.** Indexes cover the common filters (`condition, treatment, response` on subjects and
  `sample_type, time_from_treatment_start` on samples). With hundreds of projects and thousands of
  samples the same schema still works. New metadata (sites, assay batches, visit dates) gets its own
  table with a foreign key instead of more columns. If concurrent writers or very large volumes appear,
  the identical schema ports directly to PostgreSQL.

## Part 2 — Relative frequencies

For each sample, `total_count` is the sum of the five populations and
`percentage = count / total_count × 100`. The output has one row per sample × population (52,500 rows).

## Part 3 — Responders vs non-responders

**Cohort:** melanoma patients, miraclib, PBMC samples only, with response recorded. That is 1,968 samples
from 331 responders and 325 non-responders.

**Method:**
- **Test:** two-sided **Mann-Whitney U** per population. It is non-parametric, and makes no normality
  assumption about bounded percentages.
- **Multiple testing:** **Benjamini-Hochberg FDR** across the 5 populations.
- **Effect size:** **rank-biserial r** and the difference in medians.
- **Repeated measures:** each patient contributes 3 time points, so the test is repeated on one value
  per subject (the mean across that subject's samples) as a sensitivity check.

**Results (all time points):**

| population | median % responders | median % non-responders | p | q (BH) | subject-level p |
|---|---|---|---|---|---|
| b_cell | 9.43 | 9.79 | 0.056 | 0.139 | 0.346 |
| cd8_t_cell | 24.73 | 24.60 | 0.639 | 0.639 | 0.622 |
| **cd4_t_cell** | **30.22** | **29.66** | **0.013** | 0.067 | **0.012** |
| nk_cell | 14.51 | 14.80 | 0.121 | 0.202 | 0.127 |
| monocyte | 19.61 | 19.94 | 0.163 | 0.204 | 0.265 |

**Conclusion:**
- **CD4 T cells are the only population that differs significantly** between responders and
  non-responders (p = 0.013). Responders have a higher CD4 fraction, and the result holds when each
  patient is counted once (p = 0.012).
- **The evidence is modest.** The effect is small (about 0.6 percentage points, rank-biserial r = 0.06),
  and it falls just short of significance after FDR correction across the five populations (q = 0.067).
- **Interpretation:** CD4 T-cell frequency is a candidate response marker worth validating in more
  patients, not a standalone predictor.

## Part 4 — Subset analysis

Melanoma PBMC samples at baseline (`time_from_treatment_start = 0`) from miraclib-treated patients:
656 samples from 656 subjects.

| Samples per project | | Subjects by response | | Subjects by sex | |
|---|---|---|---|---|---|
| prj1 | 384 | responders | 331 | male | 344 |
| prj3 | 272 | non-responders | 325 | female | 312 |

**Average B-cell count for melanoma males who responded, at time 0** (all sample types and treatments):
**10206.15**

## Tests

`make test` runs 47 tests:

- **Part 1 (`test_part1_load_data.py`):**
  - The CSV is rebuilt exactly from the DB.
  - Foreign key and constraint enforcement.
  - Reloading is idempotent.
  - Inconsistent subject metadata is rejected.
  - `python load_data.py` creates a `.db` in the root.
- **Part 2 (`test_part2_summary.py`):**
  - Exact output columns.
  - Every value matches an independent pandas computation.
  - Percentages sum to 100.
- **Part 3 (`test_part3_stats.py`):**
  - The cohort filter is correct.
  - p-values match scipy recomputed directly from the CSV.
  - FDR properties hold.
  - A planted synthetic effect is detected.
  - No false positive without an effect.
- **Part 4 (`test_part4_subsets.py`):** every count, and the 10206.15 answer, is checked against an
  independent pandas filter of the CSV.
- **End-to-end (`test_dashboard_and_pipeline.py`):**
  - The pipeline writes all outputs.
  - The dashboard renders all three tabs with no exceptions, and its filters work (Streamlit `AppTest`).
  - The Makefile targets exist.

## Development notes

I built this project with the help of Claude Code (Anthropic's AI coding assistant). I made the design decisions and reviewed them: the database schema, the choice of statistical tests, how the results are interpreted, and the dashboard layout. I didn't rely on any output without checking it. Every reported number is checked by the test suite against a separate calculation from the raw `cell-count.csv` (see `tests/`). I also ran the full `make setup` → `make pipeline` → `make dashboard` flow on a fresh clone.
