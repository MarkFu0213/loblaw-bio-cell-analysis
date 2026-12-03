"""Part 3 - responders vs non-responders: relative-frequency comparison.

Method
------
* Cohort: melanoma patients treated with miraclib, PBMC samples only
  (optionally restricted to one time point).
* Test: two-sided Mann-Whitney U per population on the sample-level
  percentages from the Part 2 summary table. Non-parametric because
  percentages are bounded and need not be normal.
* Multiple testing: Benjamini-Hochberg FDR across the five populations.
* Effect size: rank-biserial correlation (r = 1 - 2U/(n1*n2), positive means
  responders tend to be higher) and the difference in medians (percentage points).
* Sensitivity: each subject contributes up to three time points, so samples
  are not fully independent. We repeat the test on one value per subject
  (mean across their samples). A finding is only "robust" if it holds there too.
"""
from __future__ import annotations

import sqlite3

import numpy as np
import pandas as pd
from scipy import stats

from cellcount.config import POPULATIONS, RESPONDER_COLORS

ALPHA = 0.05

_COHORT_SQL = """
WITH freq AS (
    SELECT sample_id, population, count,
           SUM(count) OVER (PARTITION BY sample_id) AS total_count,
           100.0 * count / SUM(count) OVER (PARTITION BY sample_id) AS percentage
    FROM cell_counts
)
SELECT f.sample_id AS sample, s.subject_id AS subject, sub.response,
       s.time_from_treatment_start, f.population, f.count, f.total_count, f.percentage
FROM freq f
JOIN samples  s   ON s.sample_id    = f.sample_id
JOIN subjects sub ON sub.subject_id = s.subject_id
WHERE sub.condition = :condition
  AND sub.treatment = :treatment
  AND s.sample_type = :sample_type
  AND sub.response IN ('yes', 'no')
  AND (:timepoint IS NULL OR s.time_from_treatment_start = :timepoint)
"""


def responder_frequencies(
    con: sqlite3.Connection,
    condition: str = "melanoma",
    treatment: str = "miraclib",
    sample_type: str = "PBMC",
    timepoint: int | None = None,
) -> pd.DataFrame:
    """Sample-level relative frequencies for the responder comparison cohort."""
    return pd.read_sql(
        _COHORT_SQL,
        con,
        params={"condition": condition, "treatment": treatment, "sample_type": sample_type, "timepoint": timepoint},
    )


def _mwu(yes: pd.Series, no: pd.Series) -> tuple[float, float, float]:
    res = stats.mannwhitneyu(yes, no, alternative="two-sided")
    rank_biserial = 2 * res.statistic / (len(yes) * len(no)) - 1  # +ve => responders higher
    return float(res.statistic), float(res.pvalue), float(rank_biserial)


def compare_responders(freq: pd.DataFrame, alpha: float = ALPHA) -> pd.DataFrame:
    """One row per population with medians, test statistics and significance flags."""
    rows = []
    for pop in POPULATIONS:
        g = freq[freq["population"] == pop]
        if g.empty:
            continue
        yes, no = g.loc[g.response == "yes", "percentage"], g.loc[g.response == "no", "percentage"]
        u, p, r = _mwu(yes, no)
        subj = g.groupby(["subject", "response"], as_index=False)["percentage"].mean()
        _, p_subj, _ = _mwu(subj.loc[subj.response == "yes", "percentage"], subj.loc[subj.response == "no", "percentage"])
        rows.append({
            "population": pop,
            "n_responder_samples": len(yes),
            "n_non_responder_samples": len(no),
            "median_responders": yes.median(),
            "median_non_responders": no.median(),
            "median_diff": yes.median() - no.median(),
            "mann_whitney_u": u,
            "p_value": p,
            "rank_biserial": r,
            "p_value_subject_level": p_subj,
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["q_value_fdr"] = stats.false_discovery_control(out["p_value"].to_numpy(), method="bh")
    out["significant"] = out["p_value"] < alpha
    out["significant_fdr"] = out["q_value_fdr"] < alpha
    out["robust_subject_level"] = out["significant"] & (out["p_value_subject_level"] < alpha)
    return out


def significance_statement(result: pd.DataFrame, alpha: float = ALPHA) -> str:
    """Plain-language conclusion for Barry."""
    sig = result[result["significant"]]
    if sig.empty:
        return f"No population differs significantly between responders and non-responders (all p >= {alpha})."
    parts = []
    for row in sig.itertuples():
        direction = "higher" if row.median_diff > 0 else "lower"
        fdr = "survives" if row.significant_fdr else "does not survive"
        subj = "holds" if row.robust_subject_level else "does not hold"
        parts.append(
            f"{row.population}: {direction} in responders (median {row.median_responders:.2f}% vs "
            f"{row.median_non_responders:.2f}%, Mann-Whitney p = {row.p_value:.4f}, rank-biserial r = "
            f"{row.rank_biserial:.3f}). It {fdr} Benjamini-Hochberg correction across "
            f"{len(result)} populations (q = {row.q_value_fdr:.4f}) and {subj} at subject level "
            f"(p = {row.p_value_subject_level:.4f})."
        )
    others = ", ".join(result.loc[~result["significant"], "population"])
    tail = f" No significant difference for: {others}." if others else ""
    return "Significant at p < 0.05 — " + " ".join(parts) + tail


def boxplot_png(freq: pd.DataFrame, path, result: pd.DataFrame | None = None) -> None:
    """Static boxplot (one panel per population) for the pipeline output."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if result is None:
        result = compare_responders(freq)
    pvals = result.set_index("population")["p_value"]
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4.5), sharey=False)
    for ax, pop in zip(axes, POPULATIONS):
        g = freq[freq["population"] == pop]
        data = [g.loc[g.response == "yes", "percentage"], g.loc[g.response == "no", "percentage"]]
        bp = ax.boxplot(data, tick_labels=["Responder", "Non-responder"], patch_artist=True, widths=0.55,
                        medianprops={"color": "#191919", "linewidth": 2},
                        flierprops={"marker": "o", "markersize": 3, "markeredgecolor": "#999999"})
        for patch, color in zip(bp["boxes"], [RESPONDER_COLORS["yes"], RESPONDER_COLORS["no"]]):
            patch.set_facecolor(color)
            patch.set_alpha(0.8)
        p = pvals.get(pop, float("nan"))
        ax.set_title(f"{pop}\nMann-Whitney p = {p:.3g}{' *' if p < ALPHA else ''}", fontsize=11)
        ax.set_ylabel("Relative frequency (%)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.set_axisbelow(True)
    fig.suptitle("Melanoma / miraclib / PBMC: responders vs non-responders  (* p < 0.05)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
