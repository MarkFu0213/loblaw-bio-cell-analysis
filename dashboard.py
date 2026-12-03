"""Interactive dashboard for the Loblaw Bio cell-count analysis (Parts 2-4).

Run with:  make dashboard   (or: streamlit run dashboard.py)
Reads the SQLite database produced by `make pipeline` / `python load_data.py`;
if the database is missing (e.g. a fresh hosted deployment) it is built from the CSV.
"""
from __future__ import annotations

from contextlib import closing

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

import load_data
from cellcount.config import CSV_PATH, DB_PATH, POPULATIONS, RESPONDER_COLORS, RESPONDER_LABELS
from cellcount.db import connect
from cellcount.stats import ALPHA, compare_responders, responder_frequencies
from cellcount.subsets import (avg_b_cell_melanoma_male_responders_t0, baseline_samples,
                               samples_per_project, subjects_by_response, subjects_by_sex)
from cellcount.summary import summary_table

st.set_page_config(page_title="Loblaw Bio – Cell Count Analysis", layout="wide")


# ---------------------------------------------------------------- data
@st.cache_data(show_spinner=False)
def load_summary(_mtime: float) -> pd.DataFrame:
    with closing(connect(DB_PATH)) as con:
        summary = summary_table(con)
        meta = pd.read_sql(
            """SELECT s.sample_id AS sample, s.subject_id AS subject, sub.project_id AS project,
                      sub.condition, sub.treatment, s.sample_type
               FROM samples s JOIN subjects sub USING (subject_id)""",
            con,
        )
    return summary.merge(meta, on="sample", how="left")


@st.cache_data(show_spinner=False)
def load_part3(_mtime: float, timepoint: int | None) -> tuple[pd.DataFrame, pd.DataFrame]:
    with closing(connect(DB_PATH)) as con:
        freq = responder_frequencies(con, timepoint=timepoint)
    return freq, compare_responders(freq)


@st.cache_data(show_spinner=False)
def load_part4(_mtime: float) -> dict:
    with closing(connect(DB_PATH)) as con:
        return {
            "baseline": baseline_samples(con),
            "project": samples_per_project(con),
            "response": subjects_by_response(con),
            "sex": subjects_by_sex(con),
            "avg_b": avg_b_cell_melanoma_male_responders_t0(con),
        }


def responder_boxplots(freq: pd.DataFrame, result: pd.DataFrame) -> go.Figure:
    pvals = result.set_index("population")["p_value"]
    titles = [f"{p} (p = {pvals[p]:.3g}){' *' if pvals[p] < ALPHA else ''}" for p in POPULATIONS]
    fig = make_subplots(rows=1, cols=len(POPULATIONS), subplot_titles=titles, horizontal_spacing=0.05)
    for i, pop in enumerate(POPULATIONS, start=1):
        g = freq[freq["population"] == pop]
        for resp in ("yes", "no"):
            d = g[g["response"] == resp]
            fig.add_trace(go.Box(
                y=d["percentage"], name=RESPONDER_LABELS[resp], legendgroup=resp, showlegend=(i == 1),
                marker=dict(color=RESPONDER_COLORS[resp], size=3), line=dict(width=1.5),
                boxpoints="outliers", customdata=d[["sample"]],
                hovertemplate="%{customdata[0]}<br>%{y:.2f}%<extra>" + RESPONDER_LABELS[resp] + "</extra>",
            ), row=1, col=i)
        fig.update_xaxes(showticklabels=False, row=1, col=i)
    fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
    fig.update_layout(template="plotly_white", height=450, margin=dict(t=60, b=10, l=10, r=10),
                      legend=dict(orientation="h", y=1.15, x=0))
    return fig


# ---------------------------------------------------------------- page
if not DB_PATH.exists():
    # Fresh environment (e.g. hosted deployment, where the .db is not committed):
    # build the database from the CSV exactly as `python load_data.py` would.
    if not CSV_PATH.exists():
        st.error(f"Neither `{DB_PATH.name}` nor `{CSV_PATH.name}` found. Run `make pipeline` first.")
        st.stop()
    with st.spinner("Building database from cell-count.csv ..."):
        load_data.load(CSV_PATH, DB_PATH)

mtime = DB_PATH.stat().st_mtime
summary = load_summary(mtime)
n_samples = summary["sample"].nunique()
n_subjects = summary["subject"].nunique()
n_projects = summary["project"].nunique()

st.title("Miraclib Trial – Immune Cell Analysis")
st.caption(f"Loblaw Bio · {n_samples:,} samples from {n_subjects:,} subjects across {n_projects} projects · "
           f"data from `{CSV_PATH.name}`, stored in SQLite (`{DB_PATH.name}`)")

tab2, tab3, tab4 = st.tabs(["Part 2: Cell frequencies", "Part 3: Responders vs non-responders",
                            "Part 4: Baseline subset"])

# ---------------------------------------------------------------- Part 2
with tab2:
    st.subheader("Relative frequency of each cell population in each sample")
    st.write("For each sample, `total_count` is the sum of all five populations, and `percentage` is "
             "that population's count divided by `total_count`.")

    f1, f2, f3, f4, f5 = st.columns(5)
    projects = f1.multiselect("Project", sorted(summary["project"].unique()))
    conditions = f2.multiselect("Condition", sorted(summary["condition"].unique()))
    treatments = f3.multiselect("Treatment", sorted(summary["treatment"].unique()))
    stypes = f4.multiselect("Sample type", sorted(summary["sample_type"].unique()))
    pops = f5.multiselect("Population", POPULATIONS)
    sample_q = st.text_input("Search by sample id", placeholder="e.g. sample00001")

    view = summary
    for col, sel in [("project", projects), ("condition", conditions), ("treatment", treatments),
                     ("sample_type", stypes), ("population", pops)]:
        if sel:
            view = view[view[col].isin(sel)]
    if sample_q:
        view = view[view["sample"].str.contains(sample_q.strip(), regex=False)]

    table = view[["sample", "total_count", "population", "count", "percentage"]]
    st.caption(f"{table['sample'].nunique():,} samples · {len(table):,} rows")
    st.dataframe(table, hide_index=True, use_container_width=True, height=420,
                 column_config={"percentage": st.column_config.NumberColumn(format="%.2f")})
    st.download_button("Download as CSV", table.to_csv(index=False), "summary_table.csv", "text/csv")

# ---------------------------------------------------------------- Part 3
with tab3:
    st.subheader("Responders vs non-responders")
    st.write("Melanoma patients treated with miraclib, PBMC samples only. Each population's relative "
             "frequency is compared between patients who responded and those who did not.")

    tp_label = st.radio("Time from treatment start", ["All time points", "Day 0", "Day 7", "Day 14"],
                        horizontal=True)
    timepoint = None if tp_label.startswith("All") else int(tp_label.split()[1])
    freq, result = load_part3(mtime, timepoint)

    n_yes = freq.loc[freq.response == "yes", "subject"].nunique()
    n_no = freq.loc[freq.response == "no", "subject"].nunique()
    st.caption(f"{freq['sample'].nunique():,} samples · {n_yes} responders · {n_no} non-responders")

    st.plotly_chart(responder_boxplots(freq, result), use_container_width=True)

    st.markdown("#### Result")
    sig = result[result["significant"]]
    lines = []
    for r in sig.itertuples():
        direction = "higher" if r.median_diff > 0 else "lower"
        lines.append(
            f"- **{r.population}** differs significantly (Mann-Whitney p = {r.p_value:.4f}). It is {direction} "
            f"in responders: median {r.median_responders:.2f}% vs {r.median_non_responders:.2f}%."
        )
        lines.append(
            f"- With one value per patient instead of one per sample, p = {r.p_value_subject_level:.4f} "
            f"({'still significant' if r.robust_subject_level else 'no longer significant'})."
        )
        lines.append(
            f"- After correcting for testing {len(result)} populations (Benjamini-Hochberg), "
            f"q = {r.q_value_fdr:.4f} "
            f"({'still significant' if r.significant_fdr else 'just above the 0.05 cut-off'})."
        )
    if sig.empty:
        lines.append("- No population differs significantly between responders and non-responders (all p ≥ 0.05).")
    else:
        others = ", ".join(result.loc[~result["significant"], "population"])
        if others:
            lines.append(f"- No significant difference for {others}.")
    st.markdown("\n".join(lines))
    if not sig.empty and not sig["significant_fdr"].all():
        st.info("The difference is small and does not survive the correction for testing five populations, "
                "so it is a candidate marker of response worth confirming in more patients, not a proven predictor.")

    st.markdown("#### Statistics by population")
    st.dataframe(
        result[["population", "median_responders", "median_non_responders", "p_value", "q_value_fdr",
                "p_value_subject_level", "significant"]],
        hide_index=True, use_container_width=True,
        column_config={
            "population": "Population",
            "median_responders": st.column_config.NumberColumn("Median % (responders)", format="%.2f"),
            "median_non_responders": st.column_config.NumberColumn("Median % (non-responders)", format="%.2f"),
            "p_value": st.column_config.NumberColumn("p-value", format="%.4f"),
            "q_value_fdr": st.column_config.NumberColumn("q-value (FDR)", format="%.4f"),
            "p_value_subject_level": st.column_config.NumberColumn("p-value (per patient)", format="%.4f"),
            "significant": st.column_config.CheckboxColumn("p < 0.05"),
        },
    )
    with st.expander("How this was tested"):
        st.markdown(
            "- **Test:** two-sided Mann-Whitney U on each sample's relative frequency. It doesn't assume "
            "the percentages are normally distributed.\n"
            "- **Multiple testing:** five populations are tested, so p-values are also adjusted with "
            "Benjamini-Hochberg (q-value).\n"
            "- **Repeated samples:** each patient gave up to three samples, so the test is repeated using "
            "one average value per patient.\n"
            "- Healthy and untreated samples have no response value and are excluded."
        )

# ---------------------------------------------------------------- Part 4
with tab4:
    p4 = load_part4(mtime)
    base = p4["baseline"]
    st.subheader("Melanoma PBMC samples at baseline from miraclib-treated patients")
    st.write(f"Baseline means `time_from_treatment_start = 0`. This subset has **{len(base)} samples** "
             f"from **{base['subject'].nunique()} subjects**.")

    c1, c2, c3 = st.columns(3)
    with c1:
        st.markdown("**Samples per project**")
        st.dataframe(p4["project"].rename(columns={"project": "Project", "n_samples": "Samples"}),
                     hide_index=True, use_container_width=True)
    with c2:
        st.markdown("**Subjects by response**")
        st.dataframe(p4["response"].rename(columns={"response": "Response", "n_subjects": "Subjects"}),
                     hide_index=True, use_container_width=True)
    with c3:
        st.markdown("**Subjects by sex**")
        st.dataframe(p4["sex"].rename(columns={"sex": "Sex", "n_subjects": "Subjects"}),
                     hide_index=True, use_container_width=True)

    st.divider()
    st.markdown("**Melanoma males who responded, at time 0 (all sample types and treatments)**")
    st.metric("Average B cell count", f"{p4['avg_b']:.2f}")

    with st.expander(f"Show all {len(base)} baseline samples"):
        st.dataframe(base, hide_index=True, use_container_width=True)
        st.download_button("Download as CSV", base.to_csv(index=False), "baseline_samples.csv", "text/csv")
