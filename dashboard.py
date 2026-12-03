"""Interactive dashboard for the Loblaw Bio cell-count analysis (Parts 2-4).

Run with:  make dashboard   (or: streamlit run dashboard.py)
Reads the SQLite database produced by `make pipeline` / `python load_data.py`.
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
from cellcount.stats import ALPHA, compare_responders, responder_frequencies, significance_statement
from cellcount.subsets import (avg_b_cell_melanoma_male_responders_t0, baseline_samples,
                               samples_per_project, subjects_by_response, subjects_by_sex)
from cellcount.summary import summary_table

st.set_page_config(page_title="Loblaw Bio · Immune Cell Dashboard", layout="wide")


# ---------------------------------------------------------------- data access
def _db_mtime() -> float:
    return DB_PATH.stat().st_mtime if DB_PATH.exists() else 0.0


@st.cache_data(show_spinner=False)
def load_summary(_mtime: float) -> pd.DataFrame:
    with closing(connect(DB_PATH)) as con:
        summary = summary_table(con)
        meta = pd.read_sql(
            """SELECT s.sample_id AS sample, sub.project_id AS project, sub.condition, sub.treatment,
                      sub.response, sub.sex, s.sample_type, s.time_from_treatment_start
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


# ---------------------------------------------------------------- charts
def responder_boxplots(freq: pd.DataFrame, result: pd.DataFrame) -> go.Figure:
    pvals = result.set_index("population")["p_value"]
    titles = [f"{p}<br><sub>p = {pvals[p]:.3g}{' *' if pvals[p] < ALPHA else ''}</sub>" for p in POPULATIONS]
    fig = make_subplots(rows=1, cols=len(POPULATIONS), subplot_titles=titles, horizontal_spacing=0.05)
    for i, pop in enumerate(POPULATIONS, start=1):
        g = freq[freq["population"] == pop]
        for resp in ("yes", "no"):
            d = g[g["response"] == resp]
            fig.add_trace(
                go.Box(
                    y=d["percentage"], name=RESPONDER_LABELS[resp], legendgroup=resp, showlegend=(i == 1),
                    marker=dict(color=RESPONDER_COLORS[resp], size=3), line=dict(width=1.5),
                    boxpoints="outliers", customdata=d[["sample"]],
                    hovertemplate="%{customdata[0]}<br>%{y:.2f}%<extra>" + RESPONDER_LABELS[resp] + "</extra>",
                ),
                row=1, col=i,
            )
        fig.update_xaxes(showticklabels=False, row=1, col=i)
    fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
    fig.update_yaxes(gridcolor="rgba(128,128,128,0.2)")
    fig.update_layout(height=460, margin=dict(t=80, b=20, l=10, r=10), boxgroupgap=0.25,
                      legend=dict(orientation="h", y=1.18, x=0))
    return fig


def count_bar(df: pd.DataFrame, x: str, y: str, color: str = "#257de0") -> go.Figure:
    fig = go.Figure(go.Bar(x=df[x], y=df[y], text=df[y], textposition="outside", marker_color=color,
                           hovertemplate="%{x}: %{y}<extra></extra>"))
    fig.update_layout(height=280, margin=dict(t=20, b=10, l=10, r=10),
                      yaxis=dict(gridcolor="rgba(128,128,128,0.2)", range=[0, df[y].max() * 1.2]))
    return fig


# ---------------------------------------------------------------- page
st.title("Loblaw Bio — Immune Cell Population Dashboard")

if not DB_PATH.exists():
    # Fresh environment (e.g. a hosted deployment, where the .db is not committed):
    # build the database from the CSV exactly as `python load_data.py` would.
    if not CSV_PATH.exists():
        st.error(f"Neither `{DB_PATH.name}` nor `{CSV_PATH.name}` found. Run `make pipeline` first.")
        st.stop()
    with st.spinner("Building database from cell-count.csv ..."):
        load_data.load(CSV_PATH, DB_PATH)

mtime = _db_mtime()
summary = load_summary(mtime)

k1, k2, k3, k4 = st.columns(4)
k1.metric("Samples", f"{summary['sample'].nunique():,}")
k2.metric("Projects", summary["project"].nunique())
k3.metric("Cell populations", summary["population"].nunique())
k4.metric("Total cells counted", f"{int(summary['count'].sum()):,}")

tab2, tab3, tab4 = st.tabs(["Part 2 · Data overview", "Part 3 · Responder analysis", "Part 4 · Subset analysis"])

# ---------------------------------------------------------------- Part 2
with tab2:
    st.subheader("Relative frequency of each cell population in each sample")
    st.caption("total_count = sum of the five populations in the sample; percentage = count / total_count × 100.")

    f1, f2, f3, f4, f5 = st.columns(5)
    projects = f1.multiselect("Project", sorted(summary["project"].unique()))
    conditions = f2.multiselect("Condition", sorted(summary["condition"].unique()))
    treatments = f3.multiselect("Treatment", sorted(summary["treatment"].unique()))
    stypes = f4.multiselect("Sample type", sorted(summary["sample_type"].unique()))
    pops = f5.multiselect("Population", POPULATIONS)
    sample_q = st.text_input("Sample id contains", placeholder="e.g. sample00001")

    view = summary
    for col, sel in [("project", projects), ("condition", conditions), ("treatment", treatments),
                     ("sample_type", stypes), ("population", pops)]:
        if sel:
            view = view[view[col].isin(sel)]
    if sample_q:
        view = view[view["sample"].str.contains(sample_q.strip(), regex=False)]

    table = view[["sample", "total_count", "population", "count", "percentage"]]
    st.write(f"**{table['sample'].nunique():,} samples · {len(table):,} rows**")
    st.dataframe(table, hide_index=True, use_container_width=True, height=380,
                 column_config={"percentage": st.column_config.NumberColumn(format="%.2f")})
    st.download_button("Download table (CSV)", table.to_csv(index=False), "summary_table.csv", "text/csv")

    if not view.empty:
        st.markdown("**Distribution of relative frequency across the filtered samples**")
        fig = go.Figure()
        for pop in [p for p in POPULATIONS if p in set(view["population"])]:
            fig.add_trace(go.Box(y=view.loc[view["population"] == pop, "percentage"], name=pop,
                                 marker=dict(color="#257de0", size=2), line=dict(width=1.5), boxpoints=False))
        fig.update_layout(height=340, showlegend=False, margin=dict(t=10, b=10, l=10, r=10),
                          yaxis=dict(title="Relative frequency (%)", gridcolor="rgba(128,128,128,0.2)"))
        st.plotly_chart(fig, use_container_width=True)

# ---------------------------------------------------------------- Part 3
with tab3:
    st.subheader("Melanoma · miraclib · PBMC — responders vs non-responders")
    tp_label = st.radio("Time from treatment start", ["All time points", "Day 0", "Day 7", "Day 14"],
                        horizontal=True)
    timepoint = None if tp_label.startswith("All") else int(tp_label.split()[1])
    freq, result = load_part3(mtime, timepoint)

    n_yes = freq.loc[freq.response == "yes", "subject"].nunique()
    n_no = freq.loc[freq.response == "no", "subject"].nunique()
    st.caption(f"{freq['sample'].nunique():,} samples from {n_yes} responders and {n_no} non-responders.")

    st.plotly_chart(responder_boxplots(freq, result), use_container_width=True)

    sig = result[result["significant"]]
    if sig.empty:
        st.info(significance_statement(result))
    else:
        st.success(significance_statement(result))

    st.markdown("**Statistics per population**")
    show = result[["population", "median_responders", "median_non_responders", "median_diff", "p_value",
                   "q_value_fdr", "rank_biserial", "p_value_subject_level", "significant", "significant_fdr"]]
    st.dataframe(
        show, hide_index=True, use_container_width=True,
        column_config={
            "median_responders": st.column_config.NumberColumn("Median % (resp.)", format="%.2f"),
            "median_non_responders": st.column_config.NumberColumn("Median % (non-resp.)", format="%.2f"),
            "median_diff": st.column_config.NumberColumn("Δ median (pp)", format="%+.2f"),
            "p_value": st.column_config.NumberColumn("p (Mann-Whitney)", format="%.4f"),
            "q_value_fdr": st.column_config.NumberColumn("q (BH-FDR)", format="%.4f"),
            "rank_biserial": st.column_config.NumberColumn("Effect r", format="%+.3f"),
            "p_value_subject_level": st.column_config.NumberColumn("p (subject-level)", format="%.4f"),
            "significant": st.column_config.CheckboxColumn("p < 0.05"),
            "significant_fdr": st.column_config.CheckboxColumn("q < 0.05"),
        },
    )
    with st.expander("Methods"):
        st.markdown(
            "- **Test:** two-sided Mann-Whitney U on sample-level relative frequencies (non-parametric; "
            "percentages are bounded and not assumed normal).\n"
            "- **Multiple testing:** Benjamini-Hochberg FDR across the five populations (q).\n"
            "- **Effect size:** rank-biserial r (positive = higher in responders) and difference in medians "
            "in percentage points.\n"
            "- **Repeated measures check:** subjects contribute up to three samples, so the test is repeated "
            "on one value per subject (mean across their samples) — `p (subject-level)`.\n"
            "- Healthy / untreated samples have no response value and are excluded."
        )

# ---------------------------------------------------------------- Part 4
with tab4:
    p4 = load_part4(mtime)
    st.subheader("Melanoma PBMC samples at baseline (day 0) from miraclib-treated patients")
    st.caption(f"{len(p4['baseline'])} samples from {p4['baseline']['subject'].nunique()} subjects.")

    c1, c2, c3 = st.columns(3)
    with c1:
        st.markdown("**Samples per project**")
        st.plotly_chart(count_bar(p4["project"], "project", "n_samples"), use_container_width=True)
        st.dataframe(p4["project"], hide_index=True, use_container_width=True)
    with c2:
        st.markdown("**Subjects by response**")
        resp = p4["response"]
        colors = [RESPONDER_COLORS["yes"] if r == "responder" else RESPONDER_COLORS["no"] for r in resp["response"]]
        st.plotly_chart(count_bar(resp, "response", "n_subjects", colors), use_container_width=True)
        st.dataframe(resp, hide_index=True, use_container_width=True)
    with c3:
        st.markdown("**Subjects by sex**")
        st.plotly_chart(count_bar(p4["sex"], "sex", "n_subjects"), use_container_width=True)
        st.dataframe(p4["sex"], hide_index=True, use_container_width=True)

    st.divider()
    st.markdown("**Melanoma males, responders, time = 0 (all sample types and treatments)**")
    st.metric("Average B cell count", f"{p4['avg_b']:.2f}")

    with st.expander("Baseline samples (full list)"):
        st.dataframe(p4["baseline"], hide_index=True, use_container_width=True)
        st.download_button("Download (CSV)", p4["baseline"].to_csv(index=False), "baseline_samples.csv", "text/csv")
