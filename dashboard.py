"""Interactive dashboard for the Loblaw Bio cell-count analysis (Parts 2-4).

Run with:  make dashboard   (or: streamlit run dashboard.py)
Reads the SQLite database produced by `make pipeline` / `python load_data.py`;
if the database is missing (e.g. a fresh hosted deployment) it is built from the CSV.
Theme (fonts, colours) lives in .streamlit/config.toml.
"""
from __future__ import annotations

import html
from contextlib import closing
from datetime import date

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

st.set_page_config(page_title="Miraclib Immune Profiling · Loblaw Bio", page_icon="🧬", layout="wide")

# ---------------------------------------------------------------- design tokens
ACCENT = "#0f6e6e"
INK, INK_2, RULE, GRID = "#15262b", "#5a6b70", "#dde3df", "#e9edea"
POP_LABELS = {"b_cell": "B cells", "cd8_t_cell": "CD8⁺ T cells", "cd4_t_cell": "CD4⁺ T cells",
              "nk_cell": "NK cells", "monocyte": "Monocytes"}
FILL = {"yes": "rgba(37,125,224,0.22)", "no": "rgba(244,114,48,0.22)"}

CSS = """
<style>
:root{
  --ink:#15262b; --ink-2:#5a6b70; --ink-3:#8a989c; --paper:#f6f7f4; --card:#ffffff; --rule:#dde3df;
  --accent:#0f6e6e; --accent-soft:#e2efec; --amber:#9a5f07; --amber-soft:#fbf0dc;
  --mono:'IBM Plex Mono', ui-monospace, monospace; --serif:'Source Serif 4', Georgia, serif;
}
.block-container{padding-top:3.75rem; padding-bottom:3rem; max-width:1380px}
@keyframes rise{from{opacity:0; transform:translateY(6px)} to{opacity:1; transform:none}}
.masthead{position:relative; border-bottom:1px solid var(--rule); padding-bottom:1.15rem; margin-bottom:1.3rem; animation:rise .5s ease both}
.masthead::after{content:""; position:absolute; left:0; bottom:-1px; width:112px; height:3px; background:var(--accent)}
.eyebrow{font-family:var(--mono); font-size:.72rem; letter-spacing:.16em; text-transform:uppercase; color:var(--accent); font-weight:500}
.masthead h1{font-family:var(--serif); font-weight:600; font-size:2.4rem; line-height:1.12; color:var(--ink); margin:.4rem 0 .55rem; padding:0}
.masthead .lede{color:var(--ink-2); max-width:70ch; font-size:.98rem; margin:0 0 .85rem; line-height:1.55}
.meta{display:flex; flex-wrap:wrap; gap:.35rem 1.5rem; font-family:var(--mono); font-size:.74rem; color:var(--ink-3)}
.meta b{color:var(--ink-2); font-weight:500}
.kpis{display:grid; grid-template-columns:repeat(5,minmax(0,1fr)); gap:.75rem; margin:0 0 1.5rem}
.kpi{background:var(--card); border:1px solid var(--rule); border-radius:6px; padding:.85rem 1rem .8rem; animation:rise .5s ease both}
.kpi:nth-child(2){animation-delay:.05s} .kpi:nth-child(3){animation-delay:.1s} .kpi:nth-child(4){animation-delay:.15s} .kpi:nth-child(5){animation-delay:.2s}
.kpi .label{font-size:.68rem; letter-spacing:.11em; text-transform:uppercase; color:var(--ink-3); font-weight:600}
.kpi .value{font-family:var(--mono); font-size:1.65rem; color:var(--ink); margin-top:.15rem; font-weight:500; letter-spacing:-.01em}
.kpi .sub{font-size:.74rem; color:var(--ink-2); margin-top:.05rem}
@media (max-width:900px){.kpis{grid-template-columns:repeat(2,minmax(0,1fr))} .masthead h1{font-size:1.8rem}}
.stTabs [data-baseweb="tab-list"]{gap:1.75rem; border-bottom:1px solid var(--rule)}
.stTabs [data-baseweb="tab"]{padding:.55rem 0; font-weight:500}
.section-head{margin:.9rem 0 1.1rem}
.kicker{font-family:var(--mono); font-size:.7rem; letter-spacing:.14em; text-transform:uppercase; color:var(--accent); font-weight:500}
.section-head h2{font-family:var(--serif); font-size:1.6rem; font-weight:600; margin:.2rem 0 .35rem; padding:0; color:var(--ink)}
.section-head p{color:var(--ink-2); margin:0; max-width:80ch; font-size:.92rem; line-height:1.55}
.chips{display:flex; gap:.4rem; flex-wrap:wrap; margin-top:.7rem}
.chip{font-family:var(--mono); font-size:.72rem; padding:.2rem .6rem; border-radius:999px; background:var(--accent-soft); color:var(--accent)}
.figcap{font-size:.82rem; color:var(--ink-2); margin:1.1rem 0 .35rem; border-left:2px solid var(--accent); padding-left:.65rem; line-height:1.45}
.figcap b{font-family:var(--mono); color:var(--ink); font-weight:500; margin-right:.45rem; font-size:.74rem; letter-spacing:.06em; text-transform:uppercase}
.cohort{display:flex; gap:2rem; flex-wrap:wrap; margin:.2rem 0 .7rem; font-size:.85rem; color:var(--ink-2)}
.cohort strong{font-family:var(--mono); color:var(--ink); font-weight:500; font-size:1.05rem; margin-right:.3rem}
.swatch{display:inline-block; width:.7rem; height:.7rem; border-radius:2px; margin-right:.4rem; vertical-align:-1px}
.finding{background:var(--card); border:1px solid var(--rule); border-left:4px solid var(--accent); border-radius:6px; padding:1.05rem 1.3rem 1rem; margin:.3rem 0 .4rem}
.finding.neutral{border-left-color:var(--ink-3)}
.finding h3{font-family:var(--serif); font-size:1.3rem; font-weight:600; margin:.25rem 0 .6rem; padding:0; color:var(--ink)}
.finding p{color:var(--ink-2); font-size:.86rem; margin:.55rem 0 0; line-height:1.55}
.finding p.interp{color:var(--ink); font-weight:500; font-size:.9rem}
.stat{display:inline-flex; gap:.4rem; align-items:baseline; font-family:var(--mono); font-size:.77rem; padding:.22rem .6rem; border-radius:4px; background:var(--paper); border:1px solid var(--rule); margin:0 .35rem .4rem 0; color:var(--ink)}
.stat span{color:var(--ink-3)}
.stat.pass{background:var(--accent-soft); border-color:transparent; color:var(--accent)} .stat.pass span{color:var(--accent); opacity:.75}
.stat.caution{background:var(--amber-soft); border-color:transparent; color:var(--amber)} .stat.caution span{color:var(--amber); opacity:.8}
.countcard{background:var(--card); border:1px solid var(--rule); border-radius:6px; padding:1rem 1.15rem .85rem}
.countcard h4{font-family:inherit; font-size:.7rem; letter-spacing:.11em; text-transform:uppercase; color:var(--ink-3); font-weight:600; margin:0 0 .75rem; padding:0}
.crow{display:grid; grid-template-columns:1fr auto 3.4rem; align-items:baseline; column-gap:.75rem; row-gap:.3rem; margin:.15rem 0 .7rem; font-size:.88rem; color:var(--ink)}
.crow .bar{grid-column:1/-1; order:4; height:6px; background:#eef1ef; border-radius:3px; overflow:hidden}
.section-head code, .figcap code{color:var(--accent); background:var(--accent-soft); font-size:.8em}
.crow .bar i{display:block; height:100%; border-radius:4px}
.crow .n{font-family:var(--mono); text-align:right; font-weight:500}
.crow .pct{font-family:var(--mono); text-align:right; color:var(--ink-3); font-size:.76rem}
.countcard .total{border-top:1px solid var(--rule); margin-top:.75rem; padding-top:.55rem; font-family:var(--mono); font-size:.74rem; color:var(--ink-3); display:flex; justify-content:space-between}
.answer{display:grid; grid-template-columns:minmax(0,1fr) auto; gap:1.5rem; align-items:center; background:var(--ink); border-radius:6px; padding:1.35rem 1.7rem; margin:1.4rem 0 1rem}
.answer .kicker{color:#86cbc1}
.answer h3{font-family:var(--serif); color:#fff; font-size:1.2rem; font-weight:600; margin:.25rem 0 .3rem; padding:0}
.answer p{color:#b9c6c9; margin:0; font-size:.86rem; line-height:1.5}
.answer .num{font-family:var(--mono); color:#fff; font-size:2.7rem; font-weight:500; letter-spacing:-.02em; text-align:right; line-height:1}
.answer .unit{display:block; font-size:.7rem; letter-spacing:.12em; text-transform:uppercase; color:#86cbc1; margin-top:.45rem}
.side h3{font-family:var(--serif); font-size:1.15rem; margin:0 0 .4rem; padding:0; color:var(--ink)}
.side dl{margin:0; font-size:.82rem}
.side dt{font-size:.66rem; letter-spacing:.11em; text-transform:uppercase; color:var(--ink-3); font-weight:600; margin-top:.75rem}
.side dd{margin:.1rem 0 0; color:var(--ink); font-family:var(--mono); font-size:.78rem}
.side .legend{margin-top:.3rem; font-size:.82rem; color:var(--ink)}
.side .note{margin-top:1.1rem; padding-top:.8rem; border-top:1px solid var(--rule); color:var(--ink-2); font-size:.78rem; line-height:1.5}
.footer{margin-top:2.6rem; padding-top:.8rem; border-top:1px solid var(--rule); font-family:var(--mono); font-size:.72rem; color:var(--ink-3); display:flex; flex-wrap:wrap; gap:.5rem; justify-content:space-between}
</style>
"""


def html_block(markup: str) -> None:
    st.markdown(markup, unsafe_allow_html=True)


def esc(x) -> str:
    return html.escape(str(x))


def section(kicker: str, title: str, desc: str, chips: list[str] | None = None) -> None:
    chip_html = "".join(f'<span class="chip">{esc(c)}</span>' for c in chips or [])
    chips_block = f'<div class="chips">{chip_html}</div>' if chip_html else ""
    html_block(f'<div class="section-head"><div class="kicker">{esc(kicker)}</div><h2>{esc(title)}</h2>'
               f'<p>{desc}</p>{chips_block}</div>')


def figcap(label: str, text: str) -> None:
    html_block(f'<div class="figcap"><b>{esc(label)}</b>{text}</div>')


def style_fig(fig: go.Figure, height: int) -> go.Figure:
    fig.update_layout(
        height=height, template="plotly_white", paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family="IBM Plex Sans, sans-serif", size=12, color=INK_2),
        hoverlabel=dict(bgcolor="white", bordercolor=RULE, font=dict(family="IBM Plex Mono, monospace", size=12, color=INK)),
    )
    fig.update_xaxes(showgrid=False, linecolor=RULE, ticks="", tickfont=dict(color=INK))
    fig.update_yaxes(gridcolor=GRID, zeroline=False, linecolor=RULE, ticks="", title_font=dict(size=12, color=INK_2))
    return fig


def compact(n: float) -> str:
    for div, suffix in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if n >= div:
            return f"{n / div:.2f}{suffix}"
    return f"{n:,.0f}"


# ---------------------------------------------------------------- data access
@st.cache_data(show_spinner=False)
def load_summary(_mtime: float) -> pd.DataFrame:
    with closing(connect(DB_PATH)) as con:
        summary = summary_table(con)
        meta = pd.read_sql(
            """SELECT s.sample_id AS sample, s.subject_id AS subject, sub.project_id AS project, sub.condition,
                      sub.treatment, sub.response, sub.sex, s.sample_type, s.time_from_treatment_start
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


# ---------------------------------------------------------------- charts & components
def responder_boxplots(freq: pd.DataFrame, result: pd.DataFrame) -> go.Figure:
    res = result.set_index("population")
    titles = []
    for p in POPULATIONS:
        pv = res.loc[p, "p_value"]
        star = " ✱" if pv < ALPHA else ""
        titles.append(f"<b>{POP_LABELS[p]}</b>{star}<br><span style='font-size:11px'>p = {pv:.3g}</span>")
    fig = make_subplots(rows=1, cols=len(POPULATIONS), subplot_titles=titles, horizontal_spacing=0.045)
    for i, pop in enumerate(POPULATIONS, start=1):
        g = freq[freq["population"] == pop]
        for resp in ("yes", "no"):
            d = g[g["response"] == resp]
            fig.add_trace(go.Box(
                y=d["percentage"], name=RESPONDER_LABELS[resp], legendgroup=resp, showlegend=(i == 1),
                fillcolor=FILL[resp], line=dict(color=RESPONDER_COLORS[resp], width=1.6),
                marker=dict(color=RESPONDER_COLORS[resp], size=3, opacity=0.55), boxpoints="outliers",
                customdata=d[["sample"]], width=0.62,
                hovertemplate="<b>%{customdata[0]}</b><br>%{y:.2f}%<extra>" + RESPONDER_LABELS[resp] + "</extra>",
            ), row=1, col=i)
        fig.update_xaxes(showticklabels=False, row=1, col=i)
    for ann, pop in zip(fig.layout.annotations, POPULATIONS):
        sig = res.loc[pop, "p_value"] < ALPHA
        ann.font = dict(family="IBM Plex Sans, sans-serif", size=13, color=ACCENT if sig else INK)
    fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
    style_fig(fig, 470)
    fig.update_layout(margin=dict(t=92, b=10, l=10, r=10), boxgroupgap=0.22,
                      legend=dict(orientation="h", y=1.25, x=1, xanchor="right", font=dict(color=INK)))
    return fig


def distribution_fig(view: pd.DataFrame) -> go.Figure:
    fig = go.Figure()
    for pop in [p for p in POPULATIONS if p in set(view["population"])]:
        fig.add_trace(go.Box(
            y=view.loc[view["population"] == pop, "percentage"], name=POP_LABELS[pop], boxpoints=False,
            fillcolor="rgba(15,110,110,0.16)", line=dict(color=ACCENT, width=1.6), width=0.5,
            hovertemplate="%{y:.2f}%<extra>" + POP_LABELS[pop] + "</extra>",
        ))
    style_fig(fig, 340)
    fig.update_layout(showlegend=False, margin=dict(t=10, b=10, l=10, r=10), yaxis_title="Relative frequency (%)")
    return fig


def count_card(title: str, rows: list[tuple[str, int, str]], total_label: str) -> str:
    total = sum(n for _, n, _ in rows) or 1
    body = "".join(
        f'<div class="crow"><span>{esc(label)}</span><span class="n">{n}</span>'
        f'<span class="pct">{n / total * 100:.1f}%</span><div class="bar"><i style="width:{n / total * 100:.1f}%;'
        f'background:{color}"></i></div></div>'
        for label, n, color in rows
    )
    return (f'<div class="countcard"><h4>{esc(title)}</h4>{body}<div class="total"><span>{esc(total_label)}</span>'
            f'<span>{total}</span></div></div>')


def finding_card(result: pd.DataFrame) -> str:
    statement = esc(significance_statement(result))
    sig = result[result["significant"]].sort_values("p_value")
    if sig.empty:
        return (f'<div class="finding neutral"><div class="kicker">Key finding</div>'
                f'<h3>No population differs significantly between responders and non-responders</h3>'
                f'<p>{statement}</p></div>')
    top = sig.iloc[0]
    direction = "higher" if top.median_diff > 0 else "lower"
    badges = [
        ("pass", "Mann-Whitney p", f"{top.p_value:.4f}"),
        ("pass" if top.significant_fdr else "caution", "BH-FDR q", f"{top.q_value_fdr:.4f}"),
        ("pass" if top.robust_subject_level else "caution", "subject-level p", f"{top.p_value_subject_level:.4f}"),
        ("", "Δ median", f"{top.median_diff:+.2f} pp"),
        ("", "rank-biserial r", f"{top.rank_biserial:+.3f}"),
    ]
    badge_html = "".join(f'<span class="stat {cls}"><span>{esc(k)}</span>{esc(v)}</span>' for cls, k, v in badges)
    if top.significant_fdr:
        interp = "The difference survives correction for testing five populations."
    else:
        interp = ("Treat as a candidate biomarker: the effect is small and does not survive correction for "
                  "testing five populations, so it should be validated in an independent cohort.")
    return (f'<div class="finding"><div class="kicker">Key finding</div>'
            f'<h3>{esc(POP_LABELS[top.population])} are {direction} in responders '
            f'({top.median_responders:.2f}% vs {top.median_non_responders:.2f}%)</h3>{badge_html}'
            f'<p class="interp">{esc(interp)}</p><p>{statement}</p></div>')


# ---------------------------------------------------------------- page
html_block(CSS)

if not DB_PATH.exists():
    # Fresh environment (e.g. a hosted deployment, where the .db is not committed):
    # build the database from the CSV exactly as `python load_data.py` would.
    if not CSV_PATH.exists():
        st.error(f"Neither `{DB_PATH.name}` nor `{CSV_PATH.name}` found. Run `make pipeline` first.")
        st.stop()
    with st.spinner("Building database from cell-count.csv ..."):
        load_data.load(CSV_PATH, DB_PATH)

mtime = DB_PATH.stat().st_mtime
summary = load_summary(mtime)
samples_meta = summary.drop_duplicates("sample")
today = date.today().isoformat()

html_block(f"""
<div class="masthead">
  <div class="eyebrow">Loblaw Bio · Translational Immunology · Clinical Trial Readout</div>
  <h1>Miraclib Immune Cell Profiling</h1>
  <p class="lede">How immune cell populations in patient samples relate to miraclib treatment, and whether any
  population distinguishes responders from non-responders.</p>
  <div class="meta"><span><b>Source</b> {esc(CSV_PATH.name)}</span><span><b>Store</b> {esc(DB_PATH.name)} · SQLite</span>
  <span><b>Method</b> Mann-Whitney U · BH-FDR</span><span><b>Generated</b> {today}</span></div>
</div>
""")

kpis = [
    ("Samples", f"{samples_meta['sample'].nunique():,}", f"{samples_meta['sample_type'].nunique()} sample types"),
    ("Subjects", f"{samples_meta['subject'].nunique():,}", f"{samples_meta['condition'].nunique()} indications"),
    ("Projects", f"{samples_meta['project'].nunique()}", ", ".join(sorted(samples_meta["project"].unique()))),
    ("Populations", f"{summary['population'].nunique()}", "B · CD4 · CD8 · NK · Mono"),
    ("Cells counted", compact(summary["count"].sum()), "across all samples"),
]
html_block('<div class="kpis">' + "".join(
    f'<div class="kpi"><div class="label">{esc(l)}</div><div class="value">{esc(v)}</div><div class="sub">{esc(s)}</div></div>'
    for l, v, s in kpis) + "</div>")


def _vals(col: str) -> str:
    return " · ".join(str(v) for v in sorted(samples_meta[col].dropna().unique()))


with st.sidebar:
    html_block(f"""
<div class="side">
  <h3>Study overview</h3>
  <dl>
    <dt>Indications</dt><dd>{esc(_vals('condition'))}</dd>
    <dt>Treatments</dt><dd>{esc(_vals('treatment'))}</dd>
    <dt>Sample types</dt><dd>{esc(_vals('sample_type'))}</dd>
    <dt>Time points (days)</dt><dd>{esc(_vals('time_from_treatment_start'))}</dd>
    <dt>Response groups</dt>
  </dl>
  <div class="legend"><span class="swatch" style="background:{RESPONDER_COLORS['yes']}"></span>Responder</div>
  <div class="legend"><span class="swatch" style="background:{RESPONDER_COLORS['no']}"></span>Non-responder</div>
  <div class="note">Data are loaded from <code>{esc(CSV_PATH.name)}</code> into a normalised SQLite schema
  (projects → subjects → samples → cell counts). Every figure on this page is queried from that database.</div>
</div>""")

tab2, tab3, tab4 = st.tabs(["Part 2 · Frequency overview", "Part 3 · Responder analysis", "Part 4 · Cohort subsets"])

# ---------------------------------------------------------------- Part 2
with tab2:
    section("Part 2 · Data overview", "Relative frequency of each cell population per sample",
            "For every sample, <code>total_count</code> is the sum of the five populations and "
            "<code>percentage</code> = count ÷ total_count × 100. Each row is one population in one sample.")

    with st.container(border=True):
        f1, f2, f3, f4, f5 = st.columns(5)
        projects = f1.multiselect("Project", sorted(summary["project"].unique()))
        conditions = f2.multiselect("Indication", sorted(summary["condition"].unique()))
        treatments = f3.multiselect("Treatment", sorted(summary["treatment"].unique()))
        stypes = f4.multiselect("Sample type", sorted(summary["sample_type"].unique()))
        pops = f5.multiselect("Population", POPULATIONS, format_func=lambda p: POP_LABELS[p])
        sample_q = st.text_input("Search sample id", placeholder="e.g. sample00001")

    view = summary
    for col, sel in [("project", projects), ("condition", conditions), ("treatment", treatments),
                     ("sample_type", stypes), ("population", pops)]:
        if sel:
            view = view[view[col].isin(sel)]
    if sample_q:
        view = view[view["sample"].str.contains(sample_q.strip(), regex=False)]
    table = view[["sample", "total_count", "population", "count", "percentage"]]

    figcap("Table 1", f"Relative frequency summary · {table['sample'].nunique():,} samples, {len(table):,} rows")
    st.dataframe(
        table, hide_index=True, use_container_width=True, height=400,
        column_config={
            "total_count": st.column_config.NumberColumn("total_count", format="%d"),
            "count": st.column_config.NumberColumn("count", format="%d"),
            "percentage": st.column_config.ProgressColumn("percentage", format="%.2f%%", min_value=0, max_value=100),
        },
    )
    st.download_button("Download Table 1 (CSV)", table.to_csv(index=False), "summary_table.csv", "text/csv")

    if not view.empty:
        figcap("Figure 1", "Distribution of relative frequency for each population across the filtered samples.")
        st.plotly_chart(distribution_fig(view), use_container_width=True, theme=None)

# ---------------------------------------------------------------- Part 3
with tab3:
    section("Part 3 · Statistical analysis", "Do responders and non-responders differ in immune composition?",
            "Sample-level relative frequencies compared between miraclib responders and non-responders, "
            "one two-sided Mann-Whitney U test per population with Benjamini-Hochberg correction.",
            chips=["Melanoma", "Miraclib", "PBMC only", "Response recorded"])

    tp_label = st.radio("Time from treatment start", ["All time points", "Day 0", "Day 7", "Day 14"], horizontal=True)
    timepoint = None if tp_label.startswith("All") else int(tp_label.split()[1])
    freq, result = load_part3(mtime, timepoint)

    n_yes = freq.loc[freq.response == "yes", "subject"].nunique()
    n_no = freq.loc[freq.response == "no", "subject"].nunique()
    html_block(f'<div class="cohort"><span><strong>{freq["sample"].nunique():,}</strong>samples</span>'
               f'<span><span class="swatch" style="background:{RESPONDER_COLORS["yes"]}"></span><strong>{n_yes}</strong>responders</span>'
               f'<span><span class="swatch" style="background:{RESPONDER_COLORS["no"]}"></span><strong>{n_no}</strong>non-responders</span></div>')

    html_block(finding_card(result))

    figcap("Figure 2", f"Relative frequency by response, one panel per population ({esc(tp_label.lower())}). "
                       "✱ marks p &lt; 0.05. Boxes show median and IQR; whiskers extend to 1.5 × IQR.")
    st.plotly_chart(responder_boxplots(freq, result), use_container_width=True, theme=None)

    def _verdict(r) -> str:
        if r.significant_fdr:
            return "Significant (FDR)"
        return "Nominal · p < 0.05" if r.significant else "Not significant"

    show = pd.DataFrame({
        "population": result["population"],
        "result": [_verdict(r) for r in result.itertuples()],
        "median_resp": result["median_responders"],
        "median_nonresp": result["median_non_responders"],
        "delta": result["median_diff"],
        "p": result["p_value"],
        "q": result["q_value_fdr"],
        "r": result["rank_biserial"],
        "p_subj": result["p_value_subject_level"],
    })
    figcap("Table 2", "Per-population test statistics. p = two-sided Mann-Whitney U; q = Benjamini-Hochberg adjusted p; r = rank-biserial "
                      "effect size (positive = higher in responders); subject-level p uses one mean value per patient.")
    st.dataframe(
        show, hide_index=True, use_container_width=True,
        column_config={
            "population": "Population",
            "result": "Result",
            "median_resp": st.column_config.NumberColumn("Median % resp.", format="%.2f"),
            "median_nonresp": st.column_config.NumberColumn("Median % non-resp.", format="%.2f"),
            "delta": st.column_config.NumberColumn("Δ median (pp)", format="%+.2f"),
            "p": st.column_config.NumberColumn("p", format="%.4f"),
            "q": st.column_config.NumberColumn("q (FDR)", format="%.4f"),
            "r": st.column_config.NumberColumn("r", format="%+.3f"),
            "p_subj": st.column_config.NumberColumn("p (subject)", format="%.4f"),
        },
    )
    with st.expander("Statistical methods"):
        st.markdown(
            "- **Cohort:** melanoma patients treated with miraclib, PBMC samples, response recorded "
            "(healthy / untreated samples carry no response and are excluded).\n"
            "- **Test:** two-sided Mann-Whitney U on sample-level relative frequencies — non-parametric, "
            "because percentages are bounded and not assumed normal.\n"
            "- **Multiple testing:** Benjamini-Hochberg FDR across the five populations (q).\n"
            "- **Effect size:** rank-biserial r and difference in medians (percentage points).\n"
            "- **Repeated measures:** each patient contributes up to three time points, so the test is "
            "repeated on one value per subject (mean of their samples) as a sensitivity check."
        )

# ---------------------------------------------------------------- Part 4
with tab4:
    p4 = load_part4(mtime)
    base = p4["baseline"]
    section("Part 4 · Data subset analysis", "Baseline cohort: melanoma PBMC samples before treatment",
            f"All melanoma PBMC samples at <code>time_from_treatment_start = 0</code> from miraclib-treated "
            f"patients: <b>{len(base)}</b> samples from <b>{base['subject'].nunique()}</b> subjects.",
            chips=["Melanoma", "Miraclib", "PBMC", "Day 0"])

    proj = p4["project"]
    resp = p4["response"].set_index("response")["n_subjects"]
    sex = p4["sex"].set_index("sex")["n_subjects"]
    c1, c2, c3 = st.columns(3)
    with c1:
        html_block(count_card("Samples per project",
                              [(r.project, int(r.n_samples), ACCENT) for r in proj.itertuples()], "total samples"))
    with c2:
        html_block(count_card("Subjects by response",
                              [("Responders", int(resp.get("responder", 0)), RESPONDER_COLORS["yes"]),
                               ("Non-responders", int(resp.get("non-responder", 0)), RESPONDER_COLORS["no"])],
                              "total subjects"))
    with c3:
        html_block(count_card("Subjects by sex",
                              [("Male", int(sex.get("male", 0)), "#4a6a72"),
                               ("Female", int(sex.get("female", 0)), "#8fa9ae")],
                              "total subjects"))

    html_block(f"""
<div class="answer">
  <div><div class="kicker">Query result</div>
    <h3>Average B-cell count · melanoma males · responders · day 0</h3>
    <p>Across all sample types and treatments: the mean of <code style="color:#fff;background:transparent">b_cell</code>
    counts, reported to two decimals.</p></div>
  <div class="num">{p4['avg_b']:.2f}<span class="unit">cells / sample</span></div>
</div>""")

    with st.expander(f"Baseline samples ({len(base)})"):
        st.dataframe(base, hide_index=True, use_container_width=True)
        st.download_button("Download (CSV)", base.to_csv(index=False), "baseline_samples.csv", "text/csv")

html_block(f'<div class="footer"><span>Loblaw Bio · Miraclib immune profiling</span>'
           f'<span>Source data {esc(CSV_PATH.name)} · {len(samples_meta):,} samples · generated {today}</span></div>')
