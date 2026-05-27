"""
dashboard.py — Interactive dashboard for Loblaw Bio Clinical Trial Analysis
Serves a single-page app with tabs for Parts 2, 3, and 4 outputs.

Run:  python dashboard.py
Then open http://127.0.0.1:8050 in your browser.
"""

import sqlite3
import os
import json
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
from flask import Flask, render_template_string, jsonify

# ── Config ───────────────────────────────────────────────────────────────────
DB_PATH   = Path("immune_data.db")
PORT      = int(os.environ.get("PORT", 8050))
HOST      = os.environ.get("HOST", "127.0.0.1")
DEBUG     = os.environ.get("FLASK_DEBUG", "0") == "1"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
POP_LABELS  = {
    "b_cell":      "B Cell",
    "cd8_t_cell":  "CD8 T Cell",
    "cd4_t_cell":  "CD4 T Cell",
    "nk_cell":     "NK Cell",
    "monocyte":    "Monocyte",
}

# ── Colour palette ────────────────────────────────────────────────────────────
RESPONDER_COLOR     = "#2DD4BF"   # teal
NON_RESPONDER_COLOR = "#F97316"   # amber
ACCENT              = "#6366F1"   # indigo

app = Flask(__name__)


# ── DB helpers ────────────────────────────────────────────────────────────────

def get_conn():
    conn = sqlite3.connect(str(DB_PATH))
    conn.row_factory = sqlite3.Row
    return conn


def query_df(sql: str, params=()) -> pd.DataFrame:
    with get_conn() as conn:
        return pd.read_sql_query(sql, conn, params=params)


# ── Data loaders ──────────────────────────────────────────────────────────────

def load_part2() -> pd.DataFrame:
    """Cell frequency table (Part 2) — prefer CSV, fall back to DB."""
    csv = Path("output_part2_cell_frequencies.csv")
    if csv.exists():
        return pd.read_csv(csv)

    sql = """
        SELECT
            s.sample_id            AS sample,
            (cc.b_cell + cc.cd8_t_cell + cc.cd4_t_cell + cc.nk_cell + cc.monocyte) AS total_count,
            cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
    """
    wide = query_df(sql)
    rows = []
    for _, row in wide.iterrows():
        for pop in POPULATIONS:
            rows.append({
                "sample":      row["sample"],
                "total_count": row["total_count"],
                "population":  pop,
                "count":       row[pop],
                "percentage":  round(row[pop] / row["total_count"] * 100, 4),
            })
    return pd.DataFrame(rows)


def load_part3_stats() -> pd.DataFrame:
    csv = Path("output_part3_stats.csv")
    if csv.exists():
        return pd.read_csv(csv)
    return pd.DataFrame(columns=["population", "p_value", "significant"])


def load_part3_boxplot_data() -> pd.DataFrame:
    """Melanoma / miraclib / PBMC data for boxplot."""
    sql = """
        SELECT
            s.sample_id,
            sub.response,
            cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte,
            (cc.b_cell + cc.cd8_t_cell + cc.cd4_t_cell + cc.nk_cell + cc.monocyte) AS total_count
        FROM samples s
        JOIN subjects sub  ON sub.subject_id = s.subject_id
        JOIN cell_counts cc ON cc.sample_id  = s.sample_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
    """
    wide = query_df(sql)
    rows = []
    for _, row in wide.iterrows():
        if row["total_count"] == 0:
            continue
        for pop in POPULATIONS:
            rows.append({
                "sample":      row["sample_id"],
                "response":    row["response"],
                "population":  pop,
                "percentage":  row[pop] / row["total_count"] * 100,
            })
    return pd.DataFrame(rows)


def load_part4() -> dict:
    csv_proj = Path("output_part4_samples_per_project.csv")
    csv_resp = Path("output_part4_responders.csv")
    csv_sex  = Path("output_part4_sex.csv")
    txt_rpt  = Path("output_part4_report.txt")

    result = {}

    if csv_proj.exists():
        result["samples_per_project"] = pd.read_csv(csv_proj)
    else:
        sql = """
            SELECT p.name AS project, COUNT(s.sample_id) AS sample_count
            FROM samples s
            JOIN subjects sub ON sub.subject_id = s.subject_id
            JOIN projects p   ON p.project_id   = sub.project_id
            WHERE sub.condition = 'melanoma'
              AND sub.treatment = 'miraclib'
              AND s.sample_type = 'PBMC'
              AND s.time_from_treatment_start = 0
            GROUP BY p.name
        """
        result["samples_per_project"] = query_df(sql)

    if csv_resp.exists():
        result["responders"] = pd.read_csv(csv_resp)
    else:
        sql = """
            SELECT sub.response, COUNT(DISTINCT sub.subject_id) AS subject_count
            FROM subjects sub
            JOIN samples s ON s.subject_id = sub.subject_id
            WHERE sub.condition = 'melanoma'
              AND sub.treatment = 'miraclib'
              AND s.sample_type = 'PBMC'
              AND s.time_from_treatment_start = 0
            GROUP BY sub.response
        """
        result["responders"] = query_df(sql)

    if csv_sex.exists():
        result["sex"] = pd.read_csv(csv_sex)
    else:
        sql = """
            SELECT sub.sex, COUNT(DISTINCT sub.subject_id) AS subject_count
            FROM subjects sub
            JOIN samples s ON s.subject_id = sub.subject_id
            WHERE sub.condition = 'melanoma'
              AND sub.treatment = 'miraclib'
              AND s.sample_type = 'PBMC'
              AND s.time_from_treatment_start = 0
            GROUP BY sub.sex
        """
        result["sex"] = query_df(sql)

    if txt_rpt.exists():
        result["report_text"] = txt_rpt.read_text()
    else:
        result["report_text"] = "Report not yet generated. Run make pipeline first."

    # Avg B cell (melanoma male responders, time=0)
    sql_avg = """
        SELECT AVG(CAST(cc.b_cell AS REAL)) AS avg_b_cell
        FROM cell_counts cc
        JOIN samples s   ON s.sample_id   = cc.sample_id
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment  = 'miraclib'
          AND s.sample_type  = 'PBMC'
          AND s.time_from_treatment_start = 0
          AND sub.sex        = 'M'
          AND sub.response   = 'yes'
    """
    avg_df = query_df(sql_avg)
    val = avg_df["avg_b_cell"].iloc[0] if not avg_df.empty else None
    result["avg_b_cell"] = f"{val:.2f}" if val is not None else "N/A"

    return result


# ── Plotly figures ────────────────────────────────────────────────────────────

def fig_part2_top10(df: pd.DataFrame) -> dict:
    """Bar chart: top-10 samples by total cell count."""
    totals = (
        df[["sample", "total_count"]]
        .drop_duplicates()
        .nlargest(10, "total_count")
    )
    fig = px.bar(
        totals,
        x="sample", y="total_count",
        color_discrete_sequence=[ACCENT],
        labels={"sample": "Sample", "total_count": "Total Cell Count"},
        title="Top 10 Samples by Total Cell Count",
    )
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def fig_part2_composition(df: pd.DataFrame) -> dict:
    """Stacked bar: average cell composition across all samples."""
    avg = df.groupby("population")["percentage"].mean().reset_index()
    avg["label"] = avg["population"].map(POP_LABELS)
    fig = px.pie(
        avg, values="percentage", names="label",
        title="Average Cell Population Composition",
        color_discrete_sequence=px.colors.qualitative.Vivid,
        hole=0.4,
    )
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def fig_part3_boxplot(df: pd.DataFrame, stats: pd.DataFrame) -> dict:
    """Boxplot per population, responders vs non-responders."""
    # Build significance map
    sig_map = {}
    if not stats.empty and "population" in stats.columns and "significant" in stats.columns:
        sig_map = dict(zip(stats["population"], stats["significant"]))

    fig = make_subplots(
        rows=1, cols=len(POPULATIONS),
        subplot_titles=[
            f"{POP_LABELS[p]}{' ✱' if sig_map.get(p, False) else ''}"
            for p in POPULATIONS
        ],
        shared_yaxes=True,
    )

    for i, pop in enumerate(POPULATIONS, start=1):
        sub = df[df["population"] == pop]
        for resp, color in [("yes", RESPONDER_COLOR), ("no", NON_RESPONDER_COLOR)]:
            vals = sub[sub["response"] == resp]["percentage"]
            fig.add_trace(
                go.Box(
                    y=vals,
                    name="Responder" if resp == "yes" else "Non-responder",
                    marker_color=color,
                    showlegend=(i == 1),
                    boxmean=True,
                ),
                row=1, col=i,
            )

    fig.update_layout(
        title=dict(
            text="Cell Population Frequencies",
            font=dict(family="'DM Serif Display', serif", color="#F8FAFC", size=16),
        ),
        boxmode="group",
        height=480,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family="'DM Sans', sans-serif", color="#E2E8F0"),
        margin=dict(l=40, r=20, t=60, b=40),
        legend=dict(bgcolor="rgba(255,255,255,0.05)", borderwidth=0),
    )
    return json.loads(fig.to_json())


def fig_part3_pvalues(stats: pd.DataFrame) -> dict:
    if stats.empty or "p_value" not in stats.columns:
        fig = go.Figure()
        fig.add_annotation(text="Stats CSV not found — run make pipeline",
                           showarrow=False, font_size=14)
        fig.update_layout(**_layout())
        return json.loads(fig.to_json())

    df = stats.copy()
    df["label"] = df["population"].map(POP_LABELS)
    df["color"] = df["p_value"].apply(lambda p: RESPONDER_COLOR if p < 0.05 else "#94A3B8")
    df["-log10(p)"] = (-df["p_value"].clip(lower=1e-10).apply(lambda x: __import__("math").log10(x)))

    fig = px.bar(
        df, x="label", y="-log10(p)",
        color="color",
        color_discrete_map="identity",
        labels={"label": "Population", "-log10(p)": "−log₁₀(p-value)"},
        title="Statistical Significance per Population",
        text=df["p_value"].apply(lambda p: f"{p:.4f}"),
    )
    fig.add_hline(y=-__import__("math").log10(0.05), line_dash="dash",
                  line_color="#F97316", annotation_text="p = 0.05")
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def fig_part4_project(df: pd.DataFrame) -> dict:
    col = df.columns[0] if len(df.columns) else "project"
    cnt = df.columns[1] if len(df.columns) > 1 else "sample_count"
    fig = px.bar(
        df, x=col, y=cnt,
        color_discrete_sequence=[ACCENT],
        title="Baseline PBMC Samples per Project",
        labels={col: "Project", cnt: "Sample Count"},
        text=cnt,
    )
    fig.update_traces(textposition="outside")
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def fig_part4_response(df: pd.DataFrame) -> dict:
    col   = df.columns[0] if len(df.columns) else "response"
    cnt   = df.columns[1] if len(df.columns) > 1 else "subject_count"
    df    = df.copy()
    df["label"] = df[col].map({"yes": "Responder", "no": "Non-responder"}).fillna(df[col])
    fig = px.pie(
        df, values=cnt, names="label",
        color="label",
        color_discrete_map={"Responder": RESPONDER_COLOR, "Non-responder": NON_RESPONDER_COLOR},
        title="Responders vs Non-responders (Baseline)",
        hole=0.45,
    )
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def fig_part4_sex(df: pd.DataFrame) -> dict:
    col = df.columns[0] if len(df.columns) else "sex"
    cnt = df.columns[1] if len(df.columns) > 1 else "subject_count"
    df  = df.copy()
    df["label"] = df[col].map({"M": "Male", "F": "Female"}).fillna(df[col])
    fig = px.pie(
        df, values=cnt, names="label",
        color="label",
        color_discrete_map={"Male": "#818CF8", "Female": "#F472B6"},
        title="Sex Distribution (Baseline)",
        hole=0.45,
    )
    fig.update_layout(**_layout())
    return json.loads(fig.to_json())


def _layout() -> dict:
    return dict(
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family="'DM Sans', sans-serif", color="#E2E8F0"),
        title_font=dict(family="'DM Serif Display', serif", color="#F8FAFC", size=16),
        margin=dict(l=40, r=20, t=60, b=40),
        legend=dict(bgcolor="rgba(255,255,255,0.05)", borderwidth=0),
    )


# ── Flask routes ──────────────────────────────────────────────────────────────

@app.route("/")
def index():
    return render_template_string(HTML_TEMPLATE)


@app.route("/api/data")
def api_data():
    try:
        p2   = load_part2()
        p3s  = load_part3_stats()
        p3b  = load_part3_boxplot_data()
        p4   = load_part4()

        payload = {
            "part2": {
                "top10":       fig_part2_top10(p2),
                "composition": fig_part2_composition(p2),
                "sample_count": p2["sample"].nunique(),
                "pop_count":    len(POPULATIONS),
                "total_rows":   len(p2),
            },
            "part3": {
                "boxplot":  fig_part3_boxplot(p3b, p3s),
                "pvalues":  fig_part3_pvalues(p3s),
                "sig_pops": (
                    p3s[p3s["significant"] == True]["population"]
                    .map(POP_LABELS).tolist()
                    if not p3s.empty and "significant" in p3s.columns else []
                ),
            },
            "part4": {
                "project_chart":  fig_part4_project(p4["samples_per_project"]),
                "response_chart": fig_part4_response(p4["responders"]),
                "sex_chart":      fig_part4_sex(p4["sex"]),
                "avg_b_cell":     p4["avg_b_cell"],
                "report_text":    p4["report_text"],
            },
        }
        return jsonify(payload)
    except Exception as exc:
        import traceback
        return jsonify({"error": str(exc), "trace": traceback.format_exc()}), 500


# ── HTML template ─────────────────────────────────────────────────────────────

HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1.0"/>
<title>Loblaw Bio — Immune Cell Analysis Dashboard</title>
<link rel="preconnect" href="https://fonts.googleapis.com"/>
<link href="https://fonts.googleapis.com/css2?family=DM+Serif+Display&family=DM+Sans:wght@300;400;500;600&family=JetBrains+Mono:wght@400;500&display=swap" rel="stylesheet"/>
<script src="https://cdn.plot.ly/plotly-2.32.0.min.js"></script>
<style>
:root{
  --bg:        #0C0F1A;
  --surface:   #141829;
  --surface2:  #1C2238;
  --border:    rgba(99,102,241,0.18);
  --teal:      #2DD4BF;
  --amber:     #F97316;
  --indigo:    #6366F1;
  --slate:     #94A3B8;
  --text:      #E2E8F0;
  --heading:   #F8FAFC;
  --radius:    12px;
}
*{box-sizing:border-box;margin:0;padding:0}
body{background:var(--bg);color:var(--text);font-family:'DM Sans',sans-serif;min-height:100vh;overflow-x:hidden}

/* ── grid noise overlay ── */
body::before{content:"";position:fixed;inset:0;
  background-image:url("data:image/svg+xml,%3Csvg viewBox='0 0 200 200' xmlns='http://www.w3.org/2000/svg'%3E%3Cfilter id='n'%3E%3CfeTurbulence type='fractalNoise' baseFrequency='0.85' numOctaves='4' stitchTiles='stitch'/%3E%3C/filter%3E%3Crect width='100%25' height='100%25' filter='url(%23n)' opacity='0.03'/%3E%3C/svg%3E");
  pointer-events:none;z-index:0}

header{position:relative;z-index:10;padding:28px 40px 20px;
  border-bottom:1px solid var(--border);
  background:linear-gradient(135deg,rgba(99,102,241,0.08) 0%,rgba(45,212,191,0.04) 100%)}
header h1{font-family:'DM Serif Display',serif;font-size:clamp(20px,3vw,30px);
  color:var(--heading);letter-spacing:-0.5px}
header h1 span{color:var(--teal)}
header p{color:var(--slate);font-size:13px;margin-top:4px;font-weight:300}

nav{position:relative;z-index:10;display:flex;gap:4px;padding:16px 40px;
  border-bottom:1px solid var(--border)}
.tab{padding:8px 20px;border-radius:6px;border:1px solid transparent;
  cursor:pointer;font-size:13px;font-weight:500;color:var(--slate);
  transition:all .2s;background:none}
.tab:hover{color:var(--text);border-color:var(--border)}
.tab.active{background:var(--surface2);color:var(--heading);border-color:var(--border)}
.tab .badge{display:inline-block;background:var(--indigo);color:#fff;
  font-size:10px;padding:1px 6px;border-radius:20px;margin-left:6px;vertical-align:middle}

main{position:relative;z-index:5;padding:32px 40px;max-width:1400px;margin:0 auto}

.panel{display:none}
.panel.active{display:block}

/* ── stat cards ── */
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:16px;margin-bottom:28px}
.card{background:var(--surface);border:1px solid var(--border);border-radius:var(--radius);padding:20px 24px}
.card .label{font-size:11px;text-transform:uppercase;letter-spacing:1px;color:var(--slate);font-weight:600}
.card .value{font-size:28px;font-weight:600;color:var(--heading);margin-top:6px;font-family:'DM Serif Display',serif}
.card .value.teal{color:var(--teal)}
.card .value.amber{color:var(--amber)}
.card .sub{font-size:12px;color:var(--slate);margin-top:4px}

/* ── plot containers ── */
.plots{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:20px;margin-bottom:24px}
.plot-card{background:var(--surface);border:1px solid var(--border);border-radius:var(--radius);padding:20px}
.plot-card.full{grid-column:1/-1}
.plot-card h3{font-size:13px;font-weight:600;color:var(--slate);
  text-transform:uppercase;letter-spacing:.8px;margin-bottom:12px}

/* ── sig pills ── */
.pills{display:flex;flex-wrap:wrap;gap:8px;margin-bottom:24px}
.pill{padding:4px 14px;border-radius:20px;font-size:12px;font-weight:500}
.pill.sig{background:rgba(45,212,191,0.15);color:var(--teal);border:1px solid rgba(45,212,191,0.3)}
.pill.ns{background:rgba(148,163,184,0.1);color:var(--slate);border:1px solid rgba(148,163,184,0.2)}

/* ── report pre ── */
pre.report{background:var(--surface2);border:1px solid var(--border);border-radius:var(--radius);
  padding:24px;font-family:'JetBrains Mono',monospace;font-size:12px;line-height:1.7;
  color:var(--text);overflow-x:auto;white-space:pre-wrap}

.loading{display:flex;align-items:center;justify-content:center;height:200px;color:var(--slate);gap:12px}
.spinner{width:24px;height:24px;border:2px solid var(--border);border-top-color:var(--indigo);
  border-radius:50%;animation:spin .8s linear infinite}
@keyframes spin{to{transform:rotate(360deg)}}

.section-title{font-family:'DM Serif Display',serif;font-size:20px;color:var(--heading);
  margin-bottom:20px;padding-bottom:12px;border-bottom:1px solid var(--border)}

.big-stat{text-align:center;padding:28px}
.big-stat .num{font-family:'DM Serif Display',serif;font-size:52px;color:var(--teal);line-height:1}
.big-stat .desc{color:var(--slate);font-size:13px;margin-top:8px;max-width:200px;margin-inline:auto}

footer{text-align:center;padding:32px;color:var(--slate);font-size:12px;border-top:1px solid var(--border)}
</style>
</head>
<body>
<header>
  <h1>Loblaw Bio — <span>Immune Cell Analysis</span></h1>
  <p>Clinical Trial Dashboard · miraclib · Melanoma · PBMC</p>
</header>

<nav>
  <button class="tab active" data-tab="p2">Part 2 <span class="badge">Overview</span></button>
  <button class="tab" data-tab="p3">Part 3 <span class="badge">Stats</span></button>
  <button class="tab" data-tab="p4">Part 4 <span class="badge">Baseline</span></button>
</nav>

<main>
  <!-- Part 2 -->
  <div id="p2" class="panel active">
    <p class="section-title">Cell Population Frequency Overview</p>
    <div class="cards">
      <div class="card"><div class="label">Unique Samples</div><div class="value teal" id="c-samples">—</div></div>
      <div class="card"><div class="label">Populations</div><div class="value" id="c-pops">5</div></div>
      <div class="card"><div class="label">Total Rows</div><div class="value" id="c-rows">—</div></div>
    </div>
    <div class="plots">
      <div class="plot-card"><h3>Top 10 Samples by Total Cell Count</h3><div id="fig-top10" style="height:300px"></div></div>
      <div class="plot-card"><h3>Average Cell Composition</h3><div id="fig-composition" style="height:300px"></div></div>
    </div>
  </div>

  <!-- Part 3 -->
  <div id="p3" class="panel">
    <p class="section-title">Statistical Analysis — Responders vs Non-responders</p>
    <div style="margin-bottom:16px">
      <p style="font-size:13px;color:var(--slate);margin-bottom:10px">Significantly different populations (p &lt; 0.05, Mann-Whitney U):</p>
      <div class="pills" id="sig-pills"><span style="color:var(--slate);font-size:13px">Loading…</span></div>
    </div>
    <div class="plots">
      <div class="plot-card full"><h3>Boxplot per Population</h3><div id="fig-boxplot" style="height:460px"></div></div>
      <div class="plot-card full"><h3>−log₁₀(p-value) per Population</h3><div id="fig-pvalues" style="height:320px"></div></div>
    </div>
  </div>

  <!-- Part 4 -->
  <div id="p4" class="panel">
    <p class="section-title">Baseline Subset Analysis (time = 0)</p>
    <div class="cards">
      <div class="card big-stat"><div class="num teal" id="c-avgb">—</div><div class="desc">Avg B Cells · Melanoma Male Responders (baseline)</div></div>
    </div>
    <div class="plots">
      <div class="plot-card"><h3>Samples per Project</h3><div id="fig-project" style="height:300px"></div></div>
      <div class="plot-card"><h3>Responders</h3><div id="fig-response" style="height:300px"></div></div>
      <div class="plot-card"><h3>Sex Distribution</h3><div id="fig-sex" style="height:300px"></div></div>
    </div>
    <div class="plot-card full" style="margin-top:20px">
      <h3>Full Report</h3>
      <pre class="report" id="report-text">Loading…</pre>
    </div>
  </div>
</main>

<footer>Loblaw Bio · Clinical Trial Dashboard · Built with Flask + Plotly</footer>

<script>
const PLOTLY_CONFIG = {responsive:true, displayModeBar:false};

// tab switching
document.querySelectorAll('.tab').forEach(btn=>{
  btn.addEventListener('click',()=>{
    document.querySelectorAll('.tab').forEach(t=>t.classList.remove('active'));
    document.querySelectorAll('.panel').forEach(p=>p.classList.remove('active'));
    btn.classList.add('active');
    document.getElementById(btn.dataset.tab).classList.add('active');
  });
});

function plotly(id, fig){
  if(!fig) return;
  Plotly.newPlot(id, fig.data||[], fig.layout||{}, PLOTLY_CONFIG);
}

async function loadData(){
  const res = await fetch('/api/data');
  const d = await res.json();
  if(d.error){ console.error(d.error, d.trace); return; }

  // Part 2
  document.getElementById('c-samples').textContent = d.part2.sample_count?.toLocaleString() ?? '—';
  document.getElementById('c-pops').textContent    = d.part2.pop_count ?? 5;
  document.getElementById('c-rows').textContent    = d.part2.total_rows?.toLocaleString() ?? '—';
  plotly('fig-top10',       d.part2.top10);
  plotly('fig-composition', d.part2.composition);

  // Part 3
  const pops = d.part3.sig_pops || [];
  const pillsEl = document.getElementById('sig-pills');
  pillsEl.innerHTML = '';
  if(pops.length === 0){
    pillsEl.innerHTML = '<span class="pill ns">No significant populations detected</span>';
  } else {
    pops.forEach(p=>{
      pillsEl.innerHTML += '<span class="pill sig">✱ '+p+'</span>';
    });
    // also show non-sig
    const all = ['B Cell','CD8 T Cell','CD4 T Cell','NK Cell','Monocyte'];
    all.filter(a=>!pops.includes(a)).forEach(p=>{
      pillsEl.innerHTML += '<span class="pill ns">'+p+'</span>';
    });
  }
  plotly('fig-boxplot', d.part3.boxplot);
  plotly('fig-pvalues', d.part3.pvalues);

  // Part 4
  document.getElementById('c-avgb').textContent   = d.part4.avg_b_cell ?? '—';
  document.getElementById('report-text').textContent = d.part4.report_text || '(no report)';
  plotly('fig-project',  d.part4.project_chart);
  plotly('fig-response', d.part4.response_chart);
  plotly('fig-sex',      d.part4.sex_chart);
}

loadData();
</script>
</body>
</html>
"""


# ── Entry point ───────────────────────────────────────────────────────────────

if __name__ == "__main__":
    if not DB_PATH.exists():
        print(f"[dashboard] WARNING: {DB_PATH} not found. Run `python load_data.py` first.")
    print(f"[dashboard] Starting on http://{HOST}:{PORT}")
    app.run(host=HOST, port=PORT, debug=DEBUG)