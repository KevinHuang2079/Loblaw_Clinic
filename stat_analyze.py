"""
Part 3: Statistical Analysis
Compares immune cell population relative frequencies between melanoma patients
receiving miraclib who respond vs. do not respond. PBMC samples only.

Outputs:
  - output_part3_stats.csv        : per-population Mann-Whitney U test results
  - output_part3_boxplot.png      : boxplot grid (one panel per population)
"""

import os
import sqlite3

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd
from scipy import stats

# ── paths ────────────────────────────────────────────────────────────────────
DB_PATH      = os.path.join(os.path.dirname(__file__), "immune_data.db")
OUTPUT_STATS = os.path.join(os.path.dirname(__file__), "output_part3_stats.csv")
OUTPUT_PLOT  = os.path.join(os.path.dirname(__file__), "output_part3_boxplot.png")

POPULATIONS  = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
ALPHA        = 0.05


# ── data retrieval ────────────────────────────────────────────────────────────

def load_filtered_frequencies(conn: sqlite3.Connection) -> pd.DataFrame:
    """
    Return per-sample relative frequencies for:
      - melanoma patients
      - treated with miraclib
      - PBMC sample type only
    Includes the 'response' column (yes / no).
    """
    query = """
        SELECT
            s.sample_id                     AS sample,
            sub.response,
            cc.b_cell,
            cc.cd8_t_cell,
            cc.cd4_t_cell,
            cc.nk_cell,
            cc.monocyte
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        WHERE sub.condition  = 'melanoma'
          AND sub.treatment  = 'miraclib'
          AND s.sample_type  = 'PBMC'
        ORDER BY s.sample_id
    """
    wide = pd.read_sql_query(query, conn)

    # Compute total count and relative frequencies
    wide["total_count"] = wide[POPULATIONS].sum(axis=1)
    for pop in POPULATIONS:
        wide[f"{pop}_pct"] = wide[pop] / wide["total_count"] * 100

    return wide


# ── statistics ────────────────────────────────────────────────────────────────

def run_statistical_tests(df: pd.DataFrame) -> pd.DataFrame:
    """
    For each cell population, run a two-sided Mann-Whitney U test comparing
    responders (response == 'yes') vs non-responders (response == 'no').

    Returns a DataFrame with columns:
      population, mean_responders, mean_non_responders,
      median_responders, median_non_responders,
      u_statistic, p_value, significant
    """
    responders     = df[df["response"] == "yes"]
    non_responders = df[df["response"] == "no"]

    rows = []
    for pop in POPULATIONS:
        col = f"{pop}_pct"
        r_vals  = responders[col].dropna()
        nr_vals = non_responders[col].dropna()

        u_stat, p_val = stats.mannwhitneyu(r_vals, nr_vals, alternative="two-sided")

        rows.append({
            "population":          pop,
            "n_responders":        len(r_vals),
            "n_non_responders":    len(nr_vals),
            "mean_responders":     round(r_vals.mean(), 4),
            "mean_non_responders": round(nr_vals.mean(), 4),
            "median_responders":   round(r_vals.median(), 4),
            "median_non_responders": round(nr_vals.median(), 4),
            "u_statistic":         round(u_stat, 4),
            "p_value":             round(p_val, 6),
            "significant":         p_val < ALPHA,
        })

    return pd.DataFrame(rows)


# ── visualisation ─────────────────────────────────────────────────────────────

def plot_boxplots(df: pd.DataFrame, stats_df: pd.DataFrame, output_path: str) -> None:
    """
    One subplot per cell population showing % frequency distributions for
    responders (green) vs non-responders (coral), with p-value annotation.
    """
    COLORS = {"yes": "#4CAF50", "no": "#E57373"}
    LABELS = {"yes": "Responders", "no": "Non-responders"}

    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(18, 6), sharey=False)
    fig.patch.set_facecolor("#F8F9FA")

    for ax, pop in zip(axes, POPULATIONS):
        col = f"{pop}_pct"
        data_r  = df.loc[df["response"] == "yes",  col].dropna()
        data_nr = df.loc[df["response"] == "no",   col].dropna()

        bp = ax.boxplot(
            [data_r, data_nr],
            patch_artist=True,
            widths=0.5,
            medianprops=dict(color="white", linewidth=2),
            whiskerprops=dict(linewidth=1.4),
            capprops=dict(linewidth=1.4),
            flierprops=dict(marker="o", markersize=4, alpha=0.5),
        )

        for patch, key in zip(bp["boxes"], ["yes", "no"]):
            patch.set_facecolor(COLORS[key])
            patch.set_alpha(0.85)

        # p-value annotation
        row = stats_df[stats_df["population"] == pop].iloc[0]
        p   = row["p_value"]
        sig = row["significant"]
        p_label = f"p = {p:.4f}" + (" *" if sig else "")
        ax.set_title(pop.replace("_", " ").title(), fontsize=11, fontweight="bold", pad=8)
        ax.text(0.5, 0.97, p_label,
                transform=ax.transAxes, ha="center", va="top",
                fontsize=9, color="#C62828" if sig else "#555",
                style="italic")

        ax.set_xticks([1, 2])
        ax.set_xticklabels(["Resp.", "Non-resp."], fontsize=9)
        ax.set_ylabel("Relative frequency (%)", fontsize=9)
        ax.set_facecolor("#FAFAFA")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # shared legend
    patches = [mpatches.Patch(color=COLORS[k], label=LABELS[k], alpha=0.85)
               for k in ["yes", "no"]]
    fig.legend(handles=patches, loc="upper right", fontsize=10, framealpha=0.9)

    fig.suptitle(
        "Immune Cell Population Frequencies: Responders vs Non-responders\n"
        "(Melanoma · miraclib · PBMC)",
        fontsize=13, fontweight="bold", y=1.01
    )
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Boxplot saved to: {output_path}")


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    if not os.path.exists(DB_PATH):
        raise FileNotFoundError(f"Database not found: {DB_PATH}")

    conn = sqlite3.connect(DB_PATH)
    try:
        df = load_filtered_frequencies(conn)
    finally:
        conn.close()

    print(f"Samples loaded — responders: {(df['response']=='yes').sum()}, "
          f"non-responders: {(df['response']=='no').sum()}")

    stats_df = run_statistical_tests(df)
    stats_df.to_csv(OUTPUT_STATS, index=False)
    print(f"\nStatistical results saved to: {OUTPUT_STATS}")
    print(stats_df.to_string(index=False))

    sig = stats_df[stats_df["significant"]]
    if sig.empty:
        print("\nNo populations reached statistical significance (α=0.05).")
    else:
        print(f"\nSignificant populations (p < {ALPHA}):")
        for _, row in sig.iterrows():
            print(f"  {row['population']:15s}  p = {row['p_value']:.6f}")

    plot_boxplots(df, stats_df, OUTPUT_PLOT)

    return df, stats_df


if __name__ == "__main__":
    main()