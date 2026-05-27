"""
Part 4: Data Subset Analysis
Queries the database for melanoma PBMC samples at baseline (time_from_treatment_start = 0)
treated with miraclib, then reports:
  1. Sample counts per project
  2. Responder / non-responder subject counts
  3. Male / female subject counts
  4. Average B-cell count for melanoma male responders at time = 0 (2 d.p.)

Outputs:
  - output_part4_subset_summary.txt  : human-readable report
  - output_part4_samples_per_project.csv
  - output_part4_response_counts.csv
  - output_part4_gender_counts.csv
"""

import os
import sqlite3

import pandas as pd

# ── paths ─────────────────────────────────────────────────────────────────────
DB_PATH           = os.path.join(os.path.dirname(__file__), "immune_data.db")
OUT_SUMMARY       = os.path.join(os.path.dirname(__file__), "output_part4_subset_summary.txt")
OUT_PER_PROJECT   = os.path.join(os.path.dirname(__file__), "output_part4_samples_per_project.csv")
OUT_RESPONSE      = os.path.join(os.path.dirname(__file__), "output_part4_response_counts.csv")
OUT_GENDER        = os.path.join(os.path.dirname(__file__), "output_part4_gender_counts.csv")


# ── queries ───────────────────────────────────────────────────────────────────

BASE_QUERY = """
    SELECT
        p.name                          AS project,
        sub.subject_id,
        sub.sex,
        sub.response,
        s.sample_id,
        cc.b_cell
    FROM samples s
    JOIN subjects sub ON sub.subject_id  = s.subject_id
    JOIN projects p   ON p.project_id    = sub.project_id
    JOIN cell_counts cc ON cc.sample_id  = s.sample_id
    WHERE sub.condition              = 'melanoma'
      AND sub.treatment              = 'miraclib'
      AND s.sample_type              = 'PBMC'
      AND s.time_from_treatment_start = 0
    ORDER BY p.name, sub.subject_id
"""


def load_baseline_subset(conn: sqlite3.Connection) -> pd.DataFrame:
    """Return the filtered baseline DataFrame."""
    return pd.read_sql_query(BASE_QUERY, conn)


def samples_per_project(df: pd.DataFrame) -> pd.DataFrame:
    """Number of samples from each project."""
    return (
        df.groupby("project")["sample_id"]
        .count()
        .reset_index()
        .rename(columns={"sample_id": "sample_count"})
        .sort_values("project")
    )


def response_counts(df: pd.DataFrame) -> pd.DataFrame:
    """
    Unique subjects per response category.
    (A subject may have multiple samples; count each subject once.)
    """
    return (
        df.drop_duplicates("subject_id")
        .groupby("response")["subject_id"]
        .count()
        .reset_index()
        .rename(columns={"subject_id": "subject_count", "response": "response_status"})
    )


def gender_counts(df: pd.DataFrame) -> pd.DataFrame:
    """Unique subjects per sex."""
    return (
        df.drop_duplicates("subject_id")
        .groupby("sex")["subject_id"]
        .count()
        .reset_index()
        .rename(columns={"subject_id": "subject_count"})
    )


def avg_bcell_melanoma_male_responders(df: pd.DataFrame) -> float:
    """
    Average B-cell count for melanoma male responders at time = 0.
    (All rows in `df` are already filtered to melanoma / miraclib / PBMC / time=0.)
    """
    mask = (df["sex"] == "M") & (df["response"] == "yes")
    subset = df.loc[mask, "b_cell"]
    if subset.empty:
        raise ValueError("No matching samples found for melanoma male responders at time=0.")
    return round(subset.mean(), 2)


# ── reporting ─────────────────────────────────────────────────────────────────

def build_report(df: pd.DataFrame) -> str:
    proj_df     = samples_per_project(df)
    resp_df     = response_counts(df)
    gender_df   = gender_counts(df)
    avg_bcell   = avg_bcell_melanoma_male_responders(df)

    lines = [
        "=" * 60,
        "PART 4 — DATA SUBSET ANALYSIS",
        "Filter: Melanoma · miraclib · PBMC · baseline (time = 0)",
        "=" * 60,
        "",
        f"Total samples in subset : {len(df)}",
        f"Unique subjects         : {df['subject_id'].nunique()}",
        "",
        "── Samples per project ──────────────────────────────────",
        proj_df.to_string(index=False),
        "",
        "── Subjects by response status ──────────────────────────",
        resp_df.to_string(index=False),
        "",
        "── Subjects by sex ──────────────────────────────────────",
        gender_df.to_string(index=False),
        "",
        "── Average B-cell count (melanoma · male · responders · time=0) ──",
        f"  {avg_bcell:.2f}",
        "",
        "=" * 60,
    ]
    return "\n".join(lines)


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    if not os.path.exists(DB_PATH):
        raise FileNotFoundError(f"Database not found: {DB_PATH}")

    conn = sqlite3.connect(DB_PATH)
    try:
        df = load_baseline_subset(conn)
    finally:
        conn.close()

    proj_df   = samples_per_project(df)
    resp_df   = response_counts(df)
    gender_df = gender_counts(df)
    avg_bcell = avg_bcell_melanoma_male_responders(df)

    # Save CSVs
    proj_df.to_csv(OUT_PER_PROJECT, index=False)
    resp_df.to_csv(OUT_RESPONSE,    index=False)
    gender_df.to_csv(OUT_GENDER,    index=False)

    # Build and save text report
    report = build_report(df)
    with open(OUT_SUMMARY, "w") as f:
        f.write(report)

    print(report)
    print(f"\nOutputs written to:")
    print(f"  {OUT_SUMMARY}")
    print(f"  {OUT_PER_PROJECT}")
    print(f"  {OUT_RESPONSE}")
    print(f"  {OUT_GENDER}")

    return {
        "subset_df":           df,
        "samples_per_project": proj_df,
        "response_counts":     resp_df,
        "gender_counts":       gender_df,
        "avg_bcell_male_resp": avg_bcell,
    }


if __name__ == "__main__":
    main()