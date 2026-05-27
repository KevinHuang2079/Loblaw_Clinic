"""
Part 2: Initial Analysis - Data Overview
Computes the relative frequency (%) of each immune cell population per sample.
Outputs a summary table with columns: sample, total_count, population, count, percentage.
"""

import sqlite3
import pandas as pd
import os

DB_PATH = os.path.join(os.path.dirname(__file__), "immune_data.db")
OUTPUT_CSV = os.path.join(os.path.dirname(__file__), "output_part2_cell_frequencies.csv")


def get_connection(db_path: str = DB_PATH) -> sqlite3.Connection:
    if not os.path.exists(db_path):
        raise FileNotFoundError(f"Database not found at: {db_path}")
    return sqlite3.connect(db_path)


def compute_frequency_table(conn: sqlite3.Connection) -> pd.DataFrame:
    """
    Query the database and compute per-sample, per-population relative frequencies.
    Returns a tidy DataFrame with one row per (sample, population).
    """
    query = """
        SELECT
            s.sample_id   AS sample,
            cc.b_cell,
            cc.cd8_t_cell,
            cc.cd4_t_cell,
            cc.nk_cell,
            cc.monocyte
        FROM samples s
        JOIN cell_counts cc ON cc.sample_id = s.sample_id
        ORDER BY s.sample_id
    """
    wide = pd.read_sql_query(query, conn)

    # Populations in a fixed order
    populations = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

    # Total count per sample
    wide["total_count"] = wide[populations].sum(axis=1)

    # Melt to long/tidy format
    long = wide.melt(
        id_vars=["sample", "total_count"],
        value_vars=populations,
        var_name="population",
        value_name="count",
    )

    # Relative frequency as a percentage
    long["percentage"] = (long["count"] / long["total_count"] * 100).round(4)

    # Enforce column order per spec
    long = long[["sample", "total_count", "population", "count", "percentage"]]
    long = long.sort_values(["sample", "population"]).reset_index(drop=True)

    return long


def main():
    conn = get_connection()
    try:
        df = compute_frequency_table(conn)
    finally:
        conn.close()

    # Save to CSV
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"Part 2 summary table saved to: {OUTPUT_CSV}")
    print(f"Total rows: {len(df):,}  |  Unique samples: {df['sample'].nunique():,}")
    print()
    print(df.head(10).to_string(index=False))

    return df


if __name__ == "__main__":
    main()