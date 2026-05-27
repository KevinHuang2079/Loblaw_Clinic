import sqlite3, csv

conn = sqlite3.connect("immune_data.db")

# Load CSV into memory for comparison
rows = list(csv.DictReader(open("cell-count.csv")))

checks = {
    "sample count matches CSV":
        conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == len(rows),

    "cell_count rows match samples":
        conn.execute("SELECT COUNT(*) FROM cell_counts").fetchone()[0] ==
        conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0],

    "no orphaned cell_counts":
        conn.execute("SELECT COUNT(*) FROM cell_counts WHERE sample_id NOT IN (SELECT sample_id FROM samples)").fetchone()[0] == 0,

    "b_cell sum matches CSV":
        conn.execute("SELECT SUM(b_cell) FROM cell_counts").fetchone()[0] ==
        sum(int(r["b_cell"]) for r in rows),

    "subject count matches CSV":
        conn.execute("SELECT COUNT(*) FROM subjects").fetchone()[0] ==
        len({r["subject"] for r in rows}),

    "project count matches CSV":
        conn.execute("SELECT COUNT(*) FROM projects").fetchone()[0] ==
        len({r["project"] for r in rows}),
}

all_passed = True
for check, result in checks.items():
    status = "✓ PASS" if result else "✗ FAIL"
    print(f"{status}  {check}")
    if not result:
        all_passed = False

print("\n✓ All checks passed!" if all_passed else "\n✗ Some checks failed.")