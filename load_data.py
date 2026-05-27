import sqlite3
import csv
import os

DB_PATH = "immune_data.db"
CSV_PATH = "cell-count.csv"


def init_db(conn):
    # making the tables here if they dont already exist
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS projects (
            project_id TEXT PRIMARY KEY
        );

        CREATE TABLE IF NOT EXISTS subjects (
            subject_id TEXT PRIMARY KEY,
            project_id TEXT NOT NULL REFERENCES projects(project_id),
            condition TEXT,
            age INTEGER,
            sex TEXT,
            treatment TEXT,
            response TEXT
        );

        CREATE TABLE IF NOT EXISTS samples (
            sample_id TEXT PRIMARY KEY,
            subject_id TEXT NOT NULL REFERENCES subjects(subject_id),
            sample_type TEXT,
            time_from_treatment_start INTEGER
        );

        CREATE TABLE IF NOT EXISTS cell_counts (
            sample_id TEXT PRIMARY KEY REFERENCES samples(sample_id),
            b_cell INTEGER,
            cd8_t_cell INTEGER,
            cd4_t_cell INTEGER,
            nk_cell INTEGER,
            monocyte INTEGER
        );
    """)

    conn.commit()


def load_csv(conn, csv_path):
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)

        seen_projects = set()
        seen_subjects = set()

        for row in reader:

            # dont want duplicate projects
            project = row["project"]

            if project not in seen_projects:
                conn.execute(
                    "INSERT OR IGNORE INTO projects VALUES (?)",
                    (project,)
                )
                seen_projects.add(project)

            # same idea for subjects
            subject = row["subject"]

            if subject not in seen_subjects:
                conn.execute(
                    """
                    INSERT OR IGNORE INTO subjects
                    (subject_id, project_id, condition, age, sex, treatment, response)
                    VALUES (?,?,?,?,?,?,?)
                    """,
                    (
                        subject,
                        project,
                        row["condition"],
                        int(row["age"]),
                        row["sex"],
                        row["treatment"],
                        row["response"]
                    )
                )

                seen_subjects.add(subject)

            # sample info
            conn.execute(
                """
                INSERT OR IGNORE INTO samples
                (sample_id, subject_id, sample_type, time_from_treatment_start)
                VALUES (?,?,?,?)
                """,
                (
                    row["sample"],
                    subject,
                    row["sample_type"],
                    int(row["time_from_treatment_start"])
                )
            )

            # immune cell counts
            conn.execute(
                """
                INSERT OR IGNORE INTO cell_counts
                (sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte)
                VALUES (?,?,?,?,?,?)
                """,
                (
                    row["sample"],
                    int(row["b_cell"]),
                    int(row["cd8_t_cell"]),
                    int(row["cd4_t_cell"]),
                    int(row["nk_cell"]),
                    int(row["monocyte"])
                )
            )

    conn.commit()


if __name__ == "__main__":

    # easier to just remake the db every time
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)

    conn = sqlite3.connect(DB_PATH)

    conn.execute("PRAGMA foreign_keys = ON")

    init_db(conn)
    load_csv(conn, CSV_PATH)

    conn.close()

    print(f"database made: {DB_PATH}")