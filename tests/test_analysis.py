"""
tests/test_analysis.py
Unit and integration tests for Parts 2, 3, and 4.

All tests use an in-memory SQLite database populated with deterministic
fixture data — no external files required.

Run with:
    pytest tests/test_analysis.py -v
"""

import math
import sqlite3

import pandas as pd
import pytest

# ---------------------------------------------------------------------------
# Import the modules under test.
# Adjust the import paths if your project uses a src/ layout.
# ---------------------------------------------------------------------------
from analyze_part2 import compute_frequency_table
from loblaw.stat_analyze import (
    load_filtered_frequencies,
    run_statistical_tests,
    POPULATIONS,
    ALPHA,
)
from loblaw.data_subset_analyze import (
    load_baseline_subset,
    samples_per_project,
    response_counts,
    gender_counts,
    avg_bcell_melanoma_male_responders,
)


# ===========================================================================
# Fixtures
# ===========================================================================

def _build_schema(conn: sqlite3.Connection) -> None:
    """Create the four tables that match the production schema."""
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS projects (
            project_id  INTEGER PRIMARY KEY AUTOINCREMENT,
            name        TEXT NOT NULL UNIQUE
        );

        CREATE TABLE IF NOT EXISTS subjects (
            subject_id  TEXT PRIMARY KEY,
            project_id  INTEGER NOT NULL REFERENCES projects(project_id),
            condition   TEXT,
            age         INTEGER,
            sex         TEXT,
            treatment   TEXT,
            response    TEXT
        );

        CREATE TABLE IF NOT EXISTS samples (
            sample_id                   TEXT PRIMARY KEY,
            subject_id                  TEXT NOT NULL REFERENCES subjects(subject_id),
            sample_type                 TEXT,
            time_from_treatment_start   INTEGER
        );

        CREATE TABLE IF NOT EXISTS cell_counts (
            sample_id   TEXT PRIMARY KEY REFERENCES samples(sample_id),
            b_cell      INTEGER,
            cd8_t_cell  INTEGER,
            cd4_t_cell  INTEGER,
            nk_cell     INTEGER,
            monocyte    INTEGER
        );
    """)


def _seed(conn: sqlite3.Connection) -> None:
    """
    Insert a small, fully deterministic dataset that exercises every
    code path tested below.

    Layout
    ------
    projects  : prj1, prj2
    subjects  :
        sbj001  prj1  melanoma  M  miraclib  yes
        sbj002  prj1  melanoma  F  miraclib  no
        sbj003  prj2  melanoma  M  miraclib  yes
        sbj004  prj2  melanoma  M  miraclib  no
        sbj005  prj1  nsclc     M  other     yes   ← must be excluded by filters

    samples / cell_counts  (time=0 unless noted):
        smp001  sbj001  PBMC  t=0   b=100  cd8=200  cd4=300  nk=50   mono=350  total=1000
        smp002  sbj001  PBMC  t=7   b=150  cd8=250  cd4=350  nk=60   mono=190  (excluded: t≠0)
        smp003  sbj002  PBMC  t=0   b=200  cd8=100  cd4=200  nk=100  mono=400  total=1000
        smp004  sbj003  PBMC  t=0   b=300  cd8=150  cd4=250  nk=80   mono=220  total=1000
        smp005  sbj004  PBMC  t=0   b=50   cd8=300  cd4=400  nk=120  mono=130  total=1000
        smp006  sbj005  PBMC  t=0   b=500  cd8=100  cd4=100  nk=100  mono=200  (excluded: not melanoma/miraclib)
        smp007  sbj001  WB    t=0   b=200  cd8=300  cd4=200  nk=50   mono=250  (excluded: WB)
    """
    conn.executescript("""
        INSERT INTO projects (name) VALUES ('prj1'), ('prj2');

        INSERT INTO subjects VALUES
            ('sbj001', 1, 'melanoma', 45, 'M', 'miraclib', 'yes'),
            ('sbj002', 1, 'melanoma', 52, 'F', 'miraclib', 'no'),
            ('sbj003', 2, 'melanoma', 60, 'M', 'miraclib', 'yes'),
            ('sbj004', 2, 'melanoma', 38, 'M', 'miraclib', 'no'),
            ('sbj005', 1, 'nsclc',    50, 'M', 'other',    'yes');

        INSERT INTO samples VALUES
            ('smp001', 'sbj001', 'PBMC', 0),
            ('smp002', 'sbj001', 'PBMC', 7),
            ('smp003', 'sbj002', 'PBMC', 0),
            ('smp004', 'sbj003', 'PBMC', 0),
            ('smp005', 'sbj004', 'PBMC', 0),
            ('smp006', 'sbj005', 'PBMC', 0),
            ('smp007', 'sbj001', 'WB',   0);

        INSERT INTO cell_counts VALUES
            ('smp001', 100, 200, 300,  50, 350),
            ('smp002', 150, 250, 350,  60, 190),
            ('smp003', 200, 100, 200, 100, 400),
            ('smp004', 300, 150, 250,  80, 220),
            ('smp005',  50, 300, 400, 120, 130),
            ('smp006', 500, 100, 100, 100, 200),
            ('smp007', 200, 300, 200,  50, 250);
    """)


@pytest.fixture()
def conn():
    """Provide a fresh in-memory DB for every test."""
    c = sqlite3.connect(":memory:")
    _build_schema(c)
    _seed(c)
    yield c
    c.close()


# ===========================================================================
# Part 2 — compute_frequency_table
# ===========================================================================

class TestPart2FrequencyTable:

    def test_output_columns(self, conn):
        df = compute_frequency_table(conn)
        assert list(df.columns) == ["sample", "total_count", "population", "count", "percentage"]

    def test_row_count(self, conn):
        """7 samples × 5 populations = 35 rows."""
        df = compute_frequency_table(conn)
        assert len(df) == 35

    def test_all_populations_present(self, conn):
        df = compute_frequency_table(conn)
        assert set(df["population"].unique()) == set(POPULATIONS)

    def test_total_count_correct(self, conn):
        df = compute_frequency_table(conn)
        # smp001: 100+200+300+50+350 = 1000
        row = df[(df["sample"] == "smp001") & (df["population"] == "b_cell")].iloc[0]
        assert row["total_count"] == 1000

    def test_count_correct(self, conn):
        df = compute_frequency_table(conn)
        row = df[(df["sample"] == "smp001") & (df["population"] == "b_cell")].iloc[0]
        assert row["count"] == 100

    def test_percentage_correct(self, conn):
        df = compute_frequency_table(conn)
        # b_cell for smp001: 100/1000*100 = 10.0
        row = df[(df["sample"] == "smp001") & (df["population"] == "b_cell")].iloc[0]
        assert math.isclose(row["percentage"], 10.0, abs_tol=1e-3)

    def test_percentages_sum_to_100_per_sample(self, conn):
        df = compute_frequency_table(conn)
        for sample_id, grp in df.groupby("sample"):
            assert math.isclose(grp["percentage"].sum(), 100.0, abs_tol=1e-2), \
                f"Percentages don't sum to 100 for sample {sample_id}"

    def test_no_null_values(self, conn):
        df = compute_frequency_table(conn)
        assert not df.isnull().any().any()

    def test_sorted_by_sample_then_population(self, conn):
        df = compute_frequency_table(conn)
        expected = df.sort_values(["sample", "population"]).reset_index(drop=True)
        pd.testing.assert_frame_equal(df.reset_index(drop=True), expected)


# ===========================================================================
# Part 3 — load_filtered_frequencies & run_statistical_tests
# ===========================================================================

class TestPart3FilteredFrequencies:

    def test_only_melanoma_miraclib_pbmc(self, conn):
        df = load_filtered_frequencies(conn)
        # smp006 (nsclc/other) and smp007 (WB) must be absent
        assert "smp006" not in df["sample"].values
        assert "smp007" not in df["sample"].values

    def test_only_t0_and_non_t0_both_included(self, conn):
        """Part 3 does NOT filter by time — all PBMC melanoma miraclib included."""
        df = load_filtered_frequencies(conn)
        # smp002 is time=7 but is still melanoma/miraclib/PBMC → should be included
        assert "smp002" in df["sample"].values

    def test_response_column_present(self, conn):
        df = load_filtered_frequencies(conn)
        assert "response" in df.columns

    def test_percentage_columns_exist(self, conn):
        df = load_filtered_frequencies(conn)
        for pop in POPULATIONS:
            assert f"{pop}_pct" in df.columns

    def test_percentage_values_in_range(self, conn):
        df = load_filtered_frequencies(conn)
        for pop in POPULATIONS:
            col = f"{pop}_pct"
            assert (df[col] >= 0).all() and (df[col] <= 100).all()

    def test_pct_sum_approx_100_per_row(self, conn):
        df = load_filtered_frequencies(conn)
        pct_sum = df[[f"{p}_pct" for p in POPULATIONS]].sum(axis=1)
        assert (pct_sum - 100).abs().lt(1e-6).all()


class TestPart3StatisticalTests:

    def test_output_columns(self, conn):
        df  = load_filtered_frequencies(conn)
        out = run_statistical_tests(df)
        required = {
            "population", "n_responders", "n_non_responders",
            "mean_responders", "mean_non_responders",
            "median_responders", "median_non_responders",
            "u_statistic", "p_value", "significant",
        }
        assert required.issubset(set(out.columns))

    def test_one_row_per_population(self, conn):
        df  = load_filtered_frequencies(conn)
        out = run_statistical_tests(df)
        assert len(out) == len(POPULATIONS)
        assert set(out["population"]) == set(POPULATIONS)

    def test_p_values_in_valid_range(self, conn):
        df  = load_filtered_frequencies(conn)
        out = run_statistical_tests(df)
        assert (out["p_value"] >= 0).all() and (out["p_value"] <= 1).all()

    def test_significant_flag_matches_alpha(self, conn):
        df  = load_filtered_frequencies(conn)
        out = run_statistical_tests(df)
        for _, row in out.iterrows():
            assert row["significant"] == (row["p_value"] < ALPHA)

    def test_sample_counts_non_zero(self, conn):
        df  = load_filtered_frequencies(conn)
        out = run_statistical_tests(df)
        assert (out["n_responders"]  > 0).all()
        assert (out["n_non_responders"] > 0).all()


# ===========================================================================
# Part 4 — load_baseline_subset and aggregate helpers
# ===========================================================================

class TestPart4BaselineSubset:

    def test_only_time0(self, conn):
        df = load_baseline_subset(conn)
        # smp002 is time=7 and must be excluded
        assert "smp002" not in df["sample_id"].values

    def test_only_pbmc(self, conn):
        df = load_baseline_subset(conn)
        assert "smp007" not in df["sample_id"].values   # WB sample

    def test_only_melanoma_miraclib(self, conn):
        df = load_baseline_subset(conn)
        assert "smp006" not in df["sample_id"].values   # nsclc/other

    def test_expected_samples_present(self, conn):
        df = load_baseline_subset(conn)
        assert set(df["sample_id"]) == {"smp001", "smp003", "smp004", "smp005"}

    def test_columns_include_b_cell(self, conn):
        df = load_baseline_subset(conn)
        assert "b_cell" in df.columns


class TestPart4SamplesPerProject:

    def test_returns_all_projects(self, conn):
        df  = load_baseline_subset(conn)
        out = samples_per_project(df)
        assert set(out["project"]) == {"prj1", "prj2"}

    def test_correct_counts(self, conn):
        """prj1 has smp001, smp003 (sbj001 & sbj002); prj2 has smp004, smp005."""
        df  = load_baseline_subset(conn)
        out = samples_per_project(df).set_index("project")
        assert out.loc["prj1", "sample_count"] == 2
        assert out.loc["prj2", "sample_count"] == 2


class TestPart4ResponseCounts:

    def test_columns(self, conn):
        df  = load_baseline_subset(conn)
        out = response_counts(df)
        assert "response_status" in out.columns
        assert "subject_count"   in out.columns

    def test_counts_unique_subjects(self, conn):
        """
        Baseline PBMC melanoma miraclib subjects:
          yes → sbj001, sbj003  (2)
          no  → sbj002, sbj004  (2)
        """
        df  = load_baseline_subset(conn)
        out = response_counts(df).set_index("response_status")
        assert out.loc["yes", "subject_count"] == 2
        assert out.loc["no",  "subject_count"] == 2


class TestPart4GenderCounts:

    def test_columns(self, conn):
        df  = load_baseline_subset(conn)
        out = gender_counts(df)
        assert "sex"           in out.columns
        assert "subject_count" in out.columns

    def test_correct_counts(self, conn):
        """
        Unique subjects in baseline subset:
          M → sbj001, sbj003, sbj004 (3)
          F → sbj002              (1)
        """
        df  = load_baseline_subset(conn)
        out = gender_counts(df).set_index("sex")
        assert out.loc["M", "subject_count"] == 3
        assert out.loc["F", "subject_count"] == 1


class TestPart4AvgBCell:

    def test_correct_value(self, conn):
        """
        Melanoma male responders at time=0:
          smp001 (sbj001, M, yes): b_cell = 100
          smp004 (sbj003, M, yes): b_cell = 300
          average = (100 + 300) / 2 = 200.00
        """
        df  = load_baseline_subset(conn)
        avg = avg_bcell_melanoma_male_responders(df)
        assert math.isclose(avg, 200.00, abs_tol=0.005)

    def test_returns_two_decimal_precision(self, conn):
        df  = load_baseline_subset(conn)
        avg = avg_bcell_melanoma_male_responders(df)
        # round(x, 2) should return the same value
        assert avg == round(avg, 2)

    def test_raises_when_no_matching_rows(self):
        """If the subset is empty, the function should raise, not return NaN."""
        empty = pd.DataFrame(columns=["subject_id", "sex", "response", "b_cell",
                                       "sample_id", "project"])
        with pytest.raises((ValueError, ZeroDivisionError)):
            avg_bcell_melanoma_male_responders(empty)