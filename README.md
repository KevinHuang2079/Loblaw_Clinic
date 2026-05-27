# Loblaw Bio — Clinical Trial Immune Cell Analysis

This project analyzes immune cell population data from a melanoma clinical trial evaluating the drug candidate **miraclib**. It includes a data pipeline, statistical analysis, and an interactive dashboard.

## How to Run

```bash
make setup       # install dependencies
make pipeline    # load data and run all analyses
make dashboard   # start the dashboard at http://127.0.0.1:8050
```

Requires Python 3.9+ and pip. SQLite is built into Python — no separate install needed.

## Project Structure

```
.
├── load_data.py               # Part 1: initializes the database and loads cell-count.csv
├── analyze_part2.py           # Part 2: calculates per-sample cell population frequencies
├── stat_analyze.py            # Part 3: Mann-Whitney U tests + boxplot (responders vs non-responders)
├── data_subset_analyze.py     # Part 4: baseline cohort subset analysis
├── init_analyze.py            # orchestrates Parts 2-4 sequentially via make pipeline
├── dashboard.py               # interactive Flask + Plotly dashboard
├── tests/
│   ├── conftest.py
│   └── test_analysis.py       # 34 unit tests using an in-memory SQLite fixture
├── cell-count.csv             # raw input data
├── immune_data.db             # SQLite database (created by make pipeline)
├── requirements.txt
└── Makefile
```

Each script has a single responsibility and can be run independently. `init_analyze.py` is the orchestrator that `make pipeline` calls after `load_data.py` — it runs Parts 2 through 4 in order and reports pass/fail for each step with timing.

## Database Schema

The data is stored across four normalized tables:

```
projects
  project_id (PK)

subjects
  subject_id (PK)
  project_id (FK -> projects)
  condition, age, sex, treatment, response

samples
  sample_id (PK)
  subject_id (FK -> subjects)
  sample_type, time_from_treatment_start

cell_counts
  sample_id (FK -> samples)
  b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte
```

Subject-level attributes like treatment, response, and sex live in `subjects` rather than being repeated on every sample row. This means correcting a response label is a single update, not a bulk operation. Sample-level attributes like `sample_type` and `time_from_treatment_start` live in `samples` because they describe the observation, not the patient.

`cell_counts` is kept as its own table so the measurement payload stays separate from metadata. If a new assay type is added later (e.g. cytokine levels), it gets its own table without touching the existing schema.

At scale this design holds up well. With hundreds of projects and thousands of samples, adding indexes on `subjects(condition, treatment)` and `samples(sample_type, time_from_treatment_start)` covers the most common query patterns. If cell population types become variable across studies, `cell_counts` can be pivoted to a long format `(sample_id, population, count)` table. For concurrent writes or very large datasets, the schema migrates cleanly to PostgreSQL or maps to a star schema for analytics engines like DuckDB or Spark.

## Outputs

After running `make pipeline` the following files are created in the repo root:

| File | Description |
|---|---|
| `output_part2_cell_frequencies.csv` | Per-sample relative frequency of each cell population |
| `output_part3_stats.csv` | Mann-Whitney U p-values per population |
| `output_part3_boxplot.png` | Boxplot of responders vs non-responders per population |
| `output_part4_subset_summary.txt` | Full text report for the baseline cohort |
| `output_part4_samples_per_project.csv` | Baseline sample counts per project |
| `output_part4_response_counts.csv` | Responder and non-responder subject counts |
| `output_part4_gender_counts.csv` | Male and female subject counts |

## Dashboard

Run `make dashboard` and open `http://127.0.0.1:8050`. The dashboard has three tabs:

**Part 2 — Overview** shows total sample counts, average cell composition across all samples, and the top 10 samples by total cell count.

**Part 3 — Statistics** shows a boxplot comparing responders and non-responders for each cell population, a bar chart of p-values, and highlighted pills for any populations with a significant difference (p < 0.05, Mann-Whitney U).

**Part 4 — Baseline** shows sample counts per project, the responder/non-responder split, sex distribution, the average B-cell count for melanoma male responders at baseline, and the full text report.

All charts are generated live from `immune_data.db` with CSV fallback where available.

## Tests

```bash
pytest tests/test_analysis.py -v
```

34 tests covering all analysis functions. Uses an in-memory SQLite fixture so no database file is required to run them.