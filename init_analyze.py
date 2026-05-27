"""
init_analyze.py — Pipeline orchestrator for Loblaw Bio Clinical Trial Analysis
Runs Parts 2–4 sequentially, reporting success/failure for each step.
"""

import sys
import time
import traceback
from pathlib import Path

# ── ANSI colours ──────────────────────────────────────────────────────────────
GREEN  = "\033[92m"
RED    = "\033[91m"
YELLOW = "\033[93m"
CYAN   = "\033[96m"
BOLD   = "\033[1m"
RESET  = "\033[0m"

def banner(text: str) -> None:
    width = 60
    print(f"\n{CYAN}{BOLD}{'─' * width}")
    print(f"  {text}")
    print(f"{'─' * width}{RESET}")

def ok(msg: str) -> None:
    print(f"  {GREEN}✓{RESET}  {msg}")

def fail(msg: str) -> None:
    print(f"  {RED}✗{RESET}  {msg}")

def warn(msg: str) -> None:
    print(f"  {YELLOW}⚠{RESET}  {msg}")


def run_step(label: str, module_path: str, main_fn: str = "main") -> bool:
    """
    Import *module_path* and call *main_fn*().
    Returns True on success, False on failure.
    """
    banner(label)
    t0 = time.perf_counter()
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location("_step_module", module_path)
        mod  = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        if hasattr(mod, main_fn):
            getattr(mod, main_fn)()
        else:
            warn(f"No '{main_fn}()' found in {module_path} — module executed at import time.")

        elapsed = time.perf_counter() - t0
        ok(f"Completed in {elapsed:.2f}s")
        return True

    except Exception:
        elapsed = time.perf_counter() - t0
        fail(f"Failed after {elapsed:.2f}s")
        traceback.print_exc()
        return False


def check_db() -> bool:
    """Verify the SQLite database exists before running analysis."""
    db = Path("immune_data.db")
    if db.exists():
        ok(f"Database found: {db} ({db.stat().st_size:,} bytes)")
        return True
    fail("immune_data.db not found — run `python load_data.py` first.")
    return False


def check_outputs(expected: list[str]) -> None:
    """Log which expected output files were produced."""
    for path in expected:
        p = Path(path)
        if p.exists():
            ok(f"Output: {p.name} ({p.stat().st_size:,} bytes)")
        else:
            warn(f"Expected output not found: {path}")


def main() -> None:
    print(f"\n{BOLD}{CYAN}Loblaw Bio — Clinical Trial Immune Cell Analysis{RESET}")
    print(f"{CYAN}Pipeline Orchestrator (init_analyze.py){RESET}")

    steps = [
        {
            "label":    "Part 2 · Cell-frequency table",
            "module":   "analyze_part2.py",
            "fn":       "main",
            "outputs":  ["output_part2_cell_frequencies.csv"],
        },
        {
            "label":    "Part 3 · Statistical analysis (Mann-Whitney U)",
            "module":   "stat_analyze.py",
            "fn":       "main",
            "outputs":  ["output_part3_stats.csv", "output_part3_boxplot.png"],
        },
        {
            "label":    "Part 4 · Baseline subset analysis",
            "module":   "data_subset_analyze.py",
            "fn":       "main",
            "outputs":  [
                "output_part4_subset_summary.txt",       
                "output_part4_samples_per_project.csv",
                "output_part4_response_counts.csv",      
                "output_part4_gender_counts.csv",        
            ],
        },
    ]

    # ── Pre-flight ────────────────────────────────────────────────────────────
    banner("Pre-flight checks")
    if not check_db():
        sys.exit(1)

    results: dict[str, bool] = {}

    for step in steps:
        module_path = step["module"]
        if not Path(module_path).exists():
            banner(step["label"])
            fail(f"{module_path} not found — skipping.")
            results[step["label"]] = False
            continue

        success = run_step(step["label"], module_path, step["fn"])
        results[step["label"]] = success

        if success:
            check_outputs(step["outputs"])

    # ── Summary ───────────────────────────────────────────────────────────────
    banner("Pipeline summary")
    all_ok = True
    for label, success in results.items():
        if success:
            ok(label)
        else:
            fail(label)
            all_ok = False

    if all_ok:
        print(f"\n{GREEN}{BOLD}All steps completed successfully.{RESET}\n")
    else:
        print(f"\n{RED}{BOLD}One or more steps failed — see output above.{RESET}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()