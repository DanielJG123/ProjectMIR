from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path


REPOSITORY = Path(__file__).resolve().parents[1]


def run_example(name: str, *arguments: object, timeout: float = 180) -> str:
    # These are end-to-end geometry/figure checks, not runtime benchmarks.
    # Some examples intentionally execute several isolated class searches.
    environment = os.environ.copy()
    environment["MPLBACKEND"] = "Agg"
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    completed = subprocess.run(
        [sys.executable, str(REPOSITORY / "examples" / name), *(str(arg) for arg in arguments)],
        cwd=REPOSITORY,
        env=environment,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=True,
    )
    return completed.stdout


def test_basic_and_difficult_case_examples(tmp_path):
    basic = run_example("basic_usage.py")
    assert "area:           24" in basic
    assert "classification: Type F" in basic
    assert "contained:      True" in basic

    diagnostics_path = tmp_path / "diagnostics.json"
    diagnostics = run_example("difficult_cases.py", "--json", diagnostics_path)
    records = json.loads(diagnostics_path.read_text(encoding="utf-8"))
    assert "thin near-collinear" in diagnostics
    assert next(record for record in records if record["case"] == "thin near-collinear")["status"] == "solved"
    assert len(records) == 8
    assert next(record for record in records if record["case"] == "three collinear vertices")["status"] == "solved"
    # Hole, self-intersection, non-finite and too-few-vertex input.
    assert sum(record["status"] == "rejected" for record in records) == 4
    assert all(record["status"] in {"solved", "rejected"} for record in records)


def test_concave_study_writes_report_figures(tmp_path):
    output = tmp_path / "study"
    stdout = run_example("concave_study.py", "--output", output)

    assert "Strongly concave heptagon" in stdout
    assert all(f"\n{kind} " in stdout for kind in "BCDEF")
    assert {path.name for path in output.glob("*.svg")} == {
        "01_global_maximum.svg",
        "02_candidates_by_type.svg",
        "03_type_b_contacts.svg",
    }


def test_visual_usage_writes_both_figures(tmp_path):
    output = tmp_path / "visual_usage"
    # This checks generated geometry/figures, not a performance budget.
    stdout = run_example("visual_usage.py", "--output", output, timeout=600)

    assert "star polygon: 8 vertices" in stdout
    assert "concave hexagon: 6 vertices" in stdout
    figures = {path.name: path for path in output.glob("*.svg")}
    assert set(figures) == {
        "01_star_polygon.svg",
        "02_concave_hexagon.svg",
    }
    assert all(path.stat().st_size > 1_000 for path in figures.values())


def test_staircase_example_writes_trace_and_snapshot(tmp_path):
    html = tmp_path / "viewer.html"
    snapshot = tmp_path / "snapshot.svg"
    stdout = run_example(
        "staircase_viewer.py",
        "--frames",
        5,
        "--output",
        html,
        "--snapshot",
        snapshot,
    )

    assert "critical events" in stdout
    assert html.exists() and "eventTicks" in html.read_text(encoding="utf-8")
    assert snapshot.exists() and snapshot.stat().st_size > 1_000


def test_benchmark_example_writes_one_row_per_algorithm(tmp_path):
    output = tmp_path / "benchmark.csv"
    stdout = run_example(
        "benchmark_types.py",
        "--vertices",
        5,
        "--repeats",
        1,
        "--csv",
        output,
    )
    with output.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))

    assert "not a fit of the paper's asymptotic bound" in stdout
    assert {row["algorithm"] for row in rows} == {"A", "B", "C", "D", "E", "F", "all"}
    assert {row["polygon_seed"] for row in rows} == {"10005"}
