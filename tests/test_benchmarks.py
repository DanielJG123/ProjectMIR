from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from benchmarks.families import FAMILIES, make_polygon, vertex_count
from benchmarks.plot_benchmarks import main as plot_main
from benchmarks.plot_benchmarks import _median_total_work
from benchmarks.run_benchmarks import main as benchmark_main
from benchmarks.run_benchmarks import build_parser


REPOSITORY = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("family", FAMILIES)
def test_benchmark_families_are_deterministic_valid_and_grow(family):
    small = make_polygon(family, 6, seed=42)
    repeated = make_polygon(family, 6, seed=42)
    large = make_polygon(family, 12, seed=42)

    assert small.is_valid and large.is_valid
    assert small.equals_exact(repeated, tolerance=0.0)
    assert vertex_count(large) > vertex_count(small)


def test_benchmark_and_plot_pipeline_smoke(tmp_path, capsys):
    output = tmp_path / "benchmark.csv"
    benchmark_main(
        [
            "--families", "random_concave",
            "--sizes", "5",
            "--repeats", "1",
            "--output", str(output),
        ]
    )

    with output.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    metadata = json.loads(output.with_suffix(".json").read_text(encoding="utf-8"))

    assert len(rows) == 8
    assert rows[0]["measurement"] == "maximum_only"
    combined = rows[1]
    assert combined["measurement"] == "combined_candidate_enumeration"
    isolated = {row["rectangle_type"]: row for row in rows[2:]}
    assert isolated.keys() == set("ABCDEF")
    assert all(float(row["runtime_seconds"]) >= 0.0 for row in rows)
    assert metadata["schema_version"] == 5
    assert metadata["solver_engine"] == "exact_maintained_staircase"
    assert metadata["solver_options"] == {}
    for removed in ("maximum_iterations", "uniform_orientation_seeds", "relative_tolerance", "holes"):
        assert removed not in rows[0]
    assert "Do not sum isolated" in metadata["timing_note"]

    # Shared work is counted once; isolated B--F profiles each repeat it,
    # because every B--F request runs the whole B--F producer closure.
    assert int(combined["reflex_vertex_count"]) > 0
    assert int(combined["event_count"]) > 0
    assert int(combined["candidate_tests"]) == (
        int(isolated["A"]["candidate_tests"]) + int(isolated["F"]["candidate_tests"])
    )
    assert int(combined["contact_signature_evaluations"]) == int(
        isolated["F"]["contact_signature_evaluations"]
    ) > 0
    assert sum(int(row["contact_signature_evaluations"]) for row in isolated.values()) == (
        5 * int(combined["contact_signature_evaluations"])
    )
    assert int(combined["unique_candidates"]) == sum(
        int(row["unique_candidates"]) for row in isolated.values()
    )
    work = _median_total_work(rows, ("event_count", "candidate_tests"))
    assert work[("random_concave", 5, "event_count")] == int(combined["event_count"])
    assert work[("random_concave", 5, "candidate_tests")] == int(combined["candidate_tests"])

    progress = capsys.readouterr().out
    assert "Benchmark plan:" in progress
    assert "[1/8] repeat 1/1: maximum-only search" in progress
    assert "[2/8] repeat 1/1: combined candidate profile" in progress
    assert "[8/8] repeat 1/1: profile Type F" in progress
    assert "rough ETA" in progress

    plots = tmp_path / "plots"
    plot_main([str(output), "--output-dir", str(plots)])
    assert {path.name for path in plots.glob("*.svg")} == {
        "runtime.svg", "type_cost.svg", "candidate_tests.svg", "search_work.svg"
    }


def test_benchmark_runner_supports_direct_execution(tmp_path):
    environment = os.environ.copy()
    environment.pop("PYTHONPATH", None)
    result = subprocess.run(
        [sys.executable, str(REPOSITORY / "benchmarks" / "run_benchmarks.py"), "--help"],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "--sizes" in result.stdout
    assert "--relative-tolerance" not in result.stdout
    assert "--maximum-iterations" not in result.stdout
    assert "--orientation-seeds" not in result.stdout


@pytest.mark.parametrize("flag", ["--maximum-iterations", "--orientation-seeds", "--relative-tolerance"])
def test_benchmark_rejects_removed_sampling_flags(flag, capsys):
    with pytest.raises(SystemExit) as error:
        build_parser().parse_args([flag, "10"])
    assert error.value.code == 2
    assert f"unrecognized arguments: {flag}" in capsys.readouterr().err
