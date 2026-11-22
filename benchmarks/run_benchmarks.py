"""Run reproducible ProjectMIR scaling experiments and write tidy CSV data."""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import platform
import sys
import time
from pathlib import Path

# Permit running this repository tool directly from any working directory. An
# installed ProjectMIR package remains preferred; otherwise use this checkout's
# src/ tree, which contains the locally built extension during development.
REPOSITORY = Path(__file__).resolve().parents[1]
if importlib.util.find_spec("projectmir") is None:
    sys.path.insert(0, str(REPOSITORY / "src"))

from projectmir import (
    find_largest_rectangle,
    profile_combined_rectangle_search,
    profile_rectangle_search,
)

if __package__:
    from .families import FAMILIES, make_polygon, vertex_count
else:
    sys.path.insert(0, str(REPOSITORY))
    from benchmarks.families import FAMILIES, make_polygon, vertex_count


STAT_FIELDS = (
    "reflex_vertex_count",
    "convex_vertex_count",
    "event_count",
    "candidate_tests",
    "feasible_candidates",
    "contact_signature_evaluations",
    "matching_candidates",
    "unique_candidates",
    "staircase_snapshots",
)
FIELDNAMES = (
    "family",
    "requested_vertices",
    "actual_vertices",
    "repeat",
    "measurement",
    "rectangle_type",
    "runtime_seconds",
    "largest_area",
    *STAT_FIELDS,
    "seed",
)


def _comma_values(value: str) -> list[str]:
    return [part.strip() for part in value.split(",") if part.strip()]


def _format_duration(seconds: float) -> str:
    """Format an elapsed time or ETA compactly for terminal progress."""

    seconds = max(0.0, seconds)
    if seconds < 60:
        return f"{seconds:.1f}s"
    minutes, remaining_seconds = divmod(round(seconds), 60)
    if minutes < 60:
        return f"{minutes}m {remaining_seconds:02d}s"
    hours, remaining_minutes = divmod(minutes, 60)
    return f"{hours}h {remaining_minutes:02d}m"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--families", default=",".join(FAMILIES))
    parser.add_argument("--sizes", default="4,6,8")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20260920)
    parser.add_argument("--output", type=Path, default=Path("benchmarks/results/benchmark.csv"))
    parser.add_argument("--quiet", action="store_true", help="suppress progress messages")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    families = _comma_values(args.families)
    unknown = sorted(set(families) - FAMILIES.keys())
    if unknown:
        raise SystemExit(f"unknown families: {', '.join(unknown)}")
    try:
        sizes = [int(value) for value in _comma_values(args.sizes)]
    except ValueError as error:
        raise SystemExit("--sizes must be comma-separated integers") from error
    if not sizes or any(size < 4 for size in sizes):
        raise SystemExit("--sizes values must all be at least 4")
    if args.repeats < 1:
        raise SystemExit("--repeats must be at least 1")

    solver_options: dict[str, object] = {}
    rows: list[dict[str, object]] = []
    total_steps = len(families) * len(sizes) * args.repeats * 8
    completed_steps = 0
    run_started = time.perf_counter()

    def announce(message: str) -> None:
        if not args.quiet:
            print(message, flush=True)

    def finish_step(step_started: float) -> None:
        nonlocal completed_steps
        completed_steps += 1
        now = time.perf_counter()
        elapsed = now - run_started
        step_elapsed = now - step_started
        remaining = total_steps - completed_steps
        eta = elapsed / completed_steps * remaining if completed_steps else 0.0
        announce(
            f"    done in {_format_duration(step_elapsed)} | "
            f"elapsed {_format_duration(elapsed)} | rough ETA {_format_duration(eta)}"
        )

    announce(
        f"Benchmark plan: {len(families)} families x {len(sizes)} sizes x "
        f"{args.repeats} repeats = {total_steps} measured searches."
    )
    announce("ETA is based on completed searches; expect it to rise for larger polygons.")

    for family_index, family in enumerate(families, start=1):
        announce(f"\nFamily {family_index}/{len(families)}: {family}")
        for size_index, requested_size in enumerate(sizes, start=1):
            polygon = make_polygon(family, requested_size, args.seed)
            actual_vertices = vertex_count(polygon)
            announce(
                f"  Size {size_index}/{len(sizes)}: requested {requested_size}, "
                f"actual {actual_vertices} vertices"
            )
            common = {
                "family": family,
                "requested_vertices": requested_size,
                "actual_vertices": actual_vertices,
                "seed": args.seed,
            }
            for repeat in range(args.repeats):
                repeat_label = f"repeat {repeat + 1}/{args.repeats}"
                step_number = completed_steps + 1
                announce(
                    f"  [{step_number}/{total_steps}] {repeat_label}: "
                    "maximum-only search"
                )
                started = time.perf_counter()
                solution = find_largest_rectangle(polygon, **solver_options)
                elapsed = time.perf_counter() - started
                rows.append(
                    {
                        **common,
                        "repeat": repeat,
                        "measurement": "maximum_only",
                        "rectangle_type": solution.rectangle_type.value if solution else "",
                        "runtime_seconds": elapsed,
                        "largest_area": solution.area if solution else "",
                        **{field: "" for field in STAT_FIELDS},
                    }
                )
                finish_step(started)

                announce(
                    f"  [{completed_steps + 1}/{total_steps}] {repeat_label}: "
                    "combined candidate profile"
                )
                started = time.perf_counter()
                combined = profile_combined_rectangle_search(polygon, **solver_options)
                statistics = combined.statistics
                largest_area = max(
                    (profile.largest_area for profile in combined.types if profile.found),
                    default="",
                )
                rows.append(
                    {
                        **common,
                        "repeat": repeat,
                        "measurement": "combined_candidate_enumeration",
                        "rectangle_type": "",
                        "runtime_seconds": statistics.elapsed_seconds,
                        "largest_area": largest_area,
                        **{field: getattr(statistics, field) for field in STAT_FIELDS},
                    }
                )
                finish_step(started)

                for rectangle_type in "ABCDEF":
                    step_number = completed_steps + 1
                    announce(
                        f"  [{step_number}/{total_steps}] {repeat_label}: "
                        f"profile Type {rectangle_type}"
                    )
                    started = time.perf_counter()
                    profile, = profile_rectangle_search(
                        polygon, rectangle_type, **solver_options
                    )
                    statistics = profile.statistics
                    rows.append(
                        {
                            **common,
                            "repeat": repeat,
                            "measurement": "candidate_enumeration",
                            "rectangle_type": profile.rectangle_type.value,
                            "runtime_seconds": statistics.elapsed_seconds,
                            "largest_area": profile.largest_area if profile.found else "",
                            **{field: getattr(statistics, field) for field in STAT_FIELDS},
                        }
                    )
                    finish_step(started)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    metadata = {
        "schema_version": 5,
        "solver_engine": "exact_maintained_staircase",
        "solver_revision": "single_exact_solver_v1",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "command": [sys.executable, "-m", "benchmarks.run_benchmarks", *(argv or sys.argv[1:])],
        "platform": platform.platform(),
        "python": platform.python_version(),
        "families": families,
        "sizes": sizes,
        "repeats": args.repeats,
        "solver_options": solver_options,
        "timing_note": (
            "maximum_only is end-to-end normal API latency; "
            "combined_candidate_enumeration measures one shared A-F inspection; "
            "candidate_enumeration measures each type independently and repeats shared "
            "work. Profile timers include exact classification, deduplication and "
            "contact metadata. maximum_only may skip candidates that cannot win. "
            "Do not sum isolated type costs as the combined search cost."
        ),
    }
    metadata_path = args.output.with_suffix(".json")
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    announce(f"\nCompleted in {_format_duration(time.perf_counter() - run_started)}.")
    announce(f"Wrote {len(rows)} rows to {args.output}")
    announce(f"Wrote run metadata to {metadata_path}")


if __name__ == "__main__":
    main()
