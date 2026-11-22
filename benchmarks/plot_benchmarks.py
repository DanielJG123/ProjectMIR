"""Create report-ready SVG plots from ProjectMIR benchmark CSV data."""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _median_series(rows, measurement: str, value_field: str, by_type: bool = False):
    groups: dict[tuple[str, int, str], list[float]] = defaultdict(list)
    for row in rows:
        if row["measurement"] != measurement or row[value_field] == "":
            continue
        label = row["rectangle_type"] if by_type else ""
        groups[(row["family"], int(row["actual_vertices"]), label)].append(
            float(row[value_field])
        )
    return {key: statistics.median(values) for key, values in groups.items()}


def _median_total_work(
    rows,
    value_fields: tuple[str, ...],
    measurement: str = "combined_candidate_enumeration",
):
    per_run: dict[tuple[str, int, int, str], float] = defaultdict(float)
    for row in rows:
        if row["measurement"] != measurement:
            continue
        for field in value_fields:
            if row.get(field, "") != "":
                per_run[
                    (row["family"], int(row["actual_vertices"]), int(row["repeat"]), field)
                ] += float(row[field])
    groups: dict[tuple[str, int, str], list[float]] = defaultdict(list)
    for (family, vertices, _repeat, field), value in per_run.items():
        groups[(family, vertices, field)].append(value)
    return {key: statistics.median(values) for key, values in groups.items()}


def _line_plot(series, output: Path, ylabel: str, title: str, log_y: bool = False) -> None:
    import matplotlib

    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7.2, 4.5), constrained_layout=True)
    labels = sorted({(family, rectangle_type) for family, _, rectangle_type in series})
    for family, rectangle_type in labels:
        points = sorted(
            (vertices, value)
            for (item_family, vertices, item_type), value in series.items()
            if item_family == family and item_type == rectangle_type
        )
        label = family if not rectangle_type else f"{family} / {rectangle_type}"
        axis.plot([point[0] for point in points], [point[1] for point in points], "o-", label=label)
    axis.set(xlabel="actual polygon vertices", ylabel=ylabel, title=title)
    if log_y and all(value > 0 for value in series.values()):
        axis.set_yscale("log")
    axis.grid(alpha=0.25)
    axis.legend(fontsize="small", ncols=2)
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, format="svg")
    plt.close(figure)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("benchmarks/results/plots"))
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    rows = _read(args.csv)
    if not rows:
        raise SystemExit("benchmark CSV contains no rows")
    has_shared_profile = any(
        row["measurement"] == "combined_candidate_enumeration" for row in rows
    )
    if has_shared_profile:
        fields = ("event_count", "candidate_tests", "contact_signature_evaluations", "unique_candidates")
        work_series = _median_total_work(
            rows,
            fields,
        )
        work_label = "count in one shared A--F search"
        work_title = "Actual shared search work and type-labelled candidates"
    else:
        # Schema 1 recorded only independent class runs. Keep old datasets
        # readable, but do not present those repeated costs as shared execution.
        work_series = _median_total_work(
            rows,
            ("event_count", "staircase_snapshots", "unique_candidates"),
            measurement="candidate_enumeration",
        )
        work_label = "sum of independent A--F runs (legacy data)"
        work_title = "Legacy isolated work; not combined search cost"
    plots = [
        (
            _median_series(rows, "maximum_only", "runtime_seconds"),
            "runtime.svg",
            "median runtime (seconds)",
            "End-to-end largest-rectangle runtime",
            True,
        ),
        (
            _median_series(rows, "candidate_enumeration", "runtime_seconds", True),
            "type_cost.svg",
            "median enumeration time (seconds)",
            "Isolated candidate-enumeration cost by contact type",
            True,
        ),
        (
            _median_series(rows, "candidate_enumeration", "candidate_tests", True),
            "candidate_tests.svg",
            "candidate tests",
            "Isolated search work by contact type",
            True,
        ),
        (
            work_series,
            "search_work.svg",
            work_label,
            work_title,
            True,
        ),
    ]
    for series, filename, ylabel, title, log_y in plots:
        _line_plot(series, args.output_dir / filename, ylabel, title, log_y)
    print(f"wrote {len(plots)} SVG plots to {args.output_dir}")


if __name__ == "__main__":
    main()
