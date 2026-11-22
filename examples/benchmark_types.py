"""Reproducible timing comparison of Types A--F and the combined solver."""

from __future__ import annotations

import argparse
import csv
import platform
import statistics
import sys
from pathlib import Path
from time import perf_counter

from _example_support import print_table, use_source_checkout

use_source_checkout()

from projectmir import (  # noqa: E402
    largest_rectangle,
    largest_type_a,
    largest_type_b,
    largest_type_c,
    largest_type_d,
    largest_type_e,
    largest_type_f,
    random_polygon,
)


ALGORITHMS = {
    "A": largest_type_a,
    "B": largest_type_b,
    "C": largest_type_c,
    "D": largest_type_d,
    "E": largest_type_e,
    "F": largest_type_f,
    "all": largest_rectangle,
}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vertices", type=int, nargs="+", default=[5, 6])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--csv", type=Path, help="write the raw comparison table")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    if args.repeats < 1 or any(vertices < 3 for vertices in args.vertices):
        raise SystemExit("repeats must be positive and every vertex count at least 3")

    records = []
    for vertices in args.vertices:
        polygon_seed = 10_000 + vertices
        polygon = random_polygon(
            vertices,
            min_radius=4.0,
            max_radius=10.0,
            seed=polygon_seed,
        )
        for name, algorithm in ALGORITHMS.items():
            durations = []
            result = None
            for _ in range(args.repeats):
                started = perf_counter()
                result = algorithm(polygon)
                durations.append(perf_counter() - started)
            records.append(
                {
                    "vertices": vertices,
                    "polygon_seed": polygon_seed,
                    "algorithm": name,
                    "median_seconds": statistics.median(durations),
                    "minimum_seconds": min(durations),
                    "area": None if result is None else result.area,
                }
            )

    print(f"Python {sys.version.split()[0]} | {platform.platform()}")
    print(
        "solver: algebraic contact enumeration; "
        f"repeats={args.repeats}"
    )
    print("These are implementation timings, not a fit of the paper's asymptotic bound.\n")
    print_table(
        ("vertices", "seed", "algorithm", "median (s)", "minimum (s)", "area"),
        (
            (
                record["vertices"],
                record["polygon_seed"],
                record["algorithm"],
                f"{record['median_seconds']:.6f}",
                f"{record['minimum_seconds']:.6f}",
                "-" if record["area"] is None else f"{record['area']:.6g}",
            )
            for record in records
        ),
    )

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=records[0].keys())
            writer.writeheader()
            writer.writerows(records)
        print(f"\nwrote {args.csv.resolve()}")


if __name__ == "__main__":
    main()
