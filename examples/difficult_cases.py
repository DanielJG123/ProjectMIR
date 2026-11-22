"""Diagnostics for winding, redundant vertices, unsupported and invalid inputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from _example_support import print_table, use_source_checkout

use_source_checkout()

from shapely import Polygon  # noqa: E402

from projectmir import find_largest_rectangle  # noqa: E402


def cases() -> list[tuple[str, Any, dict[str, Any]]]:
    return [
        ("clockwise ring", [(0, 4), (4, 4), (4, 0), (0, 0)], {}),
        (
            "duplicates + collinear",
            [(0, 0), (2, 0), (4, 0), (4, 2), (4, 4), (0, 4), (0, 0)],
            {},
        ),
        (
            "polygon with hole (unsupported)",
            Polygon(
                [(0, 0), (8, 0), (8, 8), (0, 8)],
                [[(3, 3), (3, 5), (5, 5), (5, 3)]],
            ),
            {},
        ),
        (
            "three collinear vertices",
            [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)],
            {},
        ),
        ("thin near-collinear", [(0, 0), (10, 0), (10, 1e-5), (6, 2e-5), (0, 1e-5)], {}),
        ("self-intersection", [(0, 0), (2, 2), (0, 2), (2, 0)], {}),
        ("non-finite coordinate", [(0, 0), (2, 0), (float("nan"), 2)], {}),
        ("too few vertices", [(0, 0), (1, 0)], {}),
    ]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, help="also write machine-readable diagnostics")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    records: list[dict[str, Any]] = []
    for name, polygon, case_options in cases():
        try:
            result = find_largest_rectangle(polygon, **case_options)
        except (TypeError, ValueError) as error:
            records.append({"case": name, "status": "rejected", "detail": str(error)})
            continue

        if result is None:
            records.append(
                {
                    "case": name,
                    "status": "no candidate",
                    "detail": "no extremal rectangle of an enabled type",
                }
            )
            continue
        container = polygon if isinstance(polygon, Polygon) else Polygon(polygon)
        scale = max(container.bounds[2] - container.bounds[0], container.bounds[3] - container.bounds[1])
        # The solver is exact; this check only allows for rounding the output.
        covered = container.buffer(scale * 1e-12).covers(result.geometry)
        status = "solved" if covered else "warning"
        coverage_note = str(covered) if covered else "False (please report this input)"
        records.append(
            {
                "case": name,
                "status": status,
                "detail": (
                    f"{result.classification}; area={result.area:.6g}; "
                    f"angle={result.orientation_degrees:.2f}°; covered={coverage_note}"
                ),
            }
        )

    print_table(
        ("case", "status", "diagnostic"),
        ((record["case"], record["status"], record["detail"]) for record in records),
    )
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(records, indent=2, allow_nan=False), encoding="utf-8")
        print(f"\nwrote {args.json.resolve()}")


if __name__ == "__main__":
    main()
