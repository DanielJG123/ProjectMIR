"""Command-line entry point for random polygon generation."""

from __future__ import annotations

import argparse
import json

from shapely.geometry import mapping

from .geometry import random_polygon


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Generate a random 2D polygon")
    parser.add_argument("--vertices", "-n", type=int, default=8)
    parser.add_argument("--center", nargs=2, type=float, metavar=("X", "Y"), default=(0, 0))
    parser.add_argument("--min-radius", type=float, default=1.0)
    parser.add_argument("--max-radius", type=float, default=10.0)
    parser.add_argument("--seed", type=int)
    parser.add_argument("--clockwise", action="store_true")
    parser.add_argument("--format", choices=("geojson", "wkt"), default="geojson")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    polygon = random_polygon(
        args.vertices,
        center=args.center,
        min_radius=args.min_radius,
        max_radius=args.max_radius,
        seed=args.seed,
        clockwise=args.clockwise,
    )
    print(polygon.wkt if args.format == "wkt" else json.dumps(mapping(polygon)))


if __name__ == "__main__":
    main()

