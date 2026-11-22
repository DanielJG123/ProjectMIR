"""Visual basic use with two concave polygons."""

from __future__ import annotations

import argparse
from pathlib import Path

from _example_support import output_directory, use_source_checkout

use_source_checkout()

from shapely import Polygon  # noqa: E402

from projectmir import find_largest_rectangle, plot_solution  # noqa: E402


def star_polygon() -> Polygon:
    """Return a four-pointed star: eight vertices, four of them reflex."""

    return Polygon([(0, 0), (4, 1), (8, 0), (7, 4), (8, 8), (4, 7), (0, 8), (1, 4)])


def concave_hexagon() -> Polygon:
    """Return an irregular hexagon with one reflex vertex."""

    return Polygon([(0, 0), (7, 1), (9, 6), (5, 4), (3, 8), (-1, 5)])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("output") / "visual_usage",
        help="directory for the generated SVG figures",
    )
    parser.add_argument("--show", action="store_true", help="open interactive figure windows")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    destination = output_directory(args.output)
    figures = []

    examples = (
        ("star polygon", star_polygon(), "01_star_polygon.svg"),
        ("concave hexagon", concave_hexagon(), "02_concave_hexagon.svg"),
    )
    for name, polygon, filename in examples:
        # This is the complete normal workflow: solve, then plot the result.
        result = find_largest_rectangle(polygon)
        if result is None:
            raise RuntimeError(f"{name} unexpectedly produced no rectangle")

        figure, axes = plot_solution(polygon, result)
        axes.set_title(
            f"{name.title()} — {result.classification}, "
            f"area {result.area:.3f}, {result.orientation_degrees:.1f}°"
        )
        figure.tight_layout()
        path = destination / filename
        figure.savefig(path, bbox_inches="tight")
        figures.append(figure)
        print(
            f"{name}: {len(polygon.exterior.coords) - 1} vertices; "
            f"{result.classification}, area {result.area:.6g}"
        )
        print(f"wrote {path.resolve()}")

    import matplotlib.pyplot as plt

    if args.show:
        plt.show()
    else:
        for figure in figures:
            plt.close(figure)


if __name__ == "__main__":
    main()
