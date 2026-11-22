"""Study all extremal classes and contacts in a strongly concave polygon.

The generated SVG files are suitable for inclusion in an academic report.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from _example_support import (
    output_directory,
    print_table,
    strongly_concave_polygon,
    use_source_checkout,
)

use_source_checkout()

from projectmir import (  # noqa: E402
    RectangleType,
    inspect_extremal_rectangles,
    plot_candidate_contacts,
    plot_extremal_candidates,
    plot_solution,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("output") / "concave_study",
        help="directory for report-ready SVG figures",
    )
    parser.add_argument("--show", action="store_true", help="open interactive figure windows")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    polygon = strongly_concave_polygon()
    candidates = inspect_extremal_rectangles(polygon)
    if not candidates:
        raise RuntimeError("the study polygon unexpectedly produced no candidates")
    # We need all candidates for the figures, so reuse this one search for
    # the overall and per-type maxima instead of enumerating three times.
    # Answer-only applications can simply call find_largest_rectangle().
    solution = max(candidates, key=lambda candidate: candidate.area)
    largest_by_type = {}
    for candidate in candidates:
        previous = largest_by_type.get(candidate.rectangle_type)
        if previous is None or candidate.area > previous.area:
            largest_by_type[candidate.rectangle_type] = candidate

    counts = Counter(candidate.rectangle_type for candidate in candidates)
    scale = max(
        polygon.bounds[2] - polygon.bounds[0],
        polygon.bounds[3] - polygon.bounds[1],
    )
    rows = []
    for rectangle_type, candidate in largest_by_type.items():
        rows.append(
            (
                rectangle_type.value,
                counts[rectangle_type],
                f"{candidate.area:.6g}",
                f"{candidate.orientation_degrees:.2f}",
                len(candidate.contacts),
                polygon.buffer(scale * 1e-8).covers(candidate.geometry),
            )
        )
    print("Strongly concave heptagon: largest candidate and diagnostics by type")
    print_table(
        ("type", "candidates", "largest area", "angle (deg)", "contacts", "covered"),
        rows,
    )
    print(f"\nglobal maximum: {solution.classification}, area {solution.area:.6g}")

    destination = output_directory(args.output)
    figures = []
    figure, _ = plot_solution(polygon, solution)
    figures.append((figure, destination / "01_global_maximum.svg"))
    figure, _ = plot_extremal_candidates(
        polygon,
        candidates,
        separate_by_type=True,
        labels="largest",
        show_contacts="largest",
    )
    figures.append((figure, destination / "02_candidates_by_type.svg"))

    # Type B is instructive here: reflex vertices support all four sides.
    type_b = largest_by_type.get(RectangleType.B)
    if type_b is not None:
        figure, _ = plot_candidate_contacts(polygon, type_b)
        figures.append((figure, destination / "03_type_b_contacts.svg"))

    for figure, path in figures:
        figure.tight_layout()
        figure.savefig(path, bbox_inches="tight")
        print(f"wrote {path.resolve()}")

    import matplotlib.pyplot as plt

    if args.show:
        plt.show()
    else:
        for figure, _ in figures:
            plt.close(figure)


if __name__ == "__main__":
    main()
