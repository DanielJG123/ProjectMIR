"""Generate an interactive rotating double-staircase trace."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from _example_support import strongly_concave_polygon, use_source_checkout

use_source_checkout()

from projectmir import event_map, plot_double_staircase, write_staircase_viewer  # noqa: E402


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("staircase_viewer.html"),
    )
    parser.add_argument("--frames", type=int, default=181)
    parser.add_argument(
        "--snapshot",
        type=Path,
        help="also write a static SVG snapshot at 15 degrees",
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    polygon = strongly_concave_polygon()
    source = (0, 2)  # reflex vertex (4, 2)

    mapping = event_map(polygon)
    events = mapping.events_for(*source)
    counts = Counter(event.kind.name.lower() for event in events)
    print(f"source ring {source[0]}, vertex {source[1]}: {len(events)} critical events")
    print(", ".join(f"{kind}={count}" for kind, count in sorted(counts.items())))

    output = write_staircase_viewer(
        polygon,
        args.output,
        frames=args.frames,
        source_vertices=[source],
    )
    print(f"wrote {output.resolve()}")

    if args.snapshot:
        figure, _ = plot_double_staircase(
            polygon,
            source_vertex=source,
            orientation=15 * 3.141592653589793 / 180,
        )
        args.snapshot.parent.mkdir(parents=True, exist_ok=True)
        figure.tight_layout()
        figure.savefig(args.snapshot, bbox_inches="tight")
        print(f"wrote {args.snapshot.resolve()}")


if __name__ == "__main__":
    main()
