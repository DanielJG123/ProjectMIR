"""Shared, non-example utilities for the focused example suite."""

from __future__ import annotations

import sys
from importlib.util import find_spec
from pathlib import Path
from typing import Iterable, Sequence


REPOSITORY = Path(__file__).resolve().parents[1]


def use_source_checkout() -> None:
    """Use local sources only when no installed native package is available."""

    try:
        if find_spec("projectmir._rectangles") is not None:
            return
    except ModuleNotFoundError:
        pass
    source = str(REPOSITORY / "src")
    if source not in sys.path:
        sys.path.insert(0, source)


def output_directory(path: str | Path) -> Path:
    result = Path(path)
    result.mkdir(parents=True, exist_ok=True)
    return result


def print_table(headers: Sequence[str], rows: Iterable[Sequence[object]]) -> None:
    values = [[str(value) for value in row] for row in rows]
    widths = [len(header) for header in headers]
    for row in values:
        widths = [max(width, len(value)) for width, value in zip(widths, row)]
    format_row = lambda row: "  ".join(
        value.ljust(width) for value, width in zip(row, widths)
    )
    print(format_row(headers))
    print(format_row(["-" * width for width in widths]))
    for row in values:
        print(format_row(row))


def strongly_concave_polygon():
    """Return a deterministic heptagon with two clear reflex vertices.

    Its extremal rectangles include every contact class B--F.
    """

    from shapely import Polygon

    return Polygon([(0, 0), (6, 0.5), (5, 3), (7, 6), (3, 5), (0, 7), (1, 3)])
