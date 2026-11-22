"""Explanatory visualisations for rectangle candidates and paper structures.

Matplotlib is imported lazily so the core solver remains usable without the
optional ``plot`` dependency.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from typing import Any, Literal, Unpack

from shapely.geometry import Polygon as ShapelyPolygon
from shapely.geometry.polygon import orient

from .rectangles import (
    ContactKind,
    ExtremalRectangleResult,
    PolygonInput,
    RectangleResult,
    RectangleType,
    SolverOptionsDict,
    _validated_polygon,
    find_largest_rectangle,
    inspect_extremal_rectangles,
)
from .staircases import double_staircase


TYPE_COLORS: Mapping[RectangleType, str] = {
    RectangleType.A: "#0072B2",
    RectangleType.B: "#E69F00",
    RectangleType.C: "#009E73",
    RectangleType.D: "#CC79A7",
    RectangleType.E: "#D55E00",
    RectangleType.F: "#56B4E9",
}
"""Color-blind-friendly colors used consistently for Types A--F."""


def _matplotlib():
    try:
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.patches import PathPatch, Polygon as PolygonPatch
        from matplotlib.path import Path
    except ImportError as error:  # pragma: no cover - depends on optional install
        raise ImportError(
            "Visualisation requires Matplotlib; install ProjectMIR with "
            "`python -m pip install 'projectmir[plot]'`."
        ) from error
    return plt, Line2D, PathPatch, PolygonPatch, Path


def _polygon(value: PolygonInput) -> ShapelyPolygon:
    polygon, _ = _validated_polygon(value)
    return orient(polygon, sign=1.0)


def _axes(ax: Any | None, *, figsize: tuple[float, float] = (8.0, 7.0)):
    plt, *_ = _matplotlib()
    if ax is None:
        figure, ax = plt.subplots(figsize=figsize)
    else:
        figure = ax.figure
    return figure, ax


def _polygon_path(polygon: ShapelyPolygon):
    *_, Path = _matplotlib()
    vertices: list[tuple[float, float]] = []
    codes: list[int] = []
    for ring in (polygon.exterior, *polygon.interiors):
        coordinates = list(ring.coords)
        vertices.extend((float(x), float(y)) for x, y in coordinates)
        codes.extend([Path.MOVETO, *([Path.LINETO] * (len(coordinates) - 2)), Path.CLOSEPOLY])
    return Path(vertices, codes)


def _draw_polygon(ax: Any, polygon: ShapelyPolygon) -> None:
    _, _, PathPatch, _, _ = _matplotlib()
    ax.add_patch(
        PathPatch(
            _polygon_path(polygon),
            facecolor="#E8EDF3",
            edgecolor="#263746",
            linewidth=1.7,
            zorder=0,
        )
    )


def _finish_axes(ax: Any, polygon: ShapelyPolygon, title: str) -> None:
    min_x, min_y, max_x, max_y = polygon.bounds
    span = max(max_x - min_x, max_y - min_y, 1.0)
    margin = span * 0.12
    ax.set_xlim(min_x - margin, max_x + margin)
    ax.set_ylim(min_y - margin, max_y + margin)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(title, loc="left", fontweight="semibold")
    ax.grid(True, color="#D8DEE6", linewidth=0.6, alpha=0.65, zorder=-2)


def _draw_rectangle(
    ax: Any,
    result: RectangleResult,
    *,
    color: str,
    alpha: float = 0.24,
    linewidth: float = 2.2,
    label: str | None = None,
    zorder: float = 2,
) -> None:
    _, _, _, PolygonPatch, _ = _matplotlib()
    ax.add_patch(
        PolygonPatch(
            result.corners,
            closed=True,
            facecolor=color,
            edgecolor=color,
            alpha=alpha,
            linewidth=linewidth,
            zorder=zorder,
        )
    )
    if label:
        ax.annotate(
            label,
            result.center,
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold",
            color="#111827",
            bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": color, "alpha": 0.9},
            zorder=zorder + 2,
        )


def _ring(polygon: ShapelyPolygon, index: int) -> list[tuple[float, float]]:
    ring = polygon.exterior if index == 0 else polygon.interiors[index - 1]
    return [(float(x), float(y)) for x, y in list(ring.coords)[:-1]]


def _draw_contacts(
    ax: Any,
    polygon: ShapelyPolygon,
    candidate: ExtremalRectangleResult,
    *,
    annotate: bool,
) -> None:
    color = TYPE_COLORS[candidate.rectangle_type]
    for number, contact in enumerate(candidate.contacts, start=1):
        x, y = contact.point
        if contact.kind is ContactKind.CORNER_ON_BOUNDARY:
            ring = _ring(polygon, contact.polygon_ring)
            edge = contact.polygon_edge
            assert edge is not None
            start, end = ring[edge], ring[(edge + 1) % len(ring)]
            ax.plot(
                [start[0], end[0]],
                [start[1], end[1]],
                color="#F0B429",
                linewidth=4.2,
                solid_capstyle="round",
                zorder=3,
            )
            marker, feature = "o", f"C{contact.rectangle_corner} ↔ E{edge}"
        elif contact.kind is ContactKind.CORNER_AT_CONVEX_VERTEX:
            marker = "*"
            feature = f"C{contact.rectangle_corner} ↔ V{contact.polygon_vertex}"
        else:
            side = contact.rectangle_side
            assert side is not None
            start, end = candidate.corners[side], candidate.corners[(side + 1) % 4]
            ax.plot(
                [start[0], end[0]],
                [start[1], end[1]],
                color="#8B5CF6",
                linewidth=4.2,
                alpha=0.8,
                zorder=3,
            )
            marker, feature = "D", f"S{side} ↔ V{contact.polygon_vertex}"

        ax.scatter(
            [x],
            [y],
            marker=marker,
            s=95 if marker == "*" else 48,
            facecolor="#FFFFFF",
            edgecolor=color,
            linewidth=1.7,
            zorder=5,
        )
        if annotate:
            ax.annotate(
                f"{number}: {feature} (R{contact.polygon_ring})",
                (x, y),
                xytext=(7, 7),
                textcoords="offset points",
                fontsize=7.5,
                color="#253040",
                bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": "#CBD5E1", "alpha": 0.92},
                zorder=6,
            )


def plot_solution(
    polygon: PolygonInput,
    result: RectangleResult | None = None,
    *,
    ax: Any | None = None,
    show_contacts: bool = True,
    annotate: bool = True,
    **solver_options: Unpack[SolverOptionsDict],
):
    """Plot a polygon and its final maximum-area rectangle.

    If ``result`` is omitted it is computed with :func:`find_largest_rectangle`.
    Contacts are drawn when the supplied result is an
    :class:`ExtremalRectangleResult`. Returns ``(figure, axes)``.
    """

    container = _polygon(polygon)
    if result is None:
        result = find_largest_rectangle(container, **solver_options)
    figure, ax = _axes(ax)
    _draw_polygon(ax, container)
    if result is None:
        title = "Largest interior rectangle — no candidate found"
    else:
        color = TYPE_COLORS[result.rectangle_type]
        label = f"{result.classification}\narea {result.area:.4g}\n{result.orientation_degrees:.1f}°"
        _draw_rectangle(ax, result, color=color, alpha=0.3, linewidth=2.6, label=label)
        if show_contacts and isinstance(result, ExtremalRectangleResult):
            _draw_contacts(ax, container, result, annotate=annotate)
        title = "Largest interior rectangle"
    _finish_axes(ax, container, title)
    return figure, ax


def plot_candidate_contacts(
    polygon: PolygonInput,
    candidate: ExtremalRectangleResult,
    *,
    ax: Any | None = None,
    annotate: bool = True,
):
    """Explain one candidate through its defining contact geometry."""

    container = _polygon(polygon)
    figure, ax = _axes(ax)
    _draw_polygon(ax, container)
    color = TYPE_COLORS[candidate.rectangle_type]
    _draw_rectangle(ax, candidate, color=color, alpha=0.2, linewidth=2.5)
    _draw_contacts(ax, container, candidate, annotate=annotate)
    _finish_axes(
        ax,
        container,
        f"{candidate.classification} contacts — area {candidate.area:.4g}, "
        f"orientation {candidate.orientation_degrees:.1f}°",
    )
    return figure, ax


def _candidate_label(
    candidate: ExtremalRectangleResult,
    index: int,
    *,
    labels: Literal["none", "largest", "all"],
) -> str | None:
    if labels == "all" or (labels == "largest" and index == 0):
        return f"{candidate.rectangle_type.value}{index + 1}\n{candidate.area:.3g}"
    return None


def plot_extremal_candidates(
    polygon: PolygonInput,
    candidates: Iterable[ExtremalRectangleResult] | None = None,
    *,
    separate_by_type: bool = False,
    show_contacts: Literal["none", "largest", "all"] = "largest",
    labels: Literal["none", "largest", "all"] = "largest",
    max_candidates_per_type: int | None = None,
    ax: Any | None = None,
    **solver_options: Unpack[SolverOptionsDict],
):
    """Plot every extremal candidate together or as one panel per type.

    Candidate opacity encodes area within its type and the largest candidate
    has a heavier outline. ``show_contacts='largest'`` highlights supporting
    geometry without making a dense candidate plot unreadable. Returns
    ``(figure, axes)``, where ``axes`` is one axis or a tuple of facet axes.
    """

    if show_contacts not in {"none", "largest", "all"}:
        raise ValueError("show_contacts must be 'none', 'largest', or 'all'")
    if labels not in {"none", "largest", "all"}:
        raise ValueError("labels must be 'none', 'largest', or 'all'")
    if max_candidates_per_type is not None and max_candidates_per_type < 1:
        raise ValueError("max_candidates_per_type must be at least 1")

    container = _polygon(polygon)
    values = tuple(candidates) if candidates is not None else inspect_extremal_rectangles(
        container, **solver_options
    )
    grouped = {
        rectangle_type: tuple(
            sorted(
                (candidate for candidate in values if candidate.rectangle_type is rectangle_type),
                key=lambda candidate: candidate.area,
                reverse=True,
            )
        )
        for rectangle_type in RectangleType
    }
    grouped = {key: value for key, value in grouped.items() if value}

    if separate_by_type:
        if ax is not None:
            raise ValueError("ax cannot be supplied when separate_by_type=True")
        plt, *_ = _matplotlib()
        count = max(1, len(grouped))
        columns = 2 if count == 4 else min(3, count)
        rows = math.ceil(count / columns)
        figure, raw_axes = plt.subplots(rows, columns, figsize=(5.0 * columns, 4.4 * rows), squeeze=False)
        axes = tuple(raw_axes.flat)
        panel_count = max(1, len(grouped))
        for extra in axes[panel_count:]:
            extra.set_visible(False)
        visible_axes = axes[:panel_count]
    else:
        figure, one_axis = _axes(ax, figsize=(9.0, 7.5))
        visible_axes = (one_axis,)

    def draw_group(target: Any, rectangle_type: RectangleType, group: Sequence[ExtremalRectangleResult]):
        shown = group[:max_candidates_per_type] if max_candidates_per_type else group
        maximum = max(candidate.area for candidate in shown)
        minimum = min(candidate.area for candidate in shown)
        span = maximum - minimum
        for index in range(len(shown) - 1, -1, -1):
            candidate = shown[index]
            relative = 1.0 if span == 0 else (candidate.area - minimum) / span
            _draw_rectangle(
                target,
                candidate,
                color=TYPE_COLORS[rectangle_type],
                alpha=0.12 + 0.38 * relative,
                linewidth=2.5 if index == 0 else 0.8,
                label=_candidate_label(candidate, index, labels=labels),
                zorder=2 + relative,
            )
            if show_contacts == "all" or (show_contacts == "largest" and index == 0):
                _draw_contacts(target, container, candidate, annotate=False)
        return len(shown), len(group)

    if separate_by_type:
        if grouped:
            for target, (rectangle_type, group) in zip(visible_axes, grouped.items()):
                _draw_polygon(target, container)
                shown, total = draw_group(target, rectangle_type, group)
                suffix = f" — showing {shown}/{total}" if shown != total else f" — {total} candidates"
                _finish_axes(target, container, f"Type {rectangle_type.value}{suffix}")
        else:
            _draw_polygon(visible_axes[0], container)
            _finish_axes(visible_axes[0], container, "Extremal candidates — none found")
    else:
        target = visible_axes[0]
        _draw_polygon(target, container)
        for rectangle_type, group in grouped.items():
            draw_group(target, rectangle_type, group)
        _, Line2D, *_ = _matplotlib()
        handles = [
            Line2D([0], [0], color=TYPE_COLORS[kind], linewidth=3, label=f"Type {kind.value} ({len(group)})")
            for kind, group in grouped.items()
        ]
        if handles:
            target.legend(handles=handles, title="Extremal class", loc="best", framealpha=0.94)
        _finish_axes(target, container, f"Extremal candidates — {len(values)} distinct results")

    return figure, visible_axes if separate_by_type else visible_axes[0]


def plot_double_staircase(
    polygon: PolygonInput,
    source_vertex: int | tuple[int, int],
    orientation: float = 0.0,
    *,
    ax: Any | None = None,
    tolerance: float = 1e-9,
):
    """Plot one explanatory snapshot of the rotating double staircase."""

    container = _polygon(polygon)
    pair = double_staircase(container, source_vertex, orientation, tolerance=tolerance)
    figure, ax = _axes(ax)
    _draw_polygon(ax, container)

    ring_index, vertex_index = (0, source_vertex) if isinstance(source_vertex, int) else source_vertex
    source = _ring(container, ring_index)[vertex_index]
    span = max(container.bounds[2] - container.bounds[0], container.bounds[3] - container.bounds[1], 1.0)
    for angle, axis_name in ((orientation, "xθ"), (orientation + math.pi / 2, "yθ")):
        direction = (math.cos(angle), math.sin(angle))
        start = (source[0] - span * direction[0], source[1] - span * direction[1])
        end = (source[0] + span * direction[0], source[1] + span * direction[1])
        ax.plot([start[0], end[0]], [start[1], end[1]], color="#94A3B8", linewidth=0.9,
                linestyle=(0, (4, 4)), zorder=1)
        label_point = (
            source[0] + span * 0.38 * direction[0],
            source[1] + span * 0.38 * direction[1],
        )
        ax.annotate(axis_name, label_point, fontsize=8, color="#64748B")

    def draw_staircase(staircase: Any, color: str, name: str):
        for index, segment in enumerate(staircase.segments):
            start = staircase.vertices[segment.from_index].point
            end = staircase.vertices[segment.to_index].point
            kind = segment.kind.name.lower()
            ax.plot(
                [start.x, end.x],
                [start.y, end.y],
                color=color,
                linewidth=2.8,
                linestyle="--" if kind == "oblique" else "-",
                label=name if index == 0 else None,
                zorder=3,
            )
        for vertex in staircase.vertices:
            kind = vertex.kind.name.lower()
            marker = {"tip": "^", "hinge": "o", "ray_foot": "s", "polygon_vertex": "D"}.get(kind, "o")
            ax.scatter([vertex.point.x], [vertex.point.y], marker=marker, s=42,
                       facecolor="white", edgecolor=color, linewidth=1.4, zorder=4)

    draw_staircase(pair.lower_left, "#0072B2", "Sθ(u)")
    draw_staircase(pair.lower_right, "#D55E00", "Sθ+π/2(u)")
    ax.scatter([source[0]], [source[1]], marker="*", s=150, facecolor="#F0B429",
               edgecolor="#1F2937", linewidth=1.2, label="source u", zorder=5)
    ax.legend(loc="best", framealpha=0.94)
    _finish_axes(ax, container, f"Double staircase at θ = {math.degrees(orientation):.1f}°")
    return figure, ax


__all__ = [
    "TYPE_COLORS",
    "plot_candidate_contacts",
    "plot_double_staircase",
    "plot_extremal_candidates",
    "plot_solution",
]
