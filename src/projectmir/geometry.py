"""Small, Shapely-native 2D geometry utilities."""

from __future__ import annotations

import math
import random
from enum import StrEnum
from typing import Any, Sequence, TypeAlias

from shapely.geometry import LineString, Point, Polygon
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import orient

Coordinate: TypeAlias = tuple[float, float]
PointLike: TypeAlias = Point | Sequence[float]


class CornerType(StrEnum):
    """The type of turn made by three consecutive polygon vertices."""

    CONVEX = "convex"
    CONCAVE = "concave"
    COLLINEAR = "collinear"


def _xy(point: PointLike) -> Coordinate:
    if isinstance(point, Point):
        return float(point.x), float(point.y)
    if len(point) != 2:
        raise ValueError("A point must contain exactly two coordinates")
    return float(point[0]), float(point[1])


def classify_corner(
    previous: PointLike,
    current: PointLike,
    following: PointLike,
    clockwise: bool,
    *,
    tolerance: float = 1e-12,
) -> tuple[CornerType, float]:
    """Classify three consecutive polygon points.

    ``clockwise`` describes the winding order of the polygon containing the
    points. For a clockwise polygon a right turn is convex; for an
    anticlockwise polygon a left turn is convex. Returns the corner type and
    its interior angle in degrees. Concave (reflex) angles are greater than
    180 degrees.
    """
    ax, ay = _xy(previous)
    bx, by = _xy(current)
    cx, cy = _xy(following)
    cross = (bx - ax) * (cy - by) - (by - ay) * (cx - bx)
    dot = (bx - ax) * (cx - bx) + (by - ay) * (cy - by)
    turn_degrees = math.degrees(math.atan2(cross, dot))
    interior_angle = (
        180.0 + turn_degrees if clockwise else 180.0 - turn_degrees
    ) % 360.0

    if math.isclose(cross, 0.0, abs_tol=tolerance):
        return CornerType.COLLINEAR, interior_angle
    is_left_turn = cross > 0.0
    is_convex = is_left_turn != clockwise
    corner_type = CornerType.CONVEX if is_convex else CornerType.CONCAVE
    return corner_type, interior_angle


def line_intersection(
    first_start: PointLike,
    first_end: PointLike,
    second_start: PointLike,
    second_end: PointLike,
) -> BaseGeometry | None:
    """Return the intersection of two closed line segments.

    The result is a Shapely ``Point`` for a single intersection, a
    ``LineString`` for a collinear overlap, or ``None`` when disjoint.
    """
    first = LineString([_xy(first_start), _xy(first_end)])
    second = LineString([_xy(second_start), _xy(second_end)])
    intersection = first.intersection(second)
    return None if intersection.is_empty else intersection


def square_other_corners(
    first: PointLike,
    opposite: PointLike,
) -> tuple[Coordinate, Coordinate]:
    """Return the two other corners for opposite corners of a square.

    The returned coordinates are ordered by the two possible orientations of
    the square. The input points must be distinct.
    """
    ax, ay = _xy(first)
    bx, by = _xy(opposite)
    if ax == bx and ay == by:
        raise ValueError("opposite corners must be distinct")

    midpoint_x = (ax + bx) / 2.0
    midpoint_y = (ay + by) / 2.0
    half_delta_x = (bx - ax) / 2.0
    half_delta_y = (by - ay) / 2.0
    return (
        (midpoint_x - half_delta_y, midpoint_y + half_delta_x),
        (midpoint_x + half_delta_y, midpoint_y - half_delta_x),
    )


def random_polygon(
    vertices: int = 8,
    *,
    center: PointLike = (0.0, 0.0),
    min_radius: float = 1.0,
    max_radius: float = 10.0,
    seed: int | None = None,
    clockwise: bool = False,
    max_attempts: int = 100,
) -> Polygon:
    """Generate a reproducible, valid, simple, star-shaped random polygon.

    Vertices are sampled at sorted random polar angles around ``center``.
    The return value is directly usable by every Shapely operation.
    """
    if vertices < 3:
        raise ValueError("vertices must be at least 3")
    if min_radius <= 0 or max_radius <= 0:
        raise ValueError("radii must be positive")
    if min_radius > max_radius:
        raise ValueError("min_radius cannot exceed max_radius")
    if max_attempts < 1:
        raise ValueError("max_attempts must be at least 1")

    cx, cy = _xy(center)
    rng = random.Random(seed)
    for _ in range(max_attempts):
        angles = sorted(rng.uniform(0.0, math.tau) for _ in range(vertices))
        coordinates = []
        for angle in angles:
            radius = rng.uniform(min_radius, max_radius)
            coordinates.append(
                (cx + radius * math.cos(angle), cy + radius * math.sin(angle))
            )
        polygon = Polygon(coordinates)
        if polygon.is_valid and not polygon.is_empty and polygon.area > 0:
            # Shapely's sign convention is positive for anticlockwise shells.
            return orient(polygon, sign=-1.0 if clockwise else 1.0)

    raise RuntimeError(f"could not generate a valid polygon in {max_attempts} attempts")


def plot_random_polygons_grid(
    n: int,
    *,
    vertices: int = 8,
    columns: int | None = None,
    min_radius: float = 1.0,
    max_radius: float = 10.0,
    gap: float = 1.0,
    seed: int | None = None,
    show: bool = True,
) -> tuple[Any, Any, list[Polygon]]:
    """Generate and display ``n`` non-overlapping random polygons in a grid.

    Returns ``(figure, axes, polygons)``. Set ``show=False`` when embedding the
    plot in a notebook, GUI, or test.
    """
    if n < 1:
        raise ValueError("n must be at least 1")
    if columns is not None and columns < 1:
        raise ValueError("columns must be at least 1")
    if gap < 0:
        raise ValueError("gap cannot be negative")

    import matplotlib.pyplot as plt

    columns = columns or math.ceil(math.sqrt(n))
    rows = math.ceil(n / columns)
    spacing = 2.0 * max_radius + gap
    rng = random.Random(seed)

    figure, axes = plt.subplots(figsize=(3 * columns, 3 * rows))
    polygons: list[Polygon] = []
    for index in range(n):
        row, column = divmod(index, columns)
        polygon = random_polygon(
            vertices,
            center=(column * spacing, -row * spacing),
            min_radius=min_radius,
            max_radius=max_radius,
            seed=rng.randrange(2**63),
        )
        polygons.append(polygon)
        x, y = polygon.exterior.xy
        axes.fill(x, y, alpha=0.6, edgecolor="black")

    axes.set_aspect("equal")
    axes.axis("off")
    figure.tight_layout()
    if show:
        plt.show()
    return figure, axes, polygons
