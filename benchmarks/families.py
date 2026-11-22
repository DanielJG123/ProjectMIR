"""Deterministic polygon families used by the benchmark suite."""

from __future__ import annotations

import math
import random
from collections.abc import Callable

from shapely.geometry import Polygon


def convex(requested_vertices: int, seed: int = 0) -> Polygon:
    """A convex, non-regular ellipse sample with exactly ``n`` vertices."""

    n = max(4, requested_vertices)
    phase = random.Random(seed).uniform(0.0, 2.0 * math.pi)
    return Polygon(
        [
            (
                10.0 * math.cos(phase + 2.0 * math.pi * index / n),
                6.0 * math.sin(phase + 2.0 * math.pi * index / n),
            )
            for index in range(n)
        ]
    )


def radial_concave(requested_vertices: int, seed: int = 0) -> Polygon:
    """A star-shaped family with alternating convex and reflex vertices."""

    n = max(6, requested_vertices + requested_vertices % 2)
    phase = random.Random(seed).uniform(0.0, 2.0 * math.pi)
    coordinates = []
    for index in range(n):
        angle = phase + 2.0 * math.pi * index / n
        radius = 10.0 if index % 2 == 0 else 6.25
        coordinates.append((radius * math.cos(angle), radius * math.sin(angle)))
    return Polygon(coordinates)


def random_concave(requested_vertices: int, seed: int = 0) -> Polygon:
    """A seeded random star-shaped polygon with irregular reflex vertices."""

    from projectmir.geometry import random_polygon

    return random_polygon(max(4, requested_vertices), seed=seed, min_radius=1.0, max_radius=10.0)


# Every family is in the exact solver's scope: hole-free.
FAMILIES: dict[str, Callable[[int, int], Polygon]] = {
    "convex": convex,
    "radial_concave": radial_concave,
    "random_concave": random_concave,
}


def make_polygon(family: str, requested_vertices: int, seed: int = 0) -> Polygon:
    """Construct a named family member and verify the benchmark invariant."""

    try:
        polygon = FAMILIES[family](requested_vertices, seed)
    except KeyError as error:
        raise ValueError(f"unknown family {family!r}; choose from {', '.join(FAMILIES)}") from error
    if not polygon.is_valid or polygon.is_empty or polygon.area <= 0.0:
        raise RuntimeError(f"benchmark generator {family!r} produced an invalid polygon")
    return polygon


def vertex_count(polygon: Polygon) -> int:
    """Count unclosed boundary vertices."""

    return len(polygon.exterior.coords) - 1
