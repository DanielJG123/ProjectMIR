"""An independent, solver-free lower bound on the largest inscribed rectangle.

For a centre ``c`` inside a hole-free polygon, an angle and an aspect ratio,
the largest contained rectangle is scaled until it touches the boundary. That
scale is the minimum weighted-Chebyshev distance from ``c`` to the edges, so
every value returned here is the area of a rectangle that is genuinely
contained. Multistart local search over (centre, angle, aspect) then gives a
lower bound on the optimum that shares no code with the solver: a value above
the solver's answer proves the solver wrong.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize
from shapely import Point, Polygon


class RectangleOracle:
    def __init__(self, polygon: Polygon):
        if polygon.interiors:
            raise ValueError("the oracle supports hole-free polygons")
        coordinates = np.asarray(polygon.exterior.coords)[:-1]
        self._p0 = coordinates
        self._p1 = np.roll(coordinates, -1, axis=0)
        self._polygon = polygon

    def _inside(self, x: float, y: float) -> bool:
        a, b = self._p0, self._p1
        crosses = (a[:, 1] > y) != (b[:, 1] > y)
        dy = np.where(crosses, b[:, 1] - a[:, 1], 1.0)
        xi = a[:, 0] + (y - a[:, 1]) * (b[:, 0] - a[:, 0]) / dy
        return np.count_nonzero(crosses & (xi > x)) % 2 == 1

    def area(self, centre_x: float, centre_y: float, angle: float, log_aspect: float) -> float:
        """Area of the largest contained rectangle with these parameters."""

        if not self._inside(centre_x, centre_y):
            return 0.0
        c, s = math.cos(angle), math.sin(angle)
        inverse_a, inverse_b = math.exp(-log_aspect), math.exp(log_aspect)

        def local(points):
            dx, dy = points[:, 0] - centre_x, points[:, 1] - centre_y
            return (c * dx + s * dy) * inverse_a, (-s * dx + c * dy) * inverse_b

        x0, y0 = local(self._p0)
        x1, y1 = local(self._p1)
        dx, dy = x1 - x0, y1 - y0
        # The weighted Chebyshev norm along a segment is convex and piecewise
        # linear; its minimum is at an end or where two pieces meet.
        with np.errstate(divide="ignore", invalid="ignore"):
            candidates = [np.zeros_like(x0), np.ones_like(x0), -x0 / dx, -y0 / dy,
                          (y0 - x0) / (dx - dy), (-y0 - x0) / (dx + dy)]
        distance = np.full_like(x0, np.inf)
        for t in candidates:
            t = np.clip(np.nan_to_num(t, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)
            distance = np.minimum(distance, np.maximum(np.abs(x0 + t * dx), np.abs(y0 + t * dy)))
        scale = float(distance.min())
        return 4.0 * scale * scale

    def lower_bound(self, starts: int = 60, seed: int = 0, hint=None) -> float:
        """Best area found from random starts (plus an optional hint rectangle)."""

        rng = np.random.default_rng(seed)
        minx, miny, maxx, maxy = self._polygon.bounds
        initial = []
        if hint is not None:
            corners = np.asarray(hint.exterior.coords)[:4]
            centre = corners.mean(axis=0)
            first, second = corners[1] - corners[0], corners[2] - corners[1]
            initial.append([centre[0], centre[1], math.atan2(first[1], first[0]),
                            0.5 * math.log(np.linalg.norm(first) / np.linalg.norm(second))])
        while len(initial) < starts:
            x, y = rng.uniform(minx, maxx), rng.uniform(miny, maxy)
            if self._polygon.contains(Point(x, y)):
                initial.append([x, y, rng.uniform(0, math.pi / 2), rng.uniform(-1.5, 1.5)])
        best = 0.0
        for x0 in initial:
            result = minimize(lambda v: -self.area(*v), x0, method="Nelder-Mead",
                              options={"xatol": 1e-11, "fatol": 1e-13, "maxfev": 3000})
            best = max(best, -result.fun)
        return best
