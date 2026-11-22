"""High-level, Shapely-friendly maximum-area rectangle API.

Most users should call :func:`find_largest_rectangle`. The ``largest_*``
functions remain as geometry-only and contact-class-specific interfaces.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, TypeAlias, TypedDict, Unpack, cast

from shapely.geometry import Polygon as ShapelyPolygon
from shapely.validation import explain_validity

try:
    from . import _rectangles as _native
except ImportError as error:  # pragma: no cover - depends on local build state
    _native = None
    _native_error = error
else:
    _native_error = None


Coordinate: TypeAlias = tuple[float, float]
PolygonInput: TypeAlias = ShapelyPolygon | Iterable[Sequence[float]]


class SolverOptionsDict(TypedDict, total=False):
    """Keyword options accepted by rectangle search functions.

    ``enabled_types`` restricts the reported contact classes (all A--F by
    default). The solver is exact, so it has no tolerance or backend options.
    ``paper_breaking_configurations`` (default ``False``) is a test mode that
    scans only the breaking configurations drawn in the source paper's
    Figure 2 instead of the default superset of incidences.
    """

    enabled_types: Iterable[RectangleType | str]
    paper_breaking_configurations: bool


# Options accepted by earlier releases, with the reason each no longer exists.
_REMOVED_OPTIONS = {
    "maximum_iterations": "the solver uses no iteration budget",
    "uniform_orientation_seeds": "the solver uses no orientation sampling",
    "relative_tolerance": "the solver is exact and uses no tolerance",
    "validate": "input topology is always validated",
    "backend": "there is a single exact solver",
}


class RectangleType(StrEnum):
    """Extremal contact class from Choi, Lee, and Ahn's classification."""

    A = "A"
    B = "B"
    C = "C"
    D = "D"
    E = "E"
    F = "F"


class ContactKind(StrEnum):
    """How a polygon feature constrains a rectangle feature."""

    CORNER_ON_BOUNDARY = "corner_on_boundary"
    CORNER_AT_CONVEX_VERTEX = "corner_at_convex_vertex"
    SIDE_AT_REFLEX_VERTEX = "side_at_reflex_vertex"


@dataclass(frozen=True, slots=True)
class RectangleContact:
    """A polygon feature that defines an extremal rectangle.

    Ring ``0`` is the outer boundary and ring ``r > 0`` is hole ``r - 1``.
    Exactly one of ``polygon_vertex`` and ``polygon_edge`` is populated, and
    exactly one of ``rectangle_corner`` and ``rectangle_side`` is populated.
    """

    kind: ContactKind
    point: Coordinate
    polygon_ring: int
    polygon_vertex: int | None
    polygon_edge: int | None
    rectangle_corner: int | None
    rectangle_side: int | None


@dataclass(frozen=True, slots=True)
class RectangleResult:
    """A maximum-area interior rectangle and its useful measurements.

    ``orientation`` is in radians in ``[0, pi)`` and follows the longer side.
    For a square, where no side is uniquely longer, it is canonicalized to
    ``[0, pi/2)``. ``rectangle_type`` is the winning paper contact class.
    """

    geometry: ShapelyPolygon
    area: float
    width: float
    height: float
    orientation: float
    rectangle_type: RectangleType
    corners: tuple[Coordinate, Coordinate, Coordinate, Coordinate]
    center: Coordinate

    @property
    def orientation_degrees(self) -> float:
        """Orientation of the longer side in degrees."""

        return math.degrees(self.orientation)

    @property
    def classification(self) -> str:
        """Human-readable extremal classification."""

        return f"Type {self.rectangle_type.value}"


@dataclass(frozen=True, slots=True)
class ExtremalRectangleResult(RectangleResult):
    """A candidate rectangle plus the contacts supporting its classification."""

    contacts: tuple[RectangleContact, ...]


@dataclass(frozen=True, slots=True)
class SearchStatistics:
    """Deterministic work counts for a combined or isolated class search.

    ``event_count`` counts processed staircase event batches and
    ``staircase_snapshots`` initial staircase constructions. ``elapsed_seconds``
    times the inspection search, which evaluates every candidate; the
    maximum-only call can skip candidates that cannot be the answer.
    """

    vertex_count: int
    reflex_vertex_count: int
    convex_vertex_count: int
    event_count: int
    candidate_tests: int
    feasible_candidates: int
    matching_candidates: int
    unique_candidates: int
    staircase_snapshots: int
    elapsed_seconds: float
    contact_signature_evaluations: int = 0


@dataclass(frozen=True, slots=True)
class TypeSearchProfile:
    """Result and work measurements for one extremal rectangle type."""

    rectangle_type: RectangleType
    statistics: SearchStatistics
    found: bool
    largest_area: float | None


@dataclass(frozen=True, slots=True)
class CombinedSearchProfile:
    """One shared search's total work and per-type result counts.

    ``statistics`` counts shared work once. Entries in ``types`` contain
    matching/unique candidate counts and largest areas; their shared work
    counters and elapsed times are zero, rather than attributed to each type.
    """

    statistics: SearchStatistics
    types: tuple[TypeSearchProfile, ...]


def _require_native():
    if _native is None:
        raise RuntimeError(
            "ProjectMIR's native extension is unavailable. Install the package "
            "with `python -m pip install .` or follow the source-build instructions "
            "in README.md."
        ) from _native_error
    return _native


def _coordinates(values: Iterable[Sequence[float]]) -> list[Coordinate]:
    try:
        coordinates = [(float(point[0]), float(point[1])) for point in values]
    except (IndexError, TypeError, ValueError) as error:
        raise TypeError("polygon coordinates must be an iterable of (x, y) pairs") from error
    if len(coordinates) > 1 and coordinates[0] == coordinates[-1]:
        coordinates.pop()
    if any(not math.isfinite(value) for point in coordinates for value in point):
        raise ValueError("polygon coordinates must be finite")
    return coordinates


def _validated_polygon(value: PolygonInput) -> tuple[ShapelyPolygon, list[list[Coordinate]]]:
    if isinstance(value, ShapelyPolygon):
        polygon = value
    else:
        if hasattr(value, "geom_type"):
            raise TypeError("polygon must be a Shapely Polygon or a coordinate sequence")
        coordinates = _coordinates(value)
        try:
            polygon = ShapelyPolygon(coordinates)
        except (TypeError, ValueError, IndexError) as error:
            raise ValueError("polygon outer ring must contain at least three vertices") from error

    if polygon.is_empty:
        raise ValueError("polygon must not be empty")
    if not polygon.is_valid:
        raise ValueError(f"polygon must be valid: {explain_validity(polygon)}")
    if polygon.area <= 0.0:
        raise ValueError("polygon must have positive area")

    rings = [_coordinates(polygon.exterior.coords)]
    rings.extend(_coordinates(interior.coords) for interior in polygon.interiors)
    if len(rings[0]) < 3:
        raise ValueError("polygon outer ring must contain at least three vertices")
    if any(len(ring) < 3 for ring in rings[1:]):
        raise ValueError("each polygon hole must contain at least three vertices")
    return polygon, rings


def _polygon(value: PolygonInput):
    native = _require_native()
    _, rings = _validated_polygon(value)
    result = native.Polygon()
    result.outer = [native.Point(x, y) for x, y in rings[0]]
    result.holes = [
        [native.Point(x, y) for x, y in ring]
        for ring in rings[1:]
    ]
    return result


def _settings(options: dict[str, Any]):
    for key in options:
        if key in _REMOVED_OPTIONS:
            raise TypeError(
                f"solver option {key!r} was removed; remove it from this call "
                f"({_REMOVED_OPTIONS[key]})."
            )
        if key not in SolverOptionsDict.__annotations__:
            raise TypeError(f"unknown solver option {key!r}; expected: enabled_types, paper_breaking_configurations")
    native = _require_native()
    settings = native.SolverOptions()
    if "enabled_types" in options:
        value = options["enabled_types"]
        if isinstance(value, (str, bytes)) or not isinstance(value, Iterable):
            raise TypeError("enabled_types must be an iterable of rectangle types, such as ['B', 'F']")
        selected = {_coerce_rectangle_type(item) for item in value}
        settings.enabled_types = [_native_rectangle_type(item) for item in RectangleType if item in selected]
    if "paper_breaking_configurations" in options:
        value = options["paper_breaking_configurations"]
        if not isinstance(value, bool):
            raise TypeError("paper_breaking_configurations must be True or False")
        settings.paper_breaking_configurations = value
    return settings


def _geometry(value: Any | None) -> ShapelyPolygon | None:
    if value is None:
        return None
    return ShapelyPolygon([(point.x, point.y) for point in value.corners])


def _call(name: str, polygon: Any, **options: Any) -> ShapelyPolygon | None:
    native = _require_native()
    return _geometry(getattr(native, name)(_polygon(polygon), _settings(options)))


def _measurement(rectangle: Any, rectangle_type: RectangleType) -> RectangleResult:
    raw_corners = tuple((float(point.x), float(point.y)) for point in rectangle.corners)
    if len(raw_corners) != 4:  # Defensive check at the native-extension boundary.
        raise RuntimeError("native rectangle must contain exactly four corners")
    corners = cast(tuple[Coordinate, Coordinate, Coordinate, Coordinate], raw_corners)
    first_dx = corners[1][0] - corners[0][0]
    first_dy = corners[1][1] - corners[0][1]
    second_dx = corners[2][0] - corners[1][0]
    second_dy = corners[2][1] - corners[1][1]
    first_length = math.hypot(first_dx, first_dy)
    second_length = math.hypot(second_dx, second_dy)

    if second_length > first_length:
        width, height = second_length, first_length
        angle = math.atan2(second_dy, second_dx) % math.pi
    else:
        width, height = first_length, second_length
        angle = math.atan2(first_dy, first_dx) % math.pi
    if math.isclose(width, height, rel_tol=1e-12, abs_tol=1e-15):
        angle %= math.pi / 2.0
        if math.isclose(angle, math.pi / 2.0, abs_tol=1e-12):
            angle = 0.0

    geometry = ShapelyPolygon(corners)
    center = (float(geometry.centroid.x), float(geometry.centroid.y))
    return RectangleResult(
        geometry=geometry,
        area=float(rectangle.area),
        width=width,
        height=height,
        orientation=angle,
        rectangle_type=rectangle_type,
        corners=corners,
        center=center,
    )


def _contact(value: Any) -> RectangleContact:
    kind = ContactKind(value.kind.name.lower())
    is_side = kind is ContactKind.SIDE_AT_REFLEX_VERTEX
    is_vertex = kind is not ContactKind.CORNER_ON_BOUNDARY
    return RectangleContact(
        kind=kind,
        point=(float(value.point.x), float(value.point.y)),
        polygon_ring=int(value.ring),
        polygon_vertex=int(value.boundary_index) if is_vertex else None,
        polygon_edge=None if is_vertex else int(value.boundary_index),
        rectangle_corner=None if is_side else int(value.rectangle_index),
        rectangle_side=int(value.rectangle_index) if is_side else None,
    )


def _extremal_result(value: Any) -> ExtremalRectangleResult:
    measured = _measurement(value.rectangle, RectangleType(value.type.name))
    return ExtremalRectangleResult(
        geometry=measured.geometry,
        area=measured.area,
        width=measured.width,
        height=measured.height,
        orientation=measured.orientation,
        rectangle_type=measured.rectangle_type,
        corners=measured.corners,
        center=measured.center,
        contacts=tuple(_contact(contact) for contact in value.contacts),
    )


def _statistics(statistics: Any) -> SearchStatistics:
    return SearchStatistics(
        vertex_count=int(statistics.vertex_count),
        reflex_vertex_count=int(statistics.reflex_vertex_count),
        convex_vertex_count=int(statistics.convex_vertex_count),
        event_count=int(statistics.event_count),
        candidate_tests=int(statistics.candidate_tests),
        feasible_candidates=int(statistics.feasible_candidates),
        matching_candidates=int(statistics.matching_candidates),
        unique_candidates=int(statistics.unique_candidates),
        staircase_snapshots=int(statistics.staircase_snapshots),
        elapsed_seconds=float(statistics.elapsed_seconds),
        contact_signature_evaluations=int(statistics.contact_signature_evaluations),
    )


def _profile(value: Any) -> TypeSearchProfile:
    return TypeSearchProfile(
        rectangle_type=RectangleType(value.type.name),
        statistics=_statistics(value.statistics),
        found=bool(value.found),
        largest_area=float(value.largest_area) if value.found else None,
    )


def _coerce_rectangle_type(value: RectangleType | str) -> RectangleType:
    if isinstance(value, RectangleType):
        return value
    try:
        return RectangleType(str(value).upper())
    except ValueError as error:
        raise ValueError("rectangle_type must be one of A, B, C, D, E, or F") from error


def _native_rectangle_type(value: RectangleType):
    native = _require_native()
    return getattr(native.RectangleType, value.name)


def find_largest_rectangle(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> RectangleResult | None:
    """Find the maximum-area rectangle contained in ``polygon``.

    ``polygon`` may be a Shapely ``Polygon`` or a sequence of ``(x, y)``
    outer-ring coordinates. The return value includes Shapely geometry,
    measurements, orientation, and the extremal contact class. It is ``None``
    when none of the enabled classes yields a candidate.

    The solver is exact: events, containment, classification and ranking use
    exact arithmetic on the supplied coordinates, and only the returned values
    are rounded to floats. It supports hole-free simple polygons; polygons
    with holes raise ``ValueError``. Collinear vertices are accepted; the
    paper's analysis assumes none, so for them completeness rests on tests. ``enabled_types`` restricts the contact classes
    searched (all A--F by default); an empty iterable disables all classes.
    """

    native = _require_native()
    solution = native.find_largest_rectangle(_polygon(polygon), _settings(options))
    if solution is None:
        return None
    return _measurement(solution.rectangle, RectangleType(solution.type.name))


def inspect_extremal_rectangles(
    polygon: PolygonInput,
    rectangle_type: RectangleType | str | None = None,
    **options: Unpack[SolverOptionsDict],
) -> tuple[ExtremalRectangleResult, ...]:
    """Return the distinct extremal candidates found by the solver.

    Pass ``rectangle_type`` to inspect only one paper contact class, overriding
    ``enabled_types``. Otherwise enabled classes share one search. Results
    are deterministic, grouped A--F, and ordered by decreasing area within a
    class. A geometry reached from several contact families is returned once
    per type it satisfies.

    This is a research/debugging operation and can produce many results; use
    :func:`find_largest_rectangle` for the normal one-answer workflow.
    """

    native = _require_native()
    native_polygon = _polygon(polygon)
    settings = _settings(options)
    if rectangle_type is None:
        values = native.extremal_rectangles(native_polygon, settings)
    else:
        selected = _coerce_rectangle_type(rectangle_type)
        values = native.extremal_rectangles_of_type(
            native_polygon, _native_rectangle_type(selected), settings
        )
    return tuple(_extremal_result(value) for value in values)


def find_largest_rectangle_of_type(
    polygon: PolygonInput,
    rectangle_type: RectangleType | str,
    **options: Unpack[SolverOptionsDict],
) -> ExtremalRectangleResult | None:
    """Return the largest candidate of one extremal contact type."""

    native = _require_native()
    selected = _coerce_rectangle_type(rectangle_type)
    value = native.largest_rectangle_of_type(
        _polygon(polygon), _native_rectangle_type(selected), _settings(options)
    )
    return None if value is None else _extremal_result(value)


def find_largest_rectangles_by_type(
    polygon: PolygonInput,
    **options: Unpack[SolverOptionsDict],
) -> dict[RectangleType, ExtremalRectangleResult]:
    """Return the largest candidate found for every represented type.

    Disabled types and types for which the solver found no candidate are omitted.
    """

    native = _require_native()
    values = native.largest_rectangles_by_type(_polygon(polygon), _settings(options))
    results = (_extremal_result(value) for value in values)
    return {result.rectangle_type: result for result in results}


def profile_rectangle_search(
    polygon: PolygonInput,
    rectangle_type: RectangleType | str | None = None,
    **options: Unpack[SolverOptionsDict],
) -> tuple[TypeSearchProfile, ...]:
    """Profile each requested class in isolation for controlled comparisons.

    With no ``rectangle_type``, enabled types are profiled in A--F order.
    Pass a type to measure only that class, overriding ``enabled_types``.
    These runs deliberately repeat shared work to measure isolated costs;
    their sum is not the combined search cost. Use
    :func:`profile_combined_rectangle_search` to measure shared execution.
    """

    native = _require_native()
    native_polygon = _polygon(polygon)
    settings = _settings(options)
    if rectangle_type is None:
        values = native.profile_rectangle_search(native_polygon, settings)
    else:
        selected = _coerce_rectangle_type(rectangle_type)
        values = [native.profile_rectangle_search_of_type(
            native_polygon, _native_rectangle_type(selected), settings
        )]
    return tuple(_profile(value) for value in values)


def profile_combined_rectangle_search(
    polygon: PolygonInput,
    **options: Unpack[SolverOptionsDict],
) -> CombinedSearchProfile:
    """Profile one shared search across the enabled contact types.

    Total work counts shared candidate tests and contact signatures once. ``matching_candidates`` counts accepted geometry visits;
    ``unique_candidates`` counts deduplicated type-labelled candidates, so a
    geometry satisfying several types contributes to several unique entries.
    """

    native = _require_native()
    value = native.profile_combined_rectangle_search(_polygon(polygon), _settings(options))
    return CombinedSearchProfile(
        statistics=_statistics(value.statistics),
        types=tuple(_profile(item) for item in value.types),
    )


def largest_type_a(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-A rectangle as Shapely geometry."""

    return _call("largest_type_a", polygon, **options)


def largest_type_b(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-B rectangle as Shapely geometry."""

    return _call("largest_type_b", polygon, **options)


def largest_type_c(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-C rectangle as Shapely geometry."""

    return _call("largest_type_c", polygon, **options)


def largest_type_d(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-D rectangle as Shapely geometry."""

    return _call("largest_type_d", polygon, **options)


def largest_type_e(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-E rectangle as Shapely geometry."""

    return _call("largest_type_e", polygon, **options)


def largest_type_f(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return the best Type-F rectangle as Shapely geometry."""

    return _call("largest_type_f", polygon, **options)


def largest_rectangle(
    polygon: PolygonInput, **options: Unpack[SolverOptionsDict]
) -> ShapelyPolygon | None:
    """Return only the largest rectangle's Shapely geometry.

    Use :func:`find_largest_rectangle` when measurements and classification
    are useful.
    """

    return _call("largest_rectangle", polygon, **options)


__all__ = [
    "Coordinate",
    "ContactKind",
    "ExtremalRectangleResult",
    "RectangleContact",
    "RectangleResult",
    "RectangleType",
    "PolygonInput",
    "SearchStatistics",
    "SolverOptionsDict",
    "TypeSearchProfile",
    "find_largest_rectangle",
    "find_largest_rectangle_of_type",
    "find_largest_rectangles_by_type",
    "inspect_extremal_rectangles",
    "profile_rectangle_search",
    "largest_rectangle",
    "largest_type_a",
    "largest_type_b",
    "largest_type_c",
    "largest_type_d",
    "largest_type_e",
    "largest_type_f",
]
