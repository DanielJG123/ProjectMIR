"""Correctness evidence based on constructed optima, an independent oracle and
solver invariants."""

from __future__ import annotations

import math

import pytest
from shapely import Point, Polygon
from shapely.affinity import rotate, scale, translate

from projectmir import (
    RectangleType,
    find_largest_rectangle,
    find_largest_rectangles_by_type,
    inspect_extremal_rectangles,
    profile_combined_rectangle_search,
    profile_rectangle_search,
)
from projectmir.geometry import random_polygon

from _oracle import RectangleOracle

# Small concave polygons in general position (no three vertices collinear).
PENTAGON = Polygon([(0, 0), (6, 1), (3, 3), (5, 6), (-1, 4)])
HEXAGON = Polygon([(0, 0), (7, 1), (9, 6), (5, 4), (3, 8), (-1, 5)])


@pytest.mark.parametrize(
    ("polygon", "area", "rectangle_type"),
    [
        (Polygon([(0, 0), (4, 0), (4, 4), (0, 4)]), 16.0, RectangleType.A),
        (Polygon([(0, 0), (6, 0), (6, 4), (0, 4)]), 24.0, RectangleType.F),
        (Polygon([(0, 0), (6, 0), (0, 4)]), 6.0, RectangleType.F),
        # A tilted square with integer corners: exactly area 25.
        (Polygon([(0, 0), (3, 4), (-1, 7), (-4, 3)]), 25.0, RectangleType.A),
    ],
)
def test_constructed_optima_are_exact(polygon, area, rectangle_type):
    result = find_largest_rectangle(polygon)

    assert result is not None
    assert result.area == area
    assert result.rectangle_type is rectangle_type
    assert polygon.buffer(1e-9).covers(result.geometry)


@pytest.mark.parametrize("polygon", [PENTAGON, HEXAGON], ids=["pentagon", "hexagon"])
def test_independent_oracle_cannot_beat_the_answer(polygon):
    result = find_largest_rectangle(polygon)
    assert result is not None
    assert polygon.buffer(1e-9).covers(result.geometry)
    # The oracle starts at the answer too, so it also checks local optimality.
    oracle = RectangleOracle(polygon).lower_bound(starts=40, hint=result.geometry)
    assert oracle <= result.area * (1 + 1e-9)
    assert oracle == pytest.approx(result.area, rel=1e-7)


@pytest.mark.parametrize("seed", [100, 101, 102])
def test_random_concave_polygons_agree_with_the_oracle(seed):
    polygon = random_polygon(5, seed=seed, min_radius=1, max_radius=10)
    result = find_largest_rectangle(polygon)
    assert result is not None
    assert polygon.buffer(1e-9).covers(result.geometry)
    oracle = RectangleOracle(polygon).lower_bound(starts=40, seed=seed, hint=result.geometry)
    assert oracle <= result.area * (1 + 1e-9)


def test_every_inspected_candidate_is_geometrically_and_structurally_consistent():
    candidates = inspect_extremal_rectangles(PENTAGON)

    assert candidates
    best = find_largest_rectangle(PENTAGON)
    assert max(candidate.area for candidate in candidates) == best.area
    for candidate in candidates:
        assert candidate.geometry.is_valid
        assert candidate.area == pytest.approx(candidate.geometry.area, rel=1e-12)
        assert PENTAGON.buffer(1e-9).covers(candidate.geometry)
        assert candidate.contacts
        for contact in candidate.contacts:
            assert PENTAGON.boundary.distance(Point(contact.point)) < 1e-9


def _orientation_distance(first: float, second: float) -> float:
    difference = abs(first - second) % math.pi
    return min(difference, math.pi - difference)


def test_rotation_translation_and_scaling_preserve_solution():
    original = find_largest_rectangle(PENTAGON)
    transformed = translate(
        scale(rotate(PENTAGON, 27.0, origin=(0, 0)), xfact=3.0, yfact=3.0, origin=(0, 0)),
        xoff=1234.0,
        yoff=-987.0,
    )
    result = find_largest_rectangle(transformed)

    assert original is not None and result is not None
    # Rotated coordinates are rounded to doubles, so the transformed input is
    # only approximately similar to the original.
    assert result.area == pytest.approx(original.area * 9.0, rel=1e-9)
    assert _orientation_distance(result.orientation, original.orientation + math.radians(27.0)) < 1e-6
    assert transformed.buffer(1e-6).covers(result.geometry)


def test_large_coordinate_translation_is_exact():
    polygon = Polygon(
        [(1e9, -1e9), (1e9 + 6, -1e9), (1e9 + 6, -1e9 + 4), (1e9, -1e9 + 4)]
    )
    result = find_largest_rectangle(polygon)

    assert result is not None
    assert result.area == 24.0


def test_search_profiles_are_consistent_with_inspection_results():
    profiles = profile_rectangle_search(PENTAGON)

    assert [profile.rectangle_type for profile in profiles] == list(RectangleType)
    for profile in profiles:
        candidates = inspect_extremal_rectangles(PENTAGON, profile.rectangle_type)
        statistics = profile.statistics
        assert statistics.vertex_count == 5
        assert statistics.unique_candidates == len(candidates)
        assert statistics.candidate_tests >= statistics.feasible_candidates
        assert statistics.feasible_candidates >= statistics.matching_candidates
        assert profile.found is bool(candidates)
        assert profile.largest_area == (candidates[0].area if candidates else None)


@pytest.fixture(scope="module")
def shared_search():
    """One fixture amortizes the deliberately expensive independent reference runs."""

    combined = inspect_extremal_rectangles(PENTAGON)
    isolated = {kind: inspect_extremal_rectangles(PENTAGON, kind) for kind in RectangleType}
    return combined, isolated


def test_shared_candidates_equal_union_of_isolated_searches_with_contact_witnesses(shared_search):
    combined, isolated = shared_search
    reference = tuple(candidate for candidates in isolated.values() for candidate in candidates)
    assert combined == reference

    maxima = find_largest_rectangles_by_type(PENTAGON)
    assert set(maxima) == {kind for kind, candidates in isolated.items() if candidates}
    for kind, maximum in maxima.items():
        assert maximum == isolated[kind][0]


def test_shared_search_retains_multiple_labels_for_same_geometric_rectangle(shared_search):
    combined, _ = shared_search
    # Dispatch must test every enabled type, never an else-if classification:
    # some rectangle here satisfies the contact sets of several types.
    labels: dict[tuple, set[RectangleType]] = {}
    for candidate in combined:
        labels.setdefault(candidate.corners, set()).add(candidate.rectangle_type)
    assert any(len(types) >= 2 for types in labels.values())


def test_combined_profile_counts_shared_work_once_and_preserves_type_results():
    contact_types = list(RectangleType)[1:]
    combined = profile_combined_rectangle_search(PENTAGON, enabled_types=contact_types)
    isolated = profile_rectangle_search(PENTAGON, enabled_types=contact_types)
    shared = combined.statistics
    assert shared.reflex_vertex_count == 1
    assert shared.event_count > 0
    assert shared.candidate_tests > 0
    assert shared.contact_signature_evaluations > 0
    assert [profile.rectangle_type for profile in combined.types] == contact_types

    for actual, expected in zip(combined.types, isolated, strict=True):
        assert actual.rectangle_type is expected.rectangle_type
        assert actual.found is expected.found
        assert actual.largest_area == expected.largest_area
        assert actual.statistics.matching_candidates == expected.statistics.matching_candidates
        assert actual.statistics.unique_candidates == expected.statistics.unique_candidates
        # The shared cost belongs to the combined profile, not to every class.
        assert actual.statistics.candidate_tests == 0
        assert actual.statistics.contact_signature_evaluations == 0
        # Every B--F request runs all B--F producers (their dependency
        # closure), so an isolated B--F search repeats the shared work.
        assert expected.statistics.candidate_tests == shared.candidate_tests

    # Adding Type A adds only its convex-vertex pair squares.
    all_types = profile_combined_rectangle_search(PENTAGON)
    type_a, = profile_rectangle_search(PENTAGON, RectangleType.A)
    assert all_types.statistics.candidate_tests == shared.candidate_tests + type_a.statistics.candidate_tests


def test_convex_polygons_have_no_reflex_contact_classes():
    square = [(0, 0), (8, 0), (8, 8), (0, 8)]
    reflex_types = [RectangleType.B, RectangleType.C, RectangleType.D, RectangleType.E]
    convex = profile_combined_rectangle_search(square, enabled_types=reflex_types)
    assert convex.statistics.reflex_vertex_count == 0
    assert convex.statistics.event_count == 0
    assert all(not profile.found for profile in convex.types)
    assert find_largest_rectangle(square, enabled_types=reflex_types) is None

    type_f = find_largest_rectangle(square, enabled_types=[RectangleType.F])
    assert type_f is not None and type_f.rectangle_type is RectangleType.F
    assert type_f.area == 64.0
