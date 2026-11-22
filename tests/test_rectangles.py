import math

import pytest
from shapely import Polygon


native = pytest.importorskip("projectmir._rectangles")
from projectmir.rectangles import (
    ContactKind,
    ExtremalRectangleResult,
    RectangleResult,
    RectangleType,
    find_largest_rectangle,
    find_largest_rectangle_of_type,
    find_largest_rectangles_by_type,
    inspect_extremal_rectangles,
    largest_rectangle,
    largest_type_a,
    largest_type_f,
    profile_combined_rectangle_search,
    profile_rectangle_search,
)


def test_type_a_returns_the_container_square():
    container = Polygon([(0, 0), (4, 0), (4, 4), (0, 4)])
    result = largest_type_a(container)
    assert result is not None
    assert result.area == pytest.approx(16.0)
    assert container.covers(result)


def test_overall_api_accepts_coordinate_sequence():
    result = largest_rectangle(
        [(0, 0), (3, 0), (3, 2), (0, 2)],
    )
    assert result is not None
    assert result.area == pytest.approx(6.0, rel=2e-3)


def test_high_level_result_contains_measurements_and_classification():
    container = Polygon([(0, 0), (4, 0), (4, 4), (0, 4)])
    result = find_largest_rectangle(container)

    assert isinstance(result, RectangleResult)
    assert result.geometry.area == pytest.approx(16.0)
    assert result.area == pytest.approx(16.0)
    assert (result.width, result.height) == pytest.approx((4.0, 4.0))
    assert result.orientation_degrees == pytest.approx(0.0)
    assert result.center == pytest.approx((2.0, 2.0))
    assert result.rectangle_type is RectangleType.A
    assert result.classification == "Type A"
    assert len(result.corners) == 4
    assert container.covers(result.geometry)


def test_rotated_result_reports_long_side_orientation():
    container = Polygon([(0, 0), (2, 2), (1, 3), (-1, 1)])
    result = find_largest_rectangle(container)

    assert result is not None
    assert result.area == pytest.approx(4.0)
    assert result.width == pytest.approx(2 * 2**0.5)
    assert result.height == pytest.approx(2**0.5)
    assert result.orientation_degrees == pytest.approx(45.0)


def test_invalid_polygon_is_rejected():
    with pytest.raises(ValueError):
        largest_type_a([(0, 0), (1, 0)])


@pytest.mark.parametrize(
    ("polygon", "message"),
    [
        ([(0, 0), (2, 2), (0, 2), (2, 0)], "polygon must be valid"),
        ([(0, 0), (1, 0), (float("nan"), 1)], "coordinates must be finite"),
    ],
)
def test_high_level_api_rejects_bad_geometry(polygon, message):
    with pytest.raises(ValueError, match=message):
        find_largest_rectangle(polygon)


def test_solver_options_are_checked_before_native_execution():
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    with pytest.raises(TypeError, match="unknown solver option"):
        find_largest_rectangle(square, mystery_option=True)
    with pytest.raises(TypeError, match="relative_tolerance.*was removed"):
        find_largest_rectangle(square, relative_tolerance=1e-8)


@pytest.mark.parametrize("option", ["maximum_iterations", "uniform_orientation_seeds"])
@pytest.mark.parametrize("value", [0, 1, 1000])
def test_removed_sampling_options_raise_migration_error(option, value):
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    with pytest.raises(TypeError, match=f"{option}.*was removed; remove it"):
        find_largest_rectangle(square, **{option: value})


def test_native_options_do_not_offer_obsolete_controls():
    options = native.SolverOptions()
    for removed in ("maximum_iterations", "uniform_orientation_seeds",
                    "relative_tolerance", "validate", "backend"):
        assert not hasattr(options, removed)


def test_inspection_returns_distinct_type_a_candidates_with_contacts():
    # Exactly representable octagon: its two diameter squares have side 3
    # (axis aligned) and diagonal 4 (at 45 degrees). A floating-point regular
    # octagon would not do: cos(pi/2) != 0 makes one square stick out.
    octagon = [(2, 0), (1.5, 1.5), (0, 2), (-1.5, 1.5),
               (-2, 0), (-1.5, -1.5), (0, -2), (1.5, -1.5)]
    candidates = inspect_extremal_rectangles(octagon, RectangleType.A)

    assert len(candidates) == 2
    assert all(isinstance(candidate, ExtremalRectangleResult) for candidate in candidates)
    assert all(candidate.rectangle_type is RectangleType.A for candidate in candidates)
    assert [candidate.area for candidate in candidates] == [9.0, 8.0]
    assert [candidate.orientation_degrees for candidate in candidates] == pytest.approx([0.0, 45.0])
    assert all(len(candidate.contacts) == 4 for candidate in candidates)
    assert all(
        contact.kind is ContactKind.CORNER_AT_CONVEX_VERTEX
        and contact.polygon_ring == 0
        and contact.polygon_vertex is not None
        and contact.polygon_edge is None
        and contact.rectangle_corner is not None
        and contact.rectangle_side is None
        for candidate in candidates
        for contact in candidate.contacts
    )


def test_largest_candidate_of_one_and_each_type():
    square = Polygon([(0, 0), (4, 0), (4, 4), (0, 4)])
    type_a = find_largest_rectangle_of_type(square, "a")
    by_type = find_largest_rectangles_by_type(square)

    assert type_a is not None
    assert type_a.rectangle_type is RectangleType.A
    assert type_a.area == pytest.approx(16.0)
    assert by_type[RectangleType.A].area == pytest.approx(type_a.area)
    assert all(key is result.rectangle_type for key, result in by_type.items())

    with pytest.raises(ValueError, match="one of A, B, C, D, E, or F"):
        find_largest_rectangle_of_type(square, "unknown")


def test_reflex_side_contact_identifies_both_features():
    hexagon = Polygon([(0, 0), (7, 1), (9, 6), (5, 4), (3, 8), (-1, 5)])
    candidate = find_largest_rectangle_of_type(hexagon, RectangleType.C)

    assert candidate is not None
    side_contacts = [
        contact
        for contact in candidate.contacts
        if contact.kind is ContactKind.SIDE_AT_REFLEX_VERTEX
    ]
    assert side_contacts
    assert all(contact.polygon_ring == 0 for contact in side_contacts)
    assert all(contact.polygon_vertex == 3 for contact in side_contacts)
    assert all(contact.rectangle_side is not None for contact in side_contacts)
    assert all(contact.rectangle_corner is None for contact in side_contacts)


def test_enabled_types_are_canonicalized_and_respected_by_aggregate_apis():
    square = Polygon([(0, 0), (4, 0), (4, 4), (0, 4)])
    options = {
        "enabled_types": ["f", RectangleType.A, "F"],
    }
    candidates = inspect_extremal_rectangles(square, **options)
    assert {candidate.rectangle_type for candidate in candidates} == {
        RectangleType.A, RectangleType.F
    }
    assert [candidate.rectangle_type for candidate in candidates] == sorted(
        candidate.rectangle_type for candidate in candidates
    )
    assert list(find_largest_rectangles_by_type(square, **options)) == [
        RectangleType.A, RectangleType.F
    ]
    assert [profile.rectangle_type for profile in profile_rectangle_search(square, **options)] == [
        RectangleType.A, RectangleType.F
    ]
    combined = profile_combined_rectangle_search(square, **options)
    assert [profile.rectangle_type for profile in combined.types] == [
        RectangleType.A, RectangleType.F
    ]
    assert find_largest_rectangle(square, **options).rectangle_type is RectangleType.A

    # A generator is accepted as well as a reusable list, and excluding Type A
    # changes the square's winning classification without losing its geometry.
    result = find_largest_rectangle(
        square, **{**options, "enabled_types": (kind for kind in ["f", "F"])}
    )
    assert result is not None and result.rectangle_type is RectangleType.F
    assert result.area == pytest.approx(16.0, rel=2e-5)


def test_empty_type_selection_does_no_search_but_explicit_type_overrides_it():
    square = [(0, 0), (4, 0), (4, 4), (0, 4)]
    options = {"enabled_types": []}

    assert find_largest_rectangle(square, **options) is None
    assert largest_rectangle(square, **options) is None
    assert inspect_extremal_rectangles(square, **options) == ()
    assert find_largest_rectangles_by_type(square, **options) == {}
    assert profile_rectangle_search(square, **options) == ()
    combined = profile_combined_rectangle_search(square, **options)
    assert combined.types == ()
    assert combined.statistics.candidate_tests == 0

    assert largest_type_a(square, **options).area == pytest.approx(16.0)
    assert find_largest_rectangle_of_type(square, "A", **options).area == pytest.approx(16.0)
    assert len(inspect_extremal_rectangles(square, "A", **options)) == 1
    explicit_profile, = profile_rectangle_search(square, "A", **options)
    assert explicit_profile.found and explicit_profile.rectangle_type is RectangleType.A
    # The staircase/F producers must obey the same explicit-request override.
    assert largest_type_f(square, **options).area == 16.0
    assert find_largest_rectangle_of_type(square, "F", **options).rectangle_type is RectangleType.F


def test_enabled_types_reject_unknown_class():
    with pytest.raises(ValueError, match="one of A, B, C, D, E, or F"):
        find_largest_rectangle(
            [(0, 0), (4, 0), (4, 4), (0, 4)], enabled_types=["A", "unknown"]
        )
