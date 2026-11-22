"""Containment and input-normalization regressions."""

import pytest
from shapely import Point, Polygon

from projectmir import (
    RectangleType,
    find_largest_rectangle,
    find_largest_rectangle_of_type,
    inspect_extremal_rectangles,
    profile_combined_rectangle_search,
)
from projectmir import _rectangles as native
from projectmir.staircases import event_map


def thin_notch(half_width=1e-7):
    # A deep, narrow notch whose rim edges are slightly tilted, so that no
    # three vertices are collinear.
    return Polygon([
        (0, 0), (10, 0), (10, 10), (5 + half_width, 9.9),
        (5 + half_width, 1), (5 - half_width, 1),
        (5 - half_width, 9.95), (0, 10),
    ])


def test_type_a_cannot_cover_a_deep_notch_just_because_its_area_is_small():
    polygon = thin_notch()
    assert inspect_extremal_rectangles(polygon, RectangleType.A) == ()

    # Rejecting Type A is only half the regression: the public solver must
    # still find a useful feasible rectangle beside the narrow excluded strip.
    result = find_largest_rectangle(polygon)
    assert result is not None
    assert result.area > 49
    assert not result.geometry.covers(Point(5, 5))
    assert polygon.buffer(1e-9).covers(result.geometry)


@pytest.mark.parametrize("factor", [1.0, 1e-5, 1e-9])
def test_preprocessing_preserves_real_turns_independently_of_scale(factor):
    polygon = Polygon([(factor * x, factor * y) for x, y in thin_notch().exterior.coords])
    # No candidate search is necessary to inspect normalization/classification.
    profile = profile_combined_rectangle_search(polygon, enabled_types=[])
    assert profile.statistics.vertex_count == 8
    assert profile.statistics.reflex_vertex_count == 2
    assert profile.statistics.convex_vertex_count == 6


def test_short_edges_are_not_merged_across_a_real_notch():
    polygon = thin_notch(half_width=1e-10)
    profile = profile_combined_rectangle_search(polygon, enabled_types=[])
    assert profile.statistics.vertex_count == 8
    assert profile.statistics.reflex_vertex_count == 2
    assert profile.statistics.convex_vertex_count == 6
    assert find_largest_rectangle_of_type(polygon, RectangleType.A) is None


@pytest.mark.parametrize("factor", [1.0, 1e-5, 1e-9])
def test_contained_square_remains_available_at_small_coordinate_scales(factor):
    polygon = Polygon([(0, 0), (4 * factor, 0), (4 * factor, 4 * factor), (0, 4 * factor)])
    result = find_largest_rectangle_of_type(polygon, RectangleType.A)
    assert result is not None
    assert result.area == pytest.approx(16 * factor * factor, rel=1e-15, abs=0)
    assert polygon.covers(result.geometry)


def test_hole_turns_are_classified_relative_to_the_free_domain_in_event_maps():
    # The solver rejects holes, but the visualisation event maps accept them.
    factor = 1e-5
    polygon = Polygon(
        [(0, 0), (8 * factor, 0), (8 * factor, 8 * factor), (0, 8 * factor)],
        [[(3 * factor, 3 * factor), (3 * factor, 5 * factor),
          (5 * factor, 5 * factor), (5 * factor, 3 * factor)]],
    )
    mapping = event_map(polygon)
    assert {(ref.ring, ref.vertex) for ref in mapping.reflex_vertices} == {
        (1, 0), (1, 1), (1, 2), (1, 3)
    }


def test_visibility_does_not_bridge_a_narrow_gap_between_grazing_vertices():
    polygon = Polygon([
        (0, 0), (10, 0), (10, 5), (5 + 1e-7, 5), (5 + 1e-7, 1),
        (5 - 1e-7, 1), (5 - 1e-7, 5), (2, 5), (2, 10), (1, 10), (1, 5), (0, 5),
    ])
    # The segment from reflex vertex 10 to vertex 2 lies on y=5. Its endpoints
    # and both notch tips are boundary points; only a very short open interval
    # between those tips is outside. Distance tolerance must not seal the gap.
    mapping = event_map(polygon, tolerance=1e-6)
    rays = [event for event in mapping.events_for(0, 10) if event.kind == native.EventKind.RAY]
    assert rays
    assert not any(
        event.first is not None and event.first.ring == 0 and event.first.vertex == 2
        for event in rays
    )
