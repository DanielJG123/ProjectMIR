"""Public contracts of the exact, scope-checked solver."""

import pytest
from shapely import Polygon

pytest.importorskip("projectmir._rectangles")
from projectmir import (
    RectangleType,
    find_largest_rectangle,
    find_largest_rectangles_by_type,
    inspect_extremal_rectangles,
    profile_combined_rectangle_search,
)


def test_triangle_answer_inspection_and_masks():
    triangle = [(0, 0), (6, 0), (1, 4)]
    result = find_largest_rectangle(triangle)
    assert result is not None
    assert result.area == 6
    assert result.rectangle_type == RectangleType.F
    assert Polygon(triangle).buffer(1e-12).covers(result.geometry)
    candidates = inspect_extremal_rectangles(triangle, enabled_types=["F"])
    assert candidates
    assert max(c.area for c in candidates) == result.area
    assert all(c.rectangle_type == RectangleType.F and c.contacts for c in candidates)
    by_type = find_largest_rectangles_by_type(triangle, enabled_types=["F"])
    assert by_type[RectangleType.F].area == result.area


def test_exact_type_a_runs_no_staircase():
    square = [(0, 0), (3, 4), (-1, 7), (-4, 3)]
    result = find_largest_rectangle(square, enabled_types=["A"])
    assert result.area == 25
    profile = profile_combined_rectangle_search(square, enabled_types=["A"])
    assert profile.statistics.event_count == 0
    assert profile.types[0].largest_area == 25


def test_polygon_with_hole_raises_instead_of_answering():
    polygon = Polygon([(0, 0), (5, 0), (5, 5), (0, 5)], [[(1, 1), (2, 1), (2, 2), (1, 2)]])
    with pytest.raises(ValueError, match="requires"):
        find_largest_rectangle(polygon)


@pytest.mark.parametrize("vertices", [
    # Three or more collinear vertices, including non-adjacent ones.
    [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)],
    [(0, 0), (6, 0), (6, 6), (3, 3), (0, 6)],
    [(0, 0), (4, 0), (4, 2), (2, 2), (2, 4), (0, 4)],
    [(0, 0), (3, 0), (3, 1), (2, 1), (2, 2), (1, 2), (1, 3), (0, 3)],
], ids=["collinear-top", "collinear-diagonal", "symmetric-L", "staircase"])
def test_collinear_input_is_solved_and_not_beaten_by_the_oracle(vertices):
    from _oracle import RectangleOracle

    polygon = Polygon(vertices)
    result = find_largest_rectangle(vertices)
    assert result is not None
    assert polygon.buffer(1e-9).covers(result.geometry)
    oracle = RectangleOracle(polygon).lower_bound(starts=40, hint=result.geometry)
    assert oracle <= result.area * (1 + 1e-9)
    assert oracle == pytest.approx(result.area, rel=1e-7)


def test_redundant_consecutive_collinear_vertices_are_removed_first():
    # (3, 0) lies on the edge between (0, 0) and (6, 0); it is not a real turn.
    result = find_largest_rectangle([(0, 0), (3, 0), (6, 0), (6, 4), (0, 4)])
    assert result is not None and result.area == 24


@pytest.mark.parametrize("option", ["backend", "relative_tolerance", "validate",
                                    "maximum_iterations", "uniform_orientation_seeds"])
def test_removed_options_raise_a_migration_error(option):
    with pytest.raises(TypeError, match="was removed"):
        find_largest_rectangle([(0, 0), (6, 0), (1, 4)], **{option: 1})


def test_empty_selection_runs_no_search():
    triangle = [(0, 0), (6, 0), (1, 4)]
    assert find_largest_rectangle(triangle, enabled_types=[]) is None
