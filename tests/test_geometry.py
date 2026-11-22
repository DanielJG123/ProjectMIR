import pytest
from shapely.geometry import LineString, Point
from shapely.geometry.polygon import LinearRing

from projectmir import (
    CornerType,
    classify_corner,
    line_intersection,
    plot_random_polygons_grid,
    random_polygon,
    square_other_corners,
)


def test_classifies_corner_for_both_windings():
    assert classify_corner((0, 0), (1, 0), (1, 1), False) == (CornerType.CONVEX, 90.0)
    assert classify_corner((0, 0), (1, 0), (1, -1), True) == (CornerType.CONVEX, 90.0)
    assert classify_corner((0, 0), (1, 0), (1, 1), True) == (CornerType.CONCAVE, 270.0)
    assert classify_corner((0, 0), (1, 0), (2, 0), False) == (CornerType.COLLINEAR, 180.0)


def test_accepts_shapely_points():
    corner_type, angle = classify_corner(Point(0, 0), Point(1, 0), Point(1, 1), False)
    assert corner_type == "convex"
    assert angle == pytest.approx(90.0)


def test_returns_non_right_interior_angle():
    corner_type, angle = classify_corner((0, 0), (1, 0), (2, 1), False)
    assert corner_type == CornerType.CONVEX
    assert angle == pytest.approx(135.0)


def test_line_intersection_point_disjoint_and_overlap():
    point = line_intersection((0, 0), (2, 2), (0, 2), (2, 0))
    assert point is not None and point.equals(Point(1, 1))
    assert line_intersection((0, 0), (1, 0), (2, 0), (3, 0)) is None
    overlap = line_intersection((0, 0), (3, 0), (1, 0), (2, 0))
    assert overlap is not None and overlap.equals(LineString([(1, 0), (2, 0)]))


def test_square_other_corners_from_opposite_corners():
    assert square_other_corners((0, 0), (2, 2)) == ((0.0, 2.0), (2.0, 0.0))
    assert square_other_corners(Point(0, 0), Point(2, 0)) == (
        (1.0, 1.0),
        (1.0, -1.0),
    )


def test_square_other_corners_rejects_coincident_points():
    with pytest.raises(ValueError):
        square_other_corners((1, 1), (1, 1))


def test_random_polygon_is_valid_reproducible_and_oriented():
    first = random_polygon(12, seed=42)
    second = random_polygon(12, seed=42)
    assert first.equals_exact(second, tolerance=0)
    assert first.is_valid and len(first.exterior.coords) == 13
    assert LinearRing(first.exterior.coords).is_ccw
    assert not LinearRing(random_polygon(5, seed=1, clockwise=True).exterior.coords).is_ccw


@pytest.mark.parametrize("vertices", [0, 2])
def test_rejects_too_few_vertices(vertices):
    with pytest.raises(ValueError):
        random_polygon(vertices)


def test_random_polygon_grid_is_reproducible_and_non_overlapping():
    import matplotlib

    matplotlib.use("Agg", force=True)
    figure, axes, polygons = plot_random_polygons_grid(
        5, vertices=6, max_radius=2, gap=0.5, seed=42, show=False
    )
    try:
        assert len(polygons) == 5
        assert len(axes.patches) == 5
        assert all(
            not first.intersects(second)
            for index, first in enumerate(polygons)
            for second in polygons[index + 1 :]
        )
    finally:
        import matplotlib.pyplot as plt

        plt.close(figure)
