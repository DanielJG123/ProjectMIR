"""Independent area bounds, not comparisons with the same solver's outputs."""
import math

import pytest
from shapely import Polygon, MultiPoint
from shapely.affinity import rotate, translate

from projectmir import find_largest_rectangle, find_largest_rectangle_of_type


@pytest.mark.parametrize("angle", [-43.217, 7.123, 33.719, 87.341])
def test_scalene_triangle_attains_half_area_at_arbitrary_rotation(angle):
    # Every inscribed parallelogram has at most half a triangle's area.
    # The midpoint construction on the longest side attains this bound.
    polygon = rotate(Polygon([(0, 0), (8, 0), (1.7, 3.4)]), angle, origin=(0, 0))
    result = find_largest_rectangle(polygon)
    assert result is not None
    assert result.area == pytest.approx(polygon.area / 2, rel=2e-8)
    assert polygon.buffer(1e-9).covers(result.geometry)


@pytest.mark.parametrize("angle", [0, 17.139, 71.731])
def test_ellipse_bound_constructs_non_square_optimum(angle):
    # Under the inverse ellipse map, every rectangle becomes a parallelogram
    # in the unit disk. Its area is <=2, hence the original area is <=2*a*b.
    # Four 45-degree points make that bound attainable in this polygon.
    # Regression: the previous sampled solver returned about 9.722 at 17.139
    # degrees, despite the provable and attainable optimum of 12.
    a, b = 4.0, 1.5
    angles = [math.pi / 4 + i * math.pi / 2 for i in range(4)]
    angles += [0.17, 1.91, 3.46, 5.28]
    polygon = MultiPoint([(a * math.cos(t), b * math.sin(t)) for t in angles]).convex_hull
    polygon = translate(rotate(polygon, angle, origin=(0, 0)), 123.4, -72.1)
    result = find_largest_rectangle(polygon)
    assert result is not None
    assert result.area == pytest.approx(2 * a * b, rel=2e-8)
    assert polygon.buffer(1e-8).covers(result.geometry)


def test_very_thin_triangle_attains_exactly_the_analytic_area_bound():
    # Regression from the floating-point solver: a fixed feasibility tolerance
    # once admitted an area 43% above the possible maximum. Exact predicates
    # neither inflate nor shrink this optimum.
    polygon = Polygon([(0, 0), (1, 0), (.3, 1e-11)])
    result = find_largest_rectangle_of_type(polygon, "F")
    assert result is not None
    assert result.area == pytest.approx(polygon.area / 2, rel=1e-15, abs=0)
    assert polygon.buffer(1e-17).covers(result.geometry)


def test_maximum_api_does_not_shrink_the_inspection_optimum():
    polygon = Polygon([(0, 0), (6, 0), (6, 4), (0, 4)])
    answer = find_largest_rectangle(polygon, enabled_types=["F"])
    inspection = find_largest_rectangle_of_type(polygon, "F")
    assert answer is not None and inspection is not None
    assert answer.area == inspection.area
    assert answer.corners == inspection.corners


@pytest.mark.parametrize("horizontal_scale", [1.0, 1.1])
def test_type_c_keeps_simultaneous_vertex_contacts(horizontal_scale):
    # Both opposite corner contacts occur at polygon vertices; a third
    # contact is the reflex vertex (0,1) on the top side. The non-square
    # fixture cannot be rescued by Type A's square enumeration.
    coordinates = [(-1, -1), (1.5, -1.5), (1, 1), (.2, 1.4),
                   (0, 1), (-.2, 1.5), (-1.5, 1.5)]
    polygon = Polygon([(horizontal_scale*x, y) for x, y in coordinates])
    witness = Polygon([(-horizontal_scale, -1), (horizontal_scale, -1),
                       (horizontal_scale, 1), (-horizontal_scale, 1)])
    angle = math.degrees(.319127)
    polygon = rotate(polygon, angle, origin=(0, 0))
    witness = rotate(witness, angle, origin=(0, 0))
    assert polygon.buffer(1e-12).covers(witness)

    answer = find_largest_rectangle(polygon, enabled_types=["C"])
    inspected = find_largest_rectangle_of_type(polygon, "C")
    assert answer is not None and inspected is not None
    assert answer.rectangle_type.value == "C"
    assert answer.area >= witness.area*(1-2e-9)
    assert answer.area == inspected.area
    assert polygon.buffer(1e-9).covers(answer.geometry)
