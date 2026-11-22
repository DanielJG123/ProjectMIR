"""Differential tests for the paper_breaking_configurations test mode.

The default solver scans every vertex/side and corner/edge incidence of each
family (a superset of the journal's Figure 2 breaking configurations). The test
mode scans only the Figure 2 patterns. Agreement here is evidence that the
figure suffices on these polygons; a disagreement would expose either a gap in
the figure or a bug in a generator that the superset was masking.
"""

from __future__ import annotations

import pytest
from shapely import Polygon

from projectmir import find_largest_rectangle, find_largest_rectangles_by_type
from projectmir.geometry import random_polygon

CASES = {
    "triangle": Polygon([(0, 0), (6, 0), (0, 4)]),
    "pentagon": Polygon([(0, 0), (6, 1), (3, 3), (5, 6), (-1, 4)]),
    "hexagon": Polygon([(0, 0), (7, 1), (9, 6), (5, 4), (3, 8), (-1, 5)]),
    "asymmetric_l": Polygon([(0, 0), (5, 0), (5, 2), (2, 2), (2, 4), (0, 4)]),
    "taper": Polygon([(0.0, 0.0), (18.4, 0.0), (15.7, 9.3), (0.0, 9.3)]),
    **{
        f"random_{seed}": random_polygon(5, seed=seed, min_radius=1, max_radius=10)
        for seed in (100, 101, 102)
    },
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_figure2_scan_finds_the_same_optimum(name):
    polygon = CASES[name]
    superset = find_largest_rectangle(polygon)
    paper = find_largest_rectangle(polygon, paper_breaking_configurations=True)
    assert paper.area == superset.area
    assert paper.rectangle_type == superset.rectangle_type


@pytest.mark.parametrize("name", ["pentagon", "hexagon"])
def test_figure2_scan_finds_the_same_per_type_maxima(name):
    polygon = CASES[name]
    superset = find_largest_rectangles_by_type(polygon)
    paper = find_largest_rectangles_by_type(polygon, paper_breaking_configurations=True)
    assert set(paper) == set(superset)
    for rectangle_type, result in superset.items():
        assert paper[rectangle_type].area == result.area, rectangle_type


def test_option_must_be_boolean():
    with pytest.raises(TypeError, match="True or False"):
        find_largest_rectangle(CASES["triangle"], paper_breaking_configurations=1)
