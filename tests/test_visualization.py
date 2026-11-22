import math

import matplotlib
from shapely import Polygon

matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt

from projectmir import (
    RectangleType,
    find_largest_rectangle,
    find_largest_rectangle_of_type,
    inspect_extremal_rectangles,
    plot_candidate_contacts,
    plot_double_staircase,
    plot_extremal_candidates,
    plot_solution,
)


def test_solution_and_contact_plots_explain_the_result():
    square = Polygon([(0, 0), (4, 0), (4, 4), (0, 4)])
    solution = find_largest_rectangle(square)
    candidate = find_largest_rectangle_of_type(square, RectangleType.A)

    solution_figure, solution_axes = plot_solution(square, solution)
    contact_figure, contact_axes = plot_candidate_contacts(square, candidate)
    try:
        assert "Largest interior rectangle" in solution_axes.get_title(loc="left")
        assert len(solution_axes.patches) >= 2
        assert "Type A contacts" in contact_axes.get_title(loc="left")
        assert len(contact_axes.collections) == 4
        assert any("C0" in text.get_text() for text in contact_axes.texts)
    finally:
        plt.close(solution_figure)
        plt.close(contact_figure)


def test_candidate_overlay_and_type_facets():
    # Exactly representable, so both diameter squares are exactly contained.
    octagon = [(2, 0), (1.5, 1.5), (0, 2), (-1.5, 1.5),
               (-2, 0), (-1.5, -1.5), (0, -2), (1.5, -1.5)]
    candidates = inspect_extremal_rectangles(octagon, RectangleType.A)

    overlay_figure, overlay_axes = plot_extremal_candidates(octagon, candidates)
    facet_figure, facet_axes = plot_extremal_candidates(
        octagon, candidates, separate_by_type=True, show_contacts="none"
    )
    try:
        assert "2 distinct results" in overlay_axes.get_title(loc="left")
        assert overlay_axes.get_legend() is not None
        assert len(facet_axes) == 1
        assert "Type A" in facet_axes[0].get_title(loc="left")
    finally:
        plt.close(overlay_figure)
        plt.close(facet_figure)


def test_double_staircase_snapshot_shows_axes_and_both_chains():
    notch = Polygon(
        [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)]
    )
    figure, axes = plot_double_staircase(notch, 4, orientation=math.radians(5))
    try:
        labels = {line.get_label() for line in axes.lines}
        assert "Sθ(u)" in labels
        assert "Sθ+π/2(u)" in labels
        assert "Double staircase" in axes.get_title(loc="left")
        assert len(axes.collections) > 2
    finally:
        plt.close(figure)
