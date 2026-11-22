"""Public geometry API for ProjectMIR."""

from .geometry import (
    CornerType,
    classify_corner,
    line_intersection,
    plot_random_polygons_grid,
    random_polygon,
    square_other_corners,
)

from .rectangles import (
    CombinedSearchProfile,
    Coordinate,
    ContactKind,
    ExtremalRectangleResult,
    RectangleContact,
    RectangleResult,
    RectangleType,
    PolygonInput,
    SearchStatistics,
    SolverOptionsDict,
    TypeSearchProfile,
    find_largest_rectangle,
    find_largest_rectangle_of_type,
    find_largest_rectangles_by_type,
    inspect_extremal_rectangles,
    profile_rectangle_search,
    profile_combined_rectangle_search,
    largest_rectangle,
    largest_type_a,
    largest_type_b,
    largest_type_c,
    largest_type_d,
    largest_type_e,
    largest_type_f,
)

try:
    from .staircases import (
        double_staircase,
        event_map,
        staircase,
        write_staircase_viewer,
    )
    from .visualization import (
        TYPE_COLORS,
        plot_candidate_contacts,
        plot_double_staircase,
        plot_extremal_candidates,
        plot_solution,
    )
except ImportError:
    # Geometry helpers remain importable before the optional native build.
    pass

__all__ = [
    "CombinedSearchProfile",
    "CornerType",
    "classify_corner",
    "line_intersection",
    "plot_random_polygons_grid",
    "random_polygon",
    "square_other_corners",
    "ContactKind",
    "Coordinate",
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
    "profile_combined_rectangle_search",
    "largest_rectangle",
    "largest_type_a",
    "largest_type_b",
    "largest_type_c",
    "largest_type_d",
    "largest_type_e",
    "largest_type_f",
]

if "staircase" in globals():
    __all__ += [
        "staircase", "double_staircase", "event_map", "write_staircase_viewer",
        "TYPE_COLORS", "plot_candidate_contacts", "plot_double_staircase",
        "plot_extremal_candidates", "plot_solution",
    ]
