# Python API and supported inputs

ProjectMIR's public API has a small answer-oriented layer and separate
research/visualisation layers. All angles are in radians unless a property or
parameter explicitly says degrees.

There is one solver, and it is exact: event orientations, containment,
contact classification and area ranking all use exact arithmetic on the
supplied binary floating-point coordinates. Only the returned geometry and
area are rounded to `float`. Input outside the solver's proven scope raises
`ValueError` instead of returning an unverified answer.

## Supported input

Every rectangle-search function accepts `PolygonInput`, which is either:

- a Shapely `Polygon` without interior rings; or
- an iterable of finite `(x, y)` coordinate pairs describing the outer ring.

The polygon must be non-empty, valid according to Shapely, have positive area,
and contain only finite coordinates. `MultiPolygon`, `GeometryCollection`, and
line/point geometries are not accepted. The ring may be clockwise or
counterclockwise and may repeat its closing point. Native preprocessing
normalizes winding and removes exact adjacent duplicates and exactly collinear
vertices lying between their neighbours (they are not real turns).

After that preprocessing the solver requires, and checks exactly:

- a simple ring (no self-intersection or self-touching);
- **no holes**.

Collinear vertices, including non-adjacent ones, are accepted. Choi, Lee and
Ahn's analysis assumes no three vertices are collinear, so for such input the
solver's completeness is supported by tests against an independent search
rather than by the paper's proof. A polygon with holes raises `ValueError`;
lifting that restriction is tracked as open work in the
[README](../README.md#status).

## Normal answer API

```python
find_largest_rectangle(
    polygon: PolygonInput,
    **options: Unpack[SolverOptionsDict],
) -> RectangleResult | None
```

This is the recommended entry point. `RectangleResult` contains:

| Field | Meaning |
|---|---|
| `geometry` | Shapely polygon of the returned rectangle |
| `area` | The exact maximum area, rounded to the nearest representable value |
| `width`, `height` | Longer and shorter side lengths |
| `orientation` | Longer-side angle in `[0, pi)`; squares use `[0, pi/2)` |
| `orientation_degrees` | Convenience conversion of `orientation` |
| `rectangle_type` | Canonical paper contact type A--F |
| `classification` | Human-readable string such as `"Type C"` |
| `corners` | Four counterclockwise, unclosed coordinates |
| `center` | Rectangle centroid |

`None` means none of the selected types yielded a candidate (including an
empty type selection). Exactly tied maxima report the first type in A--F order.
Because the returned corners are rounded, a corner can lie a rounding error
outside the boundary that the exact rectangle touches.

`largest_rectangle(polygon, **options)` returns only the Shapely geometry. The
`largest_type_a()` through `largest_type_f()` functions likewise return only
geometry for one contact class.

## Solver options

The only option is `enabled_types`:

| Option | Default | Contract |
|---|---:|---|
| `enabled_types` | all A--F | Iterable of `RectangleType` members or case-insensitive letters, e.g. `["B", "F"]`. Restricts the reported classes; duplicates are ignored and results remain in A--F order. |

```python
result = find_largest_rectangle(container, enabled_types=["B", "F"])
by_type = find_largest_rectangles_by_type(container, enabled_types=["B", "F"])
```

An empty `enabled_types=[]` returns no candidates (`None`, an empty tuple, or
an empty dictionary as appropriate). A bare string such as `"BF"` is rejected;
use a list, tuple, set, or other iterable of individual types. Functions with
an explicit `rectangle_type` argument, and `largest_type_a()` through
`largest_type_f()`, search that one type regardless of `enabled_types`.
Disabling a type restricts the answer and can omit the polygon's optimum.

Every B--F request runs all B--F producers, because their breaking
configurations are owned across types (for example, F-only output still needs
E3). Type selection filters the *realized* contact labels of the output; it
does not make a B--F search proportionally cheaper. An A-only search runs only
the Type-A square construction.

Options from earlier releases — `relative_tolerance`, `validate`, `backend`,
`maximum_iterations` and `uniform_orientation_seeds` — have been removed. An
exact solver needs no tolerance, validation always runs, and there is only one
solver. Supplying any of them raises `TypeError` with a migration message.

## Extremal candidate inspection

```python
inspect_extremal_rectangles(polygon, rectangle_type=None, **options)
find_largest_rectangle_of_type(polygon, rectangle_type, **options)
find_largest_rectangles_by_type(polygon, **options)
```

Inspection results are `ExtremalRectangleResult` values. They extend
`RectangleResult` with `contacts`, a tuple of `RectangleContact` records.
Each contact identifies:

- whether it is a boundary-edge corner contact, convex-vertex corner contact,
  or reflex-vertex side contact;
- the rectangle corner or side;
- polygon ring `0` (the only ring the solver accepts);
- the polygon edge or vertex; and
- the contact coordinate.

Candidates are grouped by A--F and sorted by decreasing exact area within each
type. Geometrically identical candidates reached from different contact
families are deduplicated exactly. One rectangle may appear under several
types when it has more contacts than a minimal determining set.

Inspection evaluates every candidate. The maximum-only functions may skip a
candidate whose exact area is strictly below a rectangle already proven
contained, so they are faster but report the same maximum.

## Profiling

```python
profile_combined_rectangle_search(polygon, **options)
profile_rectangle_search(polygon, rectangle_type=None, **options)
```

`profile_combined_rectangle_search` returns a `CombinedSearchProfile` for one
shared inspection. Its `statistics` counts work once:

| Counter | Meaning |
|---|---|
| `vertex_count`, `reflex_vertex_count`, `convex_vertex_count` | Normalized input |
| `event_count` | Staircase topology and external-relation event batches |
| `staircase_snapshots` | Initial staircase constructions (two per active interval) |
| `candidate_tests`, `feasible_candidates` | Exactly contained generator outputs entering classification |
| `contact_signature_evaluations` | Exact contact classifications |
| `matching_candidates`, `unique_candidates` | Accepted visits and deduplicated type-labelled results |
| `elapsed_seconds` | Inspection time |

Its `types` tuple contains per-type matching/unique candidate counts, `found`,
and `largest_area`; shared work and elapsed-time fields in those entries are
zero to prevent double counting.

`profile_rectangle_search` returns one `TypeSearchProfile` per enabled type
(A--F order), or one explicitly requested type. It deliberately runs each class
independently, repeating shared work. Adding its timings or counters does
**not** measure the combined search. To measure normal API latency, time
`find_largest_rectangle` directly.

## Paper structures

```python
staircase(polygon, source_vertex, orientation=0.0, *, tolerance=1e-9)
double_staircase(polygon, source_vertex, orientation=0.0, *, tolerance=1e-9)
event_map(polygon, *, tolerance=1e-9)
```

`source_vertex` is an outer-ring integer index or `(ring, vertex)` pair. These
functions return native pybind11 objects whose documented fields correspond to
Sections 4.1--4.3 of the paper. See the
[paper-to-code guide](paper-to-code.md) for the field mapping.

These are floating-point **visualisation** structures. They accept holes and
degenerate input, take a tolerance, and are not used by the solver, whose
staircases are maintained exactly.

`write_staircase_viewer()` samples those objects and writes a self-contained
HTML trace. It does not launch a server or require a browser-side dependency.

## Visualisation

Install the optional dependency with `python -m pip install ".[plot]"`. The
following functions return Matplotlib figure/axes objects and do not call
`show()`:

- `plot_solution()`;
- `plot_extremal_candidates()`;
- `plot_candidate_contacts()`; and
- `plot_double_staircase()`.

This keeps notebook, script, test, and headless-CI behavior under caller
control. See the [visualisation guide](visualization.md).

## Exceptions

| Condition | Exception |
|---|---|
| Unsupported geometry type or malformed coordinate items | `TypeError` |
| Empty, invalid, non-finite, zero-area, or degenerate polygon | `ValueError` |
| Polygon with holes | `ValueError` |
| Unknown rectangle type | `ValueError` |
| Unknown or removed solver option | `TypeError` (removed options explain why) |
| Invalid staircase ring/vertex reference | `IndexError` |
| Native extension missing | `RuntimeError` |
| Plot function used without Matplotlib | `ImportError` |

## Native C++ API

The native header [`rectangles.hpp`](../cpp/include/projectmir/rectangles.hpp)
contains the geometry, result, inspection, and profiling APIs.
[`paper_structures.hpp`](../cpp/include/projectmir/paper_structures.hpp)
contains the visualisation ray, visibility, staircase, and event structures.
Build and linking instructions are in the [C++ README](../cpp/README.md).
