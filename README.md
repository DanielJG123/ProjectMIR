# ProjectMIR

> **Superseded.** ProjectMIR was the first iteration of the author's dissertation project and is
> kept here, read-only, as a record of that iteration. For new work, use its successors:
> [exact-max-rectangle](https://github.com/DanielJG123/exact-max-rectangle) (the solver, also
> [on PyPI](https://pypi.org/project/exact-max-rectangle/)) and
> [pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) (the exact
> ray-shooting and visibility library it uses).

ProjectMIR finds a maximum-area rectangle of arbitrary orientation contained
in a simple polygon. The public Python API accepts a Shapely polygon or plain
coordinates and returns the rectangle geometry, dimensions, orientation,
centre, area, and extremal contact classification.

The implementation follows Yujin Choi, Seungjun Lee, and Hee-Kap Ahn,
[*Maximum-Area Rectangles in a Simple Polygon*](https://arxiv.org/abs/1910.08686)
(2019), and the journal article
[*Maximum-area and maximum-perimeter rectangles in polygons*](https://doi.org/10.1016/j.comgeo.2020.101710)
(2021): the six canonical contact classes A--F, staircases maintained over a
full rotation of the axes, and the per-type maximal and breaking
configurations. Only the maximum-area problem is in scope.

There is one solver, and it is **exact**. Event orientations are exact
algebraic numbers, and containment, contact classification and area ranking
are decided with exact arithmetic on the supplied binary floating-point
coordinates. Only the returned geometry and area are rounded to `float`.
There is no tolerance, orientation grid or iteration budget.

## Status

| Topic | State |
|---|---|
| Correctness | Exact. Constructed optima are reproduced exactly; an independent local-search oracle that shares no code with the solver has never beaten it (tests include randomized polygons). |
| Input scope | Hole-free simple polygons, including polygons with collinear vertices. Polygons with holes raise `ValueError` rather than returning an unverified answer. The paper assumes no three vertices are collinear; for collinear input, completeness is supported by tests against an independent search, not by the paper's proof. |
| Complexity | Not yet the paper's `O(kn^2 log n)`. The staircases are maintained with local exact updates, but candidate evaluation still scans polygon features per family, and Type F evaluates each discovered family over a full turn. |
| Runtime | Small inputs only: about 2--7 s for 5--6 vertices and 30--120 s for 8--12 vertices on a desktop, depending on coordinate bit-length (integer coordinates are faster). |

Open work, in priority order: practical runtime without weakening exactness;
the paper's complexity in the main sweep (event-driven candidate evaluation
instead of per-family feature scans); holes; and a completeness argument for
collinear vertices, which are accepted on the strength of tests.

```python
from projectmir import find_largest_rectangle

result = find_largest_rectangle([(0, 0), (6, 0), (1, 4)])
print(result.area)  # 6.0: the analytic triangle optimum (half its area)
```

For a section-by-section bridge from the paper's definitions, Types A--F,
lemmas, staircases, and rotation events to concrete C++ and Python symbols, see
the [paper-to-code guide](docs/paper-to-code.md). The
[A–F coverage ledger](docs/candidate-coverage.md) connects the maintained
staircases to rectangle generation and exact output reduction; the
[full-rotation coverage argument](docs/staircase-completeness.md) covers the
staircase topology, and the [B1 guide](docs/maintained-b1.md) the first
staircase consumer. The [moving-staircase code map](docs/staircase-code-map.md)
labels the components of the staircase engine.

## Requirements and installation

ProjectMIR supports Python 3.11 and newer. Building from source requires CMake
3.20+, Ninja, a C++17 compiler, and Boost 1.70+ headers. The Python build
dependencies are installed automatically by pip.

| Platform | Suggested native prerequisites |
|---|---|
| Debian/Ubuntu | `sudo apt-get install build-essential cmake ninja-build libboost-dev` |
| macOS/Homebrew | `brew install cmake ninja boost` plus Xcode Command Line Tools |
| Windows | Visual Studio Build Tools or MinGW-w64, CMake, Ninja, and a matching Boost installation discoverable by CMake |

From the repository root:

```console
python -m pip install .
```

For an isolated editable development environment:

```console
python -m venv .venv
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
python -m pytest
```

Activate the virtual environment between the first and second commands using
the command appropriate for your shell. The optional `plot` extra installs
Matplotlib without the rest of the test dependencies:

```console
python -m pip install ".[plot]"
```

Native-only CMake instructions are in the [C++ README](cpp/README.md).

## Minimal example

```python
from shapely import Polygon
from projectmir import find_largest_rectangle

container = Polygon([(0, 0), (6, 0), (6, 4), (0, 4)])
result = find_largest_rectangle(container)

if result is not None:
    print(result.geometry.wkt)
    print(result.area)                 # 24.0
    print(result.width, result.height) # 6.0, 4.0
    print(result.orientation_degrees)  # 0.0
    print(result.classification)       # Type F for this rectangle
```

`result.geometry` is an ordinary Shapely `Polygon`. `orientation` is in
radians in `[0, pi)` along the longer side; `orientation_degrees` is the same
measurement in degrees. A square is canonicalized to `[0, pi/2)` because it
has no unique longer side. `rectangle_type` is a `RectangleType` enum value.

Coordinate sequences work directly:

```python
result = find_largest_rectangle([(0, 0), (3, 0), (3, 2), (0, 2)])
```

Use `largest_rectangle(polygon)` if only Shapely geometry is wanted. The
research-facing functions `largest_type_a` through `largest_type_f` run one
contact class, while `staircase`, `double_staircase`, and `event_map` expose
floating-point versions of the paper structures for visualisation.

## Inspecting extremal rectangles

Candidate inspection is deliberately separate from the one-answer API:

```python
from projectmir import (
    RectangleType,
    find_largest_rectangle_of_type,
    find_largest_rectangles_by_type,
    inspect_extremal_rectangles,
)

# Every distinct candidate found, grouped A--F and largest first per type.
candidates = inspect_extremal_rectangles(container)

# Restrict the search to one paper contact class.
type_c_candidates = inspect_extremal_rectangles(container, RectangleType.C)
largest_c = find_largest_rectangle_of_type(container, "C")

# Share candidate generation for a chosen subset of contact classes.
selected = inspect_extremal_rectangles(container, enabled_types=["B", "F"])

# One maximum for every type represented in this polygon.
largest_by_type = find_largest_rectangles_by_type(container)
for rectangle_type, candidate in largest_by_type.items():
    print(rectangle_type, candidate.area, candidate.orientation_degrees)
    for contact in candidate.contacts:
        print(contact.kind, contact.polygon_ring, contact.point)
```

Each `ExtremalRectangleResult` has the same geometry and measurements as the
normal result plus structured `contacts`. A contact identifies its rectangle
corner or side, its polygon ring, its polygon vertex or edge, and the contact
point. Ring `0` is the outer boundary; ring `r > 0` is hole `r - 1`.

Inspection returns every exactly contained extremal candidate the generators
produce, classified by its realized contacts. Identical geometry reached from
different contact families is deduplicated exactly. Because there can be many
candidates, inspection is intended for debugging and experiments rather than
the normal one-answer workflow; it is also slower, since the maximum-only call
skips candidates that cannot beat a rectangle already proven contained.

All aggregate search functions accept `enabled_types=["B", "F"]`; the default
is all A--F. Types B--F share candidate generation, and each geometry is tested
against every enabled contact predicate. Explicit per-type functions always
search their named class. An empty selection produces no results.

For reproducible work measurements, `profile_combined_rectangle_search(polygon)`
reports staircase-event, candidate and contact-signature counts once,
alongside per-type candidate totals. `profile_rectangle_search(polygon)` runs
classes independently to measure isolated costs; those costs must not be
summed to estimate the combined search.

## Visualisation

Install the optional plotting dependency with `python -m pip install
".[plot]"`. The plotting API is deliberately explanatory: area is encoded by
candidate opacity, A--F types have stable colours, maxima receive heavier
outlines, and contacts highlight the actual supporting polygon edge or vertex
and rectangle corner or side.

```python
from projectmir import (
    find_largest_rectangle,
    inspect_extremal_rectangles,
    plot_candidate_contacts,
    plot_extremal_candidates,
    plot_solution,
)

result = find_largest_rectangle(container)
plot_solution(container, result)

candidates = inspect_extremal_rectangles(container)
plot_extremal_candidates(container, candidates)
plot_extremal_candidates(container, candidates, separate_by_type=True)

# Inspection results contain contacts; choose any candidate to explain it.
plot_candidate_contacts(container, candidates[0])
```

`plot_double_staircase(...)` provides a labelled static snapshot. The HTML
viewer below animates the full quarter-turn, marks critical event orientations,
distinguishes the two staircase chains, and renders oblique boundary segments
with dashed lines. See [Visualisation guide](docs/visualization.md) for the
complete visual vocabulary and API details.

## Input model and exactness

Inputs must be finite, non-empty, valid Shapely polygons with positive area,
or an outer-ring coordinate iterable satisfying the same conditions. Shapely
`MultiPolygon`, `GeometryCollection`, line, and point inputs are rejected.
Ring winding and a repeated closing coordinate are normalized internally, and
exactly redundant vertices (duplicates, or collinear with both neighbours) are
removed.

The solver then requires a hole-free simple polygon; a polygon with holes
raises `ValueError`. Collinear vertices, adjacent or not, are accepted. Within
that scope:

- coordinates are the exact binary values supplied, so adjacent doubles stay
  distinct and short real features are never merged;
- every event orientation is an exact algebraic number and every predicate is
  decided exactly; floating-point interval filters are used only to *prove*
  outcomes quickly, with exact fallbacks when they are inconclusive;
- exactly tied optima report the first type in A--F order; and
- the reported area and corners are the exact optimum rounded to `float`.

The complete input contract, return models, and exceptions are documented in
the [Python API guide](docs/api.md). The
[`difficult_cases.py`](examples/difficult_cases.py) example demonstrates
winding normalization, redundant vertices, near degeneracy, unsupported input
and invalid input diagnostics.

## Educational tools

Generate the self-contained rotating staircase viewer:

```console
python examples/staircase_viewer.py
```

Then open `examples/staircase_viewer.html`. The generated HTML is ignored by
version control; the Python generator is the reproducible source.

## Examples

The focused [examples guide](examples/README.md) contains five reproducible
examples suitable for both first use and an academic report:

- `basic_usage.py` for the one-answer workflow;
- `concave_study.py` for a strongly concave polygon, Types B--F, all
  candidates, contact diagnostics, and report-ready SVGs;
- `difficult_cases.py` for winding, redundant or near-degenerate vertices,
  unsupported input and invalid input diagnostics;
- `staircase_viewer.py` for the interactive event trace; and
- `benchmark_types.py` for fixed-seed A--F and combined-solver comparisons.

The native C++ API and manual CMake build instructions are documented in
[`cpp/README.md`](cpp/README.md). A complete runnable Python example is in
[`examples/basic_usage.py`](examples/basic_usage.py).

## Verification and benchmarks

The test suite uses analytically known optima, an independent oracle (multistart
local search with exact maximal scaling, sharing no code with the solver),
randomized polygons, containment and transformation invariants, and targeted
regressions. See the [verification methodology](docs/verification.md).

The [benchmark harness](benchmarks/README.md) evaluates increasing convex,
radial-concave and random concave polygons. It records end-to-end runtime
separately from candidate inspection and exports deterministic work counters,
CSV provenance, and SVG plots.

## Documentation map

| Document | Purpose |
|---|---|
| [Python API and supported inputs](docs/api.md) | Input contract, return types, options, exceptions, and public functions |
| [Paper-to-code guide](docs/paper-to-code.md) | Definitions, Lemmas 3--25, Types A--F, staircases, events, and implementation mapping |
| [Paper-derived solver specification](docs/staircase-specification.md) | Event engine, state/lifetime contracts, completeness obligations and staged acceptance gates |
| [Rectangle subtype contracts](docs/staircase-cases.md) | A--F generators, event triggers, MC/BC ownership and a worked B1 calculation |
| [Event-engine workstream](docs/event-engine.md) | Staircase topology implementation history; follow the coverage ledger for current A–F integration |
| [Algorithm notes](docs/algorithm.md) | Architecture, geometry conventions, exactness, complexity, and performance techniques |
| [Visualisation guide](docs/visualization.md) | Candidate, contact, and staircase visual vocabulary |
| [Verification methodology](docs/verification.md) | Correctness evidence, oracle, regressions, and experiment policy |
| [Examples](examples/README.md) | Focused runnable studies and expected outputs |
| [Benchmarks](benchmarks/README.md) | Reproducible datasets, provenance, counters, and plots |
| [Native C++ API](cpp/README.md) | CMake build and native structures |

## License

ProjectMIR is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version. See [LICENSE](LICENSE).

## Development and CI

The GitHub Actions workflow builds and tests the Python extension on Python
3.11, 3.12, and 3.13, runs the minimal example, and independently builds and
tests the C++17 library without Python bindings. Local commands matching CI are
documented in [CONTRIBUTING.md](CONTRIBUTING.md).

Keep generated benchmark data, plots, staircase HTML, compiled extensions, and
CMake build directories out of commits; all standard output locations are
gitignored.
