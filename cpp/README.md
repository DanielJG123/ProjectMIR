# Native maximum-area rectangles

This library follows the contact classification and terminology of
[Choi, Lee, and Ahn (2019)](https://arxiv.org/abs/1910.08686): corner contacts,
reflex-vertex side contacts, visibility regions, ray shooting, staircases,
double staircases, event maps, and event queues.

The repository's [paper-to-code guide](../docs/paper-to-code.md) maps the
paper's notation, Definition 4, Lemmas 3--25, Types A--F, staircase events,
and major algorithm stages to named C++ and Python implementation symbols.

There is one solver, and it is exact: the combined A–F path described in the
[candidate-coverage ledger](../docs/candidate-coverage.md) and the
[algorithm notes](../docs/algorithm.md). It requires hole-free input with no
three vertices collinear after normalization, and throws
`std::invalid_argument` for anything else rather than returning an unverified
answer. Example:

```cpp
projectmir::Polygon polygon{{{0,0}, {6,0}, {1,4}}, {}};
auto result = projectmir::find_largest_rectangle(polygon); // area exactly 6
```

The `AutonomousStaircaseSweep` has completed the
[scoped full-rotation topology milestone](../docs/staircase-completeness.md),
and feeds the [B1](../docs/maintained-b1.md),
[B2/B3](../docs/maintained-b2-b3.md) and [C/D/E/F generators](../docs/paper-generators.md).
Exact catalogue sweeps and B1 audit discovery remain reference/test paths;
interval algebra is shared. See the
[execution-path map](../docs/staircase-code-map.md#three-execution-paths-not-three-competing-implementations-to-finish).

Public functions `largest_type_a` through `largest_type_f` return
`std::optional<Rectangle>`. `find_largest_rectangle` shares candidate generation
across enabled types and compares their results
and returns a `RectangleSolution` containing both the rectangle and its
`RectangleType`; `largest_rectangle` is the geometry-only convenience wrapper.
Every returned corner array is counter-clockwise.

## Build and install

Requirements are CMake 3.20+, a C++17 compiler, Ninja, and Boost 1.70+ headers.
To build only the native library and its tests from the repository root:

```console
cmake -S cpp -B cpp/build-release -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DPROJECTMIR_BUILD_PYTHON=OFF \
  -DPROJECTMIR_BUILD_TESTS=ON
cmake --build cpp/build-release
ctest --test-dir cpp/build-release --output-on-failure
```

Install the library, headers, and CMake package into an explicit prefix:

```console
cmake --install cpp/build-release --prefix /path/to/projectmir-prefix
```

A consuming CMake project can then use:

```cmake
find_package(ProjectMIR CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE projectmir::rectangles)
```

Set `CMAKE_PREFIX_PATH` to the installation prefix if it is outside a standard
location. `PROJECTMIR_INSTALL_CPP=OFF` suppresses the native development
artifacts; the Python wheel build uses that setting automatically. Set
`PROJECTMIR_BUILD_PYTHON=ON` only when configuring with a Python environment
that has pybind11 installed.

On Windows PowerShell, use backticks instead of the displayed POSIX shell line
continuations or place the CMake options on one line.

### Private moving-staircase integration trace

With native tests enabled, run the bounded two-chain research example:

```console
cmake --build cpp/build-release --target projectmir_moving_staircase_trace
cpp/build-release/projectmir_moving_staircase_trace
```

On Windows use the `.exe` suffix and the same compiler-runtime environment as
the native tests. The default example processes four successive events;
`--extended` processes eight. `--alignment` demonstrates the paper's double
staircase event: `f(t)` changes while both chains keep their live steps.
`--full-turn` visits every reflex source's active intervals over one full
rotation, with both chains and exact interval-boundary geometry. See the
[coverage argument and recorded validation](../docs/staircase-completeness.md)
for the hole-free/general-position scope and conservative certificate cost.
The trace also prints exact event-time contact patches and their work counters.
The older `--until-unsupported` spelling is an alias for `--extended`.
The trace itself is a topology diagnostic, not a rectangle solver; the solver
built on it is described in the [coverage ledger](../docs/candidate-coverage.md).

## Core API

```cpp
#include <projectmir/rectangles.hpp>

projectmir::Polygon polygon{{{0, 0}, {6, 0}, {6, 4}, {0, 4}}, {}};
auto result = projectmir::find_largest_rectangle(polygon);
if (result) {
    const double area = result->rectangle.area;
    const auto contact_type = projectmir::type_name(result->type);
}
```

`Polygon::outer` is an unclosed ring of finite points. Either winding is
accepted; preprocessing makes it counterclockwise, removes exact duplicates
and collinear intermediate vertices, and rejects degenerate rings. The ring
must be simple. The solver additionally requires `Polygon::holes` to be empty
and no three vertices to be collinear, checked exactly. A failed input
contract throws `std::invalid_argument`.

`SolverOptions` has one field:

| Field | Default | Meaning |
|---|---:|---|
| `enabled_types` | `{A, B, C, D, E, F}` | Contact classes enabled for aggregate searches; duplicates are ignored and results retain A--F order |

The former `relative_tolerance`, `validate`, `backend`, `maximum_iterations`
and `uniform_orientation_seeds` fields have been removed: the solver is exact,
always validates, and is the only solver. Delete those assignments in old
callers and rebuild against the current header.

For example, inspect B and F in one shared pass:

```cpp
projectmir::SolverOptions options;
options.enabled_types = {projectmir::RectangleType::B, projectmir::RectangleType::F};
auto candidates = projectmir::extremal_rectangles(polygon, options);
auto profile = projectmir::profile_combined_rectangle_search(polygon, options);
```

An empty selection returns no candidates. Explicit per-type functions override
this selection with their named type. Every B--F request runs all B--F
producers (their breaking configurations are owned across types), so selecting
fewer classes saves only classification and output work. Type-A-only searches
run only the square construction.

The returned area and corners are the exact optimum rounded to `double`. See
the [Python API guide](../docs/api.md) for the full input contract, which also
applies to the native core.

The research-facing inspection functions are:

- `extremal_rectangles` for every distinct candidate found across A--F;
- `extremal_rectangles_of_type` for the candidates of one contact class;
- `largest_rectangle_of_type` for the largest inspected candidate of one
  class; and
- `largest_rectangles_by_type` for at most one result per represented class.

They return `ExtremalRectangle` values containing geometry, type, and
`RectangleContact` witnesses. Contact indices refer to the counter-clockwise
rectangle corner array. Polygon ring `0` is the outer boundary;
`boundary_index` is an edge for `corner_on_boundary` and a vertex for the two
vertex-contact kinds. Inspection evaluates every candidate, whereas the
maximum-only functions skip candidates strictly below a rectangle already
proven contained.

`profile_combined_rectangle_search` returns `CombinedSearchProfile`: total
`statistics` count actual shared work once, including staircase
`event_count`, `candidate_tests` and `contact_signature_evaluations`. Its
`types` entries contain only matching and deduplicated candidate counts,
presence, and largest area; their shared work and time fields are zero.

`profile_rectangle_search` and `profile_rectangle_search_of_type` retain
isolated `TypeSearchProfile` runs for controlled experiments. They deliberately
repeat shared work across classes; summing their costs does not describe the
combined search.

## Paper data structures

`include/projectmir/paper_structures.hpp` exposes the construction separately
from the optimization code. A `Staircase` contains the complete ordered chain,
classified segments, extremal-to-extremal steps, polygon topology references,
and both ray feet. `DoubleStaircase` is exactly
`(S_theta(u), S_(theta + pi/2)(u))`.

For a fixed orientation, the implementation uses the defining rectangle
invariant rather than a vertex-only approximation. In rotated coordinates let
`L(y)` be the first boundary intersection to the left of the vertical source
ray. A lower-left point `(x,y)` defines a contained rectangle precisely when
`x >= max(L(t) : y <= t <= u.y)`. Sweeping polygon-vertex levels downward and
taking this running maximum yields horizontal, vertical, and oblique pieces;
it also handles hole boundaries and boundary-chain discontinuities.

`EventMap` stores the ingredients in Sections 4.2--4.3 of the paper:

- visibility-filtered source/vertex alignments for ray and merge/split events;
- circle/edge intersections for `C(a,b)` (hinge/oblique step transitions);
- circle/edge intersections for `L(p,e)` (ray-associated shift events); and
- visible-vertex alignments for double-staircase events.

The circle is the disk having the relevant vertex pair as a diameter: a
staircase hinge lies on that circle because its incident axis-aligned segments
meet at a right angle. `queue_for()` filters the static map for one reflex
source and returns events in increasing canonical orientation `[0, pi/2)`.

Snapshots are rebuilt from the polygon at a requested angle, in floating
point. They serve visualisation and experiments and accept holes; the solver
does not use them; it maintains its own staircases exactly.
