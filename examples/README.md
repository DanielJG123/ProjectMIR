# Focused examples

The examples form a small progression from normal use to research inspection.
Run them from the repository root after installing with `.[dev]`; they also
support direct execution from a source checkout. Generated report artifacts go
under `examples/output/`, which is ignored by version control.

| Example | Purpose | Report-ready output |
|---|---|---|
| `basic_usage.py` | One polygon, one answer, no paper knowledge required | Console geometry and measurements |
| `visual_usage.py` | Normal visual workflow for two concave polygons | Two SVG figures |
| `concave_study.py` | Strong concavity, Types B--F, all candidates, contact diagnostics | Three SVG figures and a summary table |
| `difficult_cases.py` | Winding, redundant vertices, near degeneracy, unsupported and rejected input | Console table and optional JSON |
| `staircase_viewer.py` | Rotating double staircase and critical event trace | Self-contained HTML and optional SVG |
| `benchmark_types.py` | Reproducible A--F and combined-solver comparison | Console table and optional CSV |

## Basic use

```console
python examples/basic_usage.py
```

This is the example to copy into an application. It intentionally does not
expose solver controls or paper data structures.

## Basic visualisation

```console
python examples/visual_usage.py
python examples/visual_usage.py --show
```

This applies the same high-level solve-and-plot workflow to two less trivial
inputs: a four-pointed star with eight vertices (four reflex) and an irregular
concave hexagon. It writes:

- `visual_usage/01_star_polygon.svg`; and
- `visual_usage/02_concave_hexagon.svg`.

The figures show the container and the final rectangle labelled with its
extremal type, area, and orientation. The star takes tens of seconds: the exact
solver's runtime grows quickly with the number of vertices.

## Strongly concave polygon study

```console
python examples/concave_study.py
python examples/concave_study.py --show
```

The heptagon has two pronounced reflex vertices and produces candidates of
every contact class B--F. The script inspects every candidate, compares the
maximum of every represented type, checks containment, and writes:

- `01_global_maximum.svg`;
- `02_candidates_by_type.svg`; and
- `03_type_b_contacts.svg`.

The study reuses one candidate inspection for all three figures and its
per-type/overall maxima; it does not solve the same polygon repeatedly.

The SVG format keeps labels and boundaries sharp in a paper or report.
The obsolete `--iterations` and `--seeds` flags have been removed from the
examples. Omit them when adapting older commands; the exact solver does
not use either control.

## Difficult and degenerate cases

```console
python examples/difficult_cases.py
python examples/difficult_cases.py --json examples/output/diagnostics.json
```

The table distinguishes accepted normalization cases from unsupported input
(a hole; three collinear vertices) and deliberately invalid geometry. The
near-collinear thin polygon is solved exactly; it previously produced no
candidate under an earlier sampled solver.

## Staircase trace

```console
python examples/staircase_viewer.py --snapshot examples/output/staircase_15_degrees.svg
```

Open the generated HTML and use playback or the orientation slider. Event tick
marks and the nearest-event readout connect changes in the two staircase chains
to step, ray, shift, and double-staircase events.

## Experimental native moving-staircase trace

[`moving_staircase_trace.cpp`](../cpp/examples/moving_staircase_trace.cpp)
demonstrates the private autonomous staircase integration on a fixed nine-vertex,
hole-free polygon, anchored at vertex `(ring=0, index=6)`. It discovers events
from active steps and applies local topology changes. It is a bounded research
example with a full-turn mode over every source-active interval. The
private header is not an installed public API. The
[coverage argument](../docs/staircase-completeness.md) states the input scope
and conservative certificate costs; this example performs no rectangle optimization.

Build with native tests enabled, then run from the repository root:

```console
cmake -S cpp -B cpp/build-release -DPROJECTMIR_BUILD_PYTHON=OFF -DPROJECTMIR_BUILD_TESTS=ON
cmake --build cpp/build-release --target projectmir_moving_staircase_trace
cpp/build-release/projectmir_moving_staircase_trace
cpp/build-release/projectmir_moving_staircase_trace --extended
cpp/build-release/projectmir_moving_staircase_trace --alignment
cpp/build-release/projectmir_moving_staircase_trace --full-turn
```

On Windows the executable has the `.exe` suffix. No Python installation, GUI,
or plotting dependency is needed. The trace prints exact directed angle keys:
`theta = 2*pi*lap + quadrant*pi/2 + atan(t)`, where `t` is a rational value or
a specified root of an exact quadratic or cubic. It labels both chains, event kinds,
retired/new step generations, polygon vertices, ray feet, and oblique edge
supports, followed by construction/discovery/batch counts.

`--full-turn` visits every reflex source over a directed `0` to `2*pi` turn.
For each active interval it maintains both chains, closes the interval's exact
boundary geometry, and prints the work counters. Inactive top-contact
orientations are excluded explicitly. No static snapshot oracle is used by
the demonstration; the native tests compare states independently. Range
expansion and conservative-certificate counters expose the additional work
currently used for completeness instead of claiming the paper's update bound.

The default interval starts at `(lap=-1, quadrant=3, t=1000)` and ends at
`(lap=0, quadrant=0, t=3/10)`. The fourth event, at `t=1/4`, removes an oblique
while its step's down foot stays on a different edge. `--extended`
extends the endpoint to `t=1`, processes the continuous ray update at `t=2/5`
and the subsequent down-foot vertex loss. It then processes the inward left jump
at `t=5/8`, schedules the resulting two-foot step's next vertex entry, and completes
the interval after eight batches. The old `--until-unsupported` spelling remains
an alias. Other unsupported cases print their reason and pending key and exit
nonzero before committing the change.

`--alignment` uses a different nine-vertex polygon whose opposite tips `(0,3)`
and `(10,3)` align at zero rotation. It prints `f(vertex 1)` before and after
the event: the selected opposite tip changes without retiring or creating a
step. This is the double staircase event from paper Section 4.3. Event traces
also report the exact closed ray feet and affected frontier at the event;
interval start/finish geometry is constructed separately and counted explicitly.

## Maintained B1 integration demonstration

The private native B1 integration suite exercises a full-turn rectangle search
using maintained chains and exact family evaluation:

```console
cmake --build cpp/build-release --target projectmir_test_maintained_b1
ctest --test-dir cpp/build-release -V -R "^projectmir_maintained_b1$"
```

It prints the analytic maximum `7 + 5 sqrt(2)` and family/event counts. It also
checks a shifted full-turn cut, re-rooted owners, a constrained boundary optimum
of `14`, general-position/transform fixtures and event-only contacts. This is
a private B1 solver, not the public A--F answer path. See
[the implementation and coverage guide](../docs/maintained-b1.md).

## Benchmark and algorithm comparison

```console
python examples/benchmark_types.py --vertices 8 12 --repeats 3 --csv examples/output/benchmark.csv
```

Every method receives the same seeded polygon and fixed solver settings. The
script reports median and minimum wall time plus result area. These measurements
compare this implementation and machine; they must not be presented as an
empirical proof of the paper's asymptotic bound. Record the printed Python,
platform, polygon seed, solver engine, and repeat information alongside published results.

For scaling experiments across convex and concave polygon families—including deterministic work counters and report-ready plots—use the
full [benchmark harness](../benchmarks/README.md).
