# Exact geometric event workstream and implementation history

The [full-rotation milestone](staircase-completeness.md) now gives a coverage
argument for the maintained hole-free, general-position active-interval path.
It adds conservative step-validity certificates and range closure; it does not
claim paper-optimal query cost or rectangle-family integration. Historical
query-only milestones and gaps below must be read with this current contract.

For the current architecture, start with the [component map](staircase-code-map.md).
It separates the necessary maintained path from duplicated/reference machinery,
experimental rectangle consumers and unsupported completeness obligations.
The detailed sections below include historical milestones, not just current gaps.

The [event-engine gate](staircase-specification.md#10-acceptance-gates-and-trace-requirements)
is implemented within that scope. `AutonomousStaircaseSweep` maintains both
chains through all source-active intervals in a full turn. The
[maintained B1 consumer](maintained-b1.md) now attaches lifetime tracking and
exact candidate evaluation to its pre-commit hook. Private [B2/B3](maintained-b2-b3.md)
and [C/D/E/F generators](paper-generators.md) now extend rectangle integration.
The public solver remains the floating-point contact enumerator.

Reference `EventEngine`/catalogue sweeps and exact B1 evaluators remain useful
test machinery; they are not the maintained driver or a production replacement.
The [G1 ledger](staircase-specification.md#g1-coverage-ledger-review-baseline-18-october-2026)
and intermediate milestones below record the historical query-only approach.
Current topology status is governed by the coverage argument, not those older
statements of gaps. Query efficiency and rectangle coverage remain distinct.

These are private headers in `cpp/src`, deliberately not installed as a new
public API. Neither the Python bindings nor the existing maximum/inspection
paths use them yet. The current solver's numerical behavior is unchanged.

## Implemented contracts

| Component | Implementation | Evidence |
|---|---|---|
| Exact rational/quadratic/cubic event keys | [`event_angle.hpp`](../cpp/src/event_angle.hpp), [`exact_polynomial.hpp`](../cpp/src/exact_polynomial.hpp) | [`test_event_angle.cpp`](../cpp/tests/test_event_angle.cpp) |
| Rational first-exit queries, including holes and boundary contacts | [`event_geometry.hpp`](../cpp/src/event_geometry.hpp) | [`test_event_geometry.cpp`](../cpp/tests/test_event_geometry.cpp) |
| Vertex-alignment, hinge/support-line and moving-foot/vertex equations | [`event_equations.hpp`](../cpp/src/event_equations.hpp) | [`test_event_equations.cpp`](../cpp/tests/test_event_equations.cpp) |
| Ordered step rewrites, stale generations, batch closure and family lifetimes | [`event_engine.hpp`](../cpp/src/event_engine.hpp) | [`test_event_engine.cpp`](../cpp/tests/test_event_engine.cpp) |
| Exact rational static staircase, including boundary obliques and hole ray feet | [`exact_staircase.hpp`](../cpp/src/exact_staircase.hpp) | [`test_exact_staircase.cpp`](../cpp/tests/test_exact_staircase.cpp) |
| Exact global event possibilities and rational open-cell witnesses | [`exact_event_catalogue.hpp`](../cpp/src/exact_event_catalogue.hpp) | [`test_exact_event_catalogue.cpp`](../cpp/tests/test_exact_event_catalogue.cpp) |
| Polygon-driven before/after step topology transactions | [`exact_topology_sweep.hpp`](../cpp/src/exact_topology_sweep.hpp) | [`test_exact_topology_sweep.cpp`](../cpp/tests/test_exact_topology_sweep.cpp) |
| Directed B1 tip relation and maximal structural intervals | [`exact_b1_contacts.hpp`](../cpp/src/exact_b1_contacts.hpp) | [`test_exact_b1_contacts.cpp`](../cpp/tests/test_exact_b1_contacts.cpp) |
| Exact B1 area polynomial and interior MC orientations | [`exact_b1_optimization.hpp`](../cpp/src/exact_b1_optimization.hpp) | [`test_exact_b1_optimization.cpp`](../cpp/tests/test_exact_b1_optimization.cpp) |
| Exact rational-orientation rectangle containment, including interior holes | [`exact_rectangle.hpp`](../cpp/src/exact_rectangle.hpp) | [`test_exact_rectangle.cpp`](../cpp/tests/test_exact_rectangle.cpp) |
| Quadratic arithmetic, algebraic containment and B1 candidate certification | [`quadratic_value.hpp`](../cpp/src/quadratic_value.hpp), [`algebraic_rectangle.hpp`](../cpp/src/algebraic_rectangle.hpp), [`exact_b1_optimization.hpp`](../cpp/src/exact_b1_optimization.hpp) | [`test_algebraic_candidates.cpp`](../cpp/tests/test_algebraic_candidates.cpp) |
| Exact event-angle staircases and aligned/event-only B1 contacts | [`algebraic_staircase.hpp`](../cpp/src/algebraic_staircase.hpp), [`event_b1_contacts.hpp`](../cpp/src/event_b1_contacts.hpp) | [`test_event_b1_contacts.cpp`](../cpp/tests/test_event_b1_contacts.cpp) |
| Maintained ordered chains, local edits and live certificate queue | [`moving_staircase_state.hpp`](../cpp/src/moving_staircase_state.hpp) | [`test_moving_staircase_state.cpp`](../cpp/tests/test_moving_staircase_state.cpp) |
| Local merge/split, incident-oblique changes, hinge/edge geometry and simultaneous merge/split runs | [`interior_step_events.hpp`](../cpp/src/interior_step_events.hpp) | [`test_interior_step_events.cpp`](../cpp/tests/test_interior_step_events.cpp) |
| Fixed-support endpoint oblique changes and strict finite-foot guards | [`endpoint_step_events.hpp`](../cpp/src/endpoint_step_events.hpp) | [`test_endpoint_step_events.cpp`](../cpp/tests/test_endpoint_step_events.cpp) |
| First-step horizontal split, separate from secondary-ray vertex entry | [`plan_endpoint_split_event`](../cpp/src/endpoint_step_events.hpp) | [`test_endpoint_split_events.cpp`](../cpp/tests/test_endpoint_split_events.cpp) |
| Fixed-support endpoint vertex entry/loss and exact moving-foot support predicates | [`endpoint_step_events.hpp`](../cpp/src/endpoint_step_events.hpp), [`endpoint_geometry.hpp`](../cpp/src/endpoint_geometry.hpp) | [`test_endpoint_vertex_events.cpp`](../cpp/tests/test_endpoint_vertex_events.cpp), [`test_endpoint_geometry.cpp`](../cpp/tests/test_endpoint_geometry.cpp) |
| Visibility-filtered fixed-support endpoint candidate lists and logarithmic successor queries | [`endpoint_event_index.hpp`](../cpp/src/endpoint_event_index.hpp) | [`test_endpoint_event_index.cpp`](../cpp/tests/test_endpoint_event_index.cpp) |
| Exact one-sided source-ray support and complete per-source ray ownership/contact stream | [`source_ray_geometry.hpp`](../cpp/src/source_ray_geometry.hpp), [`source_ray_events.hpp`](../cpp/src/source_ray_events.hpp) | [`test_source_ray_events.cpp`](../cpp/tests/test_source_ray_events.cpp) |
| Continuous closed visibility boundary and rational/quadratic point queries | [`exact_visibility.hpp`](../cpp/src/exact_visibility.hpp) | [`test_exact_visibility.cpp`](../cpp/tests/test_exact_visibility.cpp) |
| Continuous common-visibility boundary clipped to the diameter disk, angular endpoint lists, and cached fixed-step event queries | [`common_visibility.hpp`](../cpp/src/common_visibility.hpp), [`fixed_step_event_index.hpp`](../cpp/src/fixed_step_event_index.hpp) | [`test_common_visibility.cpp`](../cpp/tests/test_common_visibility.cpp) and autonomous full-interval audits |
| Isolated down-ray jump with local suffix contraction | [`ray_step_events.hpp`](../cpp/src/ray_step_events.hpp) | [`test_ray_step_events.cpp`](../cpp/tests/test_ray_step_events.cpp) |
| Continuous incident-edge ray handoff, with optional tip deletion/insertion | [`continuous_support_change`](../cpp/src/ray_step_events.hpp) through both ray planners | [`test_continuous_ray_events.cpp`](../cpp/tests/test_continuous_ray_events.cpp) |
| Inward left / outward down ray jumps | Shared endpoint rewrite in [`ray_step_events.hpp`](../cpp/src/ray_step_events.hpp) | [`test_ray_tip_events.cpp`](../cpp/tests/test_ray_tip_events.cpp) |
| Two-foot step changes and source lifecycle | [`two_foot_step_events.hpp`](../cpp/src/two_foot_step_events.hpp), [`source_active_intervals.hpp`](../cpp/src/source_active_intervals.hpp), [`germ_staircase.hpp`](../cpp/src/germ_staircase.hpp) | [`test_autonomous_staircase_sweep.cpp`](../cpp/tests/test_autonomous_staircase_sweep.cpp) |
| Overlapping step changes and hinge/vertex contacts with fixed ray owners | [`compound_step_events.hpp`](../cpp/src/compound_step_events.hpp) and autonomous batch grouping | [`test_autonomous_staircase_sweep.cpp`](../cpp/tests/test_autonomous_staircase_sweep.cpp) |
| Exact ordered rational functions in an event's open one-sided neighborhood | [`event_germ.hpp`](../cpp/src/event_germ.hpp) | [`test_event_germ.cpp`](../cpp/tests/test_event_germ.cpp) |
| Isolated left-ray expansion with a clipped one-sided helper and preserved suffix | [`ray_step_events.hpp`](../cpp/src/ray_step_events.hpp), [`ray_shift_helper.hpp`](../cpp/src/ray_shift_helper.hpp) | [`test_left_ray_step_events.cpp`](../cpp/tests/test_left_ray_step_events.cpp) |
| Ray-tip entry/removal and replacements spanning both moving feet | [`ray_step_events.hpp`](../cpp/src/ray_step_events.hpp), [`ray_step_geometry.hpp`](../cpp/src/ray_step_geometry.hpp) | [`test_ray_tip_events.cpp`](../cpp/tests/test_ray_tip_events.cpp), [`test_two_foot_ray_events.cpp`](../cpp/tests/test_two_foot_ray_events.cpp) |
| Autonomous two-chain discovery/update/rescheduling on a bounded interval | [`autonomous_staircase_sweep.hpp`](../cpp/src/autonomous_staircase_sweep.hpp) | [`test_autonomous_staircase_sweep.cpp`](../cpp/tests/test_autonomous_staircase_sweep.cpp), [native trace](../cpp/examples/moving_staircase_trace.cpp) |
| Section 4.3 horizontal double staircase events and Section 4.4's maintained `f(t)` query | [`double_staircase_events.hpp`](../cpp/src/double_staircase_events.hpp), [`autonomous_staircase_sweep.hpp`](../cpp/src/autonomous_staircase_sweep.hpp) | Autonomous alignment-only and full-interval regressions; native trace `--alignment` |
| Closed event-time affected frontier and source lifecycle boundary geometry | `closed_staircase_patch` in [`compound_step_events.hpp`](../cpp/src/compound_step_events.hpp) | Autonomous exact snapshot comparisons and analytic simultaneous tangent-ray regression |

The paper's geometric motivation is the full
[2019 manuscript, Sections 4.2--4.4](https://arxiv.org/html/1910.08686v1):
maintain staircase steps and their next events, and evaluate outgoing contact
families before losing their determining relations. The exact-number format
and transaction interfaces below are implementation decisions, not source
code or data structures specified by the paper.

## Exact directed orientation keys

An `EventAngle` stores an integer lap, quadrant and algebraic coordinate
`t=tan(theta - lap*2*pi - quadrant*pi/2)`, with finite `t >= 0`.
There is no angular epsilon, floating-point `atan` or quarter-turn
canonicalization in comparisons. The end of a quadrant is represented only
by the next quadrant's `t=0` cut. Quarter-turn shifts preserve the root
coordinate and update the directed quadrant/lap, including wraparound.

`AlgebraicRoot` supports exact rational values and rational-coefficient
polynomials of arbitrary finite degree through exact Sturm isolation.
Staircase certificate producers still use their derived degree-at-most-three
equations; rectangle stationary equations can have higher degree.
Linear/quadratic roots retain their canonical fast representation; other keys use a square-free defining polynomial
and a rational interval isolating one real root. Exact polynomial gcds detect
shared roots, including reducible cubic certificates sharing a rational or
quadratic root. Repeated roots are retained once; their one-sided multiplicity
is evaluated using the original geometric predicate.
Consequently proportional equations and different equations sharing the same
rational root have the same event time. Distinct roots stay distinct even
when conversion to a machine floating-point angle would collapse them.
Distinct irrational roots are separated by exact rational interval refinement.
An identically zero polynomial is not an isolated event: equation discovery
reports `persistent_equality` separately.

This resolves ordering for **these supported certificate expressions**, not
for arbitrary higher-degree algebraic geometry. Comparisons have bit-complexity
depending on coefficient size and root separation; no paper running-time
bound is claimed. Do not convert the existing rounded contact polynomials
and call the recovered roots exact.

## First exit is not the first positive boundary intersection

`ExactDomain` stores exact rational values of the supplied binary coordinates.
`first_exit(source,direction)` accepts rational sources/directions and returns
the end of the maximal initial closed ray segment contained in the domain,
its exact ray parameter and **all** incident edge references at that endpoint.

- An outward boundary ray exits at parameter zero.
- A tangent vertex touch followed by interior does not end the ray.
- Motion along a boundary remains allowed until the ray enters exterior.
- Hole interiors are excluded; their boundaries belong to the closed domain.
- Narrow positive gaps and tiny obstacles are not removed by tolerances.

The query partitions the ray at every exact boundary intersection and overlap
endpoint. Domain membership is constant on each resulting open interval, so
one exact rational interior point decides the interval. This is not angular
sampling: the partition contains all ray/boundary breakpoints. With a scan of
all edges for each interval, the query costs `O(n^2)` rational operations.

The input must already satisfy the package's simple, disjoint-ring topology
contract. The constructor checks finite coordinates/ring sizes but does not
repeat complete topology validation. Passing rounded trigonometric directions
does not make an irrational event-ray query exact. `AlgebraicStaircaseDomain`
now supplies negative-coordinate-axis first exits in the exact quadratic
event chart, with the same closed-domain semantics. Complete event-map guard
discovery remains separate work.

### One-sided source rays and their complete event stream

`source_ray_side` returns the first-exit edge in an open neighborhood immediately
before or after an exact rational/quadratic angle. It first checks the local
interior wedge at the source. An outward ray has no positive initial segment,
even if it later re-enters the polygon. Convex corners use the intersection of
the two incident interior half-planes, reflex corners their union, and flat
vertices one half-plane. Canonical winding makes the same rule apply to holes.

In the fixed quarter-turn frame, the left/down directions are `(-1,-t)` and
`(t,-1)`. For a boundary edge `p -> p+e`, a ray from `u` has intersection
parameters `s = cross(p-u,e)/cross(d,e)` along the ray and
`r = cross(p-u,d)/cross(d,e)` along the edge. Exact one-sided signs select finite
intersections with `s > 0`, `0 < r < 1`, and outward crossing direction.
Comparing their positive ray parameters gives the first exit. This is an
`O(n)` query, not an angular epsilon, a staircase rebuild, or a test at a
guessed nearby orientation.

`SourceRayIndex` preprocesses every directed source-to-vertex alignment for
one source and one ray role. This includes source-incident edges, all holes,
collinear vertices and tangent contacts. Each retained moment distinguishes:

| Record | Meaning |
|---|---|
| `before` | Positive-ray status and first-exit edge in the open preceding angular interval |
| `at` | Exact closed-domain ray at the event, with world-space foot and all incident exit edges |
| `after` | Positive-ray status and first-exit edge in the open following angular interval |
| `vertices` | Every non-source polygon vertex on the closed source-to-foot segment, including intermediate tangencies and overlaps |

The closed ray may continue beyond a tangent vertex that blocks a neighboring
orientation. Its foot must not be inferred from either one-sided support.
A hidden alignment is removed only if it contributes no visible vertex and
does not change the before/after state.

The ray-stream coverage argument is separate from the tests: between consecutive
source-to-vertex directions, source-local membership and finite ray/edge
intersection membership cannot change. Two distinct boundary edges cannot
exchange nearest-exit order without intersecting. Parallelism alone cannot
change a finite first exit in a bounded valid domain. Thus every change of
ray ownership and every visible source-ray vertex contact occurs at an
enumerated direction. The stream is complete for **these ray states and
contacts**, not for secondary rays, whole-staircase activation, step events or
rectangle candidate generation.

`next_after` and `at_angle` return whole tied moments with global/right-chain
angle conversion. `side_at` answers before/after ownership at any supported
angle by binary search, including irrational endpoint-event angles between the
rational ray keys. `stable_support` now certifies that a proposed fixed foot
edge owns the first exit on both sides; this discharges that particular
endpoint-handler precondition, not the other visibility or isolation guards.
All queries use immutable owned records, without polygon scans.
`closed_ray_at` borrows the stored world-coordinate closed ray without copying
contact lists; it is suitable for logarithmic point queries even at a moment
with many collinear contacts.

Preprocessing deliberately uses the slower exact closed-ray query at every
alignment: `O(n^3 + n log n)` arithmetic/comparison operations per source/ray
index, `O(n)` stored output, and logarithmic ownership/successor queries (plus
copied tied contacts). Exact-number bit costs are separate. Completeness is
the acceptance requirement; reducing preprocessing cost is subsequent work.

### Continuous visibility, not just visible vertices

`ExactVisibilityRegion` implements the closed region `V(p)` from Sections 2
and 4.2 for a polygon vertex `p`, including hole-boundary sources. It owns its
geometry and one full-turn `SourceRayIndex`; no staircase is constructed.
This supplies the input to the common-visibility construction below; `V(p)`
alone is not a complete next-step-event query.

Its output distinguishes two kinds of geometry:

- `boundary()` is the ordered counterclockwise boundary of the regular
  positive-area visible region. Each piece is either a visible portion of a
  polygon edge (with its `EdgeRef`) or a radial joining segment (with its exact
  direction). Radial pieces can be occlusion windows inside the domain or
  source-incident polygon boundary segments.
- `needles()` contains zero-width visible extensions beyond **both** neighboring
  limiting ray feet. They belong to closed visibility but not to the closure
  of its positive-area interior. Only the excess tail is stored, not the entire
  source ray, which could run through the region's interior.

For example, place a source at `(12,4)` in a rectangular shell and triangular
holes tangent to `y=4` at `(8,4)` from above and `(4,4)` from below. The two
limiting rays stop at different holes, but the exactly horizontal ray reaches
`(0,4)`. Its tail from `(4,4)` to `(0,4)` must survive as a needle. Taking the
union of before/after ray limits, or retaining only a visibility polygon,
would lose these valid closed contacts. This explicitly handles degeneracy
beyond the manuscript's no-three-collinear assumption.

Coverage follows from the source-ray partition. Inside each open angular
cell, one fixed first-exit edge traces a visible edge portion. Evaluate it at
both bounding directions and connect adjacent one-sided feet radially.
An active limiting denominator cannot vanish: the positive constant numerator
would make the first-exit distance unbounded in a bounded polygon. The exact
closed ray is at least as long as both limiting rays, because containment in
the closed domain survives a limit. Any visible point absent from the regular
region must therefore lie beyond those limits at a vertex-alignment direction;
the retained needles cover precisely these extensions. Construction checks
adjacent support consistency, finite limiting feet, closed-ray dominance and
boundary closure, including full-turn wraparound.

`contains` accepts exact rational world points or world points whose non-rational
coordinates use the same quadratic generator representation. It locates their direction by exact binary search,
uses the stored closed ray at an event, and otherwise intersects the fixed
support edge of the angular cell. Source-outward directions are rejected before
any later re-entry. Queries do not scan the polygon, copy contact lists, sample
angles or rebuild frontiers. They cost `O(log n)` comparisons and at most one
edge intersection; the exposed work counters test this bound.

Construction inherits `O(n^3 + n log n)` arithmetic/comparison work and `O(n)`
storage from the source-ray index. This is deliberately slower preprocessing,
not the paper's linear-time simple-polygon visibility algorithm. Exact-number
bit costs are separate.

### Common visibility and fixed-step event queries

`ExactCommonVisibility` implements Section 4.2's
`C(p,q) = boundary(V(p) intersect V(q)) intersect D(pq)`. Its inputs are two
continuous closed visibility regions from the same polygon. Its output owns
finite segments, possibly reduced to single points, and their angular endpoint
orders about both sources. Duplicate geometric pieces preserve their separate
visibility-boundary provenance. Source points themselves have no direction and
are omitted from the angular lists, but remain in the geometric output.

The construction has an explicit coverage argument:

1. For closed sets `A,B`, `boundary(A intersect B)` equals
   `(boundary(A) intersect B) union (boundary(B) intersect A)`. Both operand
   boundaries include their zero-width needle tails.
2. Split every boundary segment at all intersections with the other boundary,
   including collinear overlap endpoints and needles. Membership in the other
   closed visibility region is constant on each remaining open segment. An
   exact rational midpoint therefore classifies the entire segment. Endpoints
   are tested separately, preserving isolated contacts; adjacent accepted
   segments are coalesced.
3. On `x(s)=a+s*(b-a)`, the disk predicate `dot(x-p,x-q)<=0` is a convex
   quadratic in `s`. Intersect its closed root interval with the retained
   parameter interval. A double root is a point, not an empty interval.
   The irrational clipping endpoints are kept as exact quadratic roots.

This computes the boundary **inside the disk**, not the boundary of the
disk-clipped region: no circular arcs are introduced. For example, with
`p=(0,0), q=(8,0)` in a rectangle of height 3, the top edge contributes
`[4-sqrt(7),4+sqrt(7)] x {3}` and the diameter's interior is retained. At
height 4, the top contribution is the single point `(4,4)`.

`FixedStepEventIndex` turns this geometry into the fixed-vertex step's event
possibilities. It retains vertical endpoint alignment, horizontal alignment
with polygon vertices on `C`, finite hinge/edge contacts on `C`, and edge-axis
alignments. The last category remains deliberately overgenerated: an oblique
piece can collapse along a side rather than at the hinge. Equal keys retain
all witnesses. For a positive active fixed step, a splitting vertex belongs
to the common visible boundary inside the disk; its two coordinates put it
between the endpoints. The hinge is on the diameter circle by orthogonality,
so every finite feasible hinge contact is on `C`. These facts justify the
common-visibility filters; source-rectangle containment and one-sided support
guards remain necessary in the sweep.

The autonomous sweep lazily caches visibility regions per vertex and event
lists per **ordered** fixed pair. Replacement generations and either staircase
reuse these lists. A query binary-searches the current local angle, walks
forward (with directed wraparound), and stops after processing every witness
at the first admissible key. It does not rescan the polygon or solve all event
equations on each refresh. Live source-containment checks still scan edges.
Counters distinguish region/index construction and queried moments.

The segment overlay uses `O(n^2 log n)` arithmetic/comparison work after the
visibility regions exist, with a conservative `O(n^2)` output bound for this
implementation. Boundary membership is linear in its output size; event-map
preparation uses that query to filter roots. The event lookup is
`O(log n + visited witnesses)` before live geometric guards, **not** the paper's
worst-case logarithmic next-event query. Preparation is cached within a sweep,
not yet shared across sources. This closes the missing continuous `C` geometry
and connects it to fixed-step discovery, but does not close the moving-foot
`L/V` cases or the completeness argument for all interacting transitions.

## Exact equation construction and its boundary

Within a quadrant, use unnormalized coordinates `X=x+t*y`, `Y=y-t*x`.
Vertex horizontal/vertical alignment has a linear equation. For the hinge
`H=delta(a) intersect eta(b)`, in the fixed quadrant frame:

```text
(1+t*t)*H.x = a.x + t*(a.y-b.y) + t*t*b.x
(1+t*t)*H.y = b.y + t*(a.x-b.x) + t*t*a.y
```

Substitution into a fixed edge's supporting-line equation is quadratic.
`event_equations.hpp` builds these coefficients directly with rational
arithmetic, including rational quarter-turn coordinate transforms. A test
independently intersects the rotating support lines to check the equation.

These are **event possibilities**, not yet guarded staircase events. A root
can lie outside the finite edge or refer to an occluded/nonactive hinge.
First-hit, visibility, finite-edge incidence and active-step tests are still
required before admitting such a root to the event engine. These equations
do not constitute the paper's full `C(p,q)` or `L(p,e)` structures.

### Moving-foot incidence equations

`foot_vertex_equation` adds the equality part of `L(u,e)` endpoint queries.
Let `H_e(a,b)` be the existing hinge/edge polynomial, `u` the source, `v` a
polygon vertex, and `DeltaX_e`, `DeltaY_e` the edge's linear local-coordinate
differences. For the supporting-line intersections of the source's left and
down rays, in the unnormalized chart:

```text
X_left_foot - X_v =  H_e(v,u) / DeltaY_e
Y_down_foot - Y_v = -H_e(u,v) / DeltaX_e
```

The returned numerator is quadratic and denominator linear. Recording both
matters: a common zero can be a parallel/collinear ray, not a foot incidence.
A double numerator root can be tangency without an order change; an identically
zero numerator represents persistent equality. Tests compare the ratios with
independently computed world-space ray/line intersections in every quadrant,
including reversed edge directions and roots very close to a chart cut.
The function does **not** certify finite-edge membership, directed first exit,
secondary-ray visibility or the entering/leaving role of `v`. The index below
adds those finite, directed, closed-ray guards. A list of these contacts still
needs the active-step and competing-event checks described below.

### Preprocessed fixed-support endpoint candidate index

`FixedSupportEndpointIndex(polygon, source, edge, foot)` builds Section 4.2's
`L(u,e)` contact list for a left or down foot on a specified boundary edge.
It includes positive primary-ray feet at finite edge endpoints, parallel
boundary overlaps, secondary-ray tangencies and zero-length secondary contacts.
It excludes a zero-length primary ray, which cannot bound an active staircase,
and the source itself. The paper combines `L(u,e)` and `V(v)` queries in
Lemma 12; the `L` list alone is not the complete endpoint event map.

Construction visits every polygon vertex and forms the exact quadratic
moving-foot incidence equation in all four directed charts. It retains a root
only when:

- the actual closed first-exit foot is positive and belongs to the finite edge;
- the witness is on the forward closed secondary ray; and
- the closed foot-to-witness segment is contained in the domain.

The primary foot comes from `SourceRayIndex`: its exact event ray at an
alignment, or its fixed first-exit edge between alignments. A closed foot beyond
both limiting feet is not replaced by either limit. The autonomous sweep
supplies its existing index, avoiding repeated preprocessing. The secondary
segment is partitioned at all boundary intersections and overlap endpoints;
exact open-cell membership rejects exits followed by re-entry while retaining
boundary travel and tangency. Whole-rectangle containment is tested later by
the sweep. A nested ray can be visible even when its anchored rectangle
encloses a hole or crosses another boundary segment; filtering it out of `L`
would conflate two distinct geometric queries.

Coverage follows from orthogonality: at every incidence with vertex `v`, the
primary foot lies on both `e` and the diameter circle of `uv`. The quadratic
numerator enumerates all such directions in each chart. At a denominator zero,
the actual closed foot is tested explicitly, so a cleared `0/0` is neither
automatically accepted nor discarded. The finite/first-exit/secondary-segment
guards are necessary and sufficient for the stated `L` contact contract.

`EndpointIndexWitness::kind` records the sign crossing of foot-minus-vertex:
`entry`, `loss`, or `touch`. These are candidate roles, not a certificate of
active frontier membership. Double roots remain as touches for potential
event-only contacts. Equal exact keys share a moment containing **all** vertex
witnesses. Source-ray ties and secondary-ray/support alignments remain in the
list with explicit flags; they are not silently treated as isolated updates.
`foot_boundary` identifies an edge endpoint or a parallel primary-ray support.
At a parallel key, `kind=touch` is a boundary-only placeholder; it does not
describe a crossing on an unsupported analytic foot branch.
Persistent equality is impossible for distinct source/witness points and a
nonzero edge (the moving hinge traces a nondegenerate diameter circle).
Coincident source coordinates and zero edges are diagnosed, not converted to
isolated events. Source-coincident witnesses remain outside this contract.

`moments()` exposes one local-chart turn. `next_after(angle, right)` performs
a strict successor query and returns the entire tied moment in global directed
coordinates, including the right-chain quarter-turn and full-turn wrap.
`at_angle` explicitly retrieves witnesses at the current angle for initialization
or same-time closure. Advancing past an unprocessed tied moment is a caller
error; `next_after` does not process or discard it. Query work counters make the
binary-search comparison bound testable. A null result means this particular
list is empty, not that the staircase has no future events.

The list owns its records, retains no polygon reference, and is immutable
after preprocessing. It must be rebuilt if the polygon changes. For `n`
vertices, one source/edge/foot list stores `O(n)` witnesses and takes
`O(n^3 + n log n)` arithmetic/comparison operations with the current exact
segment queries. A query takes `O(log m + k)` operations for `m`
moments and `k` returned ties, **without any polygon scan or staircase build**.
Exact-number bit costs are separate. Building lists for every edge costs more
preprocessing than the paper; their stored size and successor operation retain
the intended event-list structure.

The autonomous scheduler binary-searches this stream and visits subsequent
moments only up to its earliest competing event. Stable-foot incidences undergo
active-step and anchored-rectangle guards before reaching local planners.
Hinge equalities shared by `L` and the horizontal `V(v)` branch use one
`StepVertexContactEvent`; neither strict entry rule may silently discard them.
Non-stable primary-foot events belong to the separately queued source-ray
batch, its affected-range update and exact closed frontier patch. This division
avoids applying an isolated endpoint update across a primary support change.
Complete interacting-range coverage remains a separate obligation. Tests
include an independent world-circle/rational-ray audit, boundary overlaps,
parallel primary supports, holes, and the complete autonomous interval audits.
The public rectangle solver does not yet use this index.

The separate `SourceRayIndex::stable_support` query can now verify the missing
one-sided first-exit ownership condition. The tangent-hole regression is
rejected as stable support even though the endpoint rectangle is contained
at the event itself. Scheduling the competing streams and resolving mixed
events remain necessary before changing the staircase.

### Persistent moving-hinge incidences are impossible for valid distinct inputs

The one-foot third-edge polynomial formerly reported an identically zero
equation as unsupported geometry. It is instead an invariant violation for
distinct source and fixed tip and nonzero support/contact edges.
Translate the source to `(0,0)`, let the left-foot edge have equation
`a*x+b*y=c`, the fixed tip be `(x,y)`, and the contacted line be `m*X+n*Y=d`.
After clearing the foot denominator and rotation norm, the hinge equation is

```text
P(t) = c*(m+n*t)*(1+t*t)
     + (a+b*t)*(n-m*t)*(y-x*t)
     - d*(a+b*t)*(1+t*t).
```

Formally substituting the imaginary unit gives
`P(i)=(a+b*i)*(n-m*i)*(y-x*i)`. Each factor is nonzero for real coefficients
under the stated assumptions, so `P` cannot be identically zero. Reflection
gives the down-foot case. This is an algebraic identity, not a numerical test
at a complex orientation. `test_endpoint_geometry` verifies the equivalent
squared-modulus identity on the actual homogeneous polynomial for both feet,
all four charts and all support/contact edge pairs in its fixture. Ordinary
isolated roots, repeated roots and simultaneous events still need their usual
finite and one-sided geometric handling.

## Polygon-driven snapshots and topology sweep

`exact_staircase` evaluates the existing fixed-orientation frontier construction
in the rational chart `X=x+t*y, Y=y-t*x`, without rounded rotations or a
geometric tolerance. Exact first-exit queries give the left/down feet; the
closest polygon edge to the left of the source is selected on each open
vertex-height interval; its running rightmost envelope gives horizontal,
vertical and boundary-oblique staircase links. Polygon-vertex incidences and
tip signs are also exact. The caller must provide a valid, canonically wound
polygon (outer CCW and holes CW). It does not perform full input validation.
`algebraic_staircase` uses the same ordered-field frontier construction at
quadratic event angles. Both paths preserve vertices lying inside a link:
aligned tips must not disappear just because a step degenerates at an event.

`ExactEventCatalogue` enumerates all ordered polygon-vertex pairs and all
polygon edges, including holes. It records both vertex axis-alignment roots
and hinge/support-line roots in all four directed quadrants. Equal algebraic
roots are batched exactly, with persistent equalities reported separately.
Many records are deliberately **false positives**: this global catalogue does
not establish finite-edge incidence, visibility, source activation or an active
step. It has substantially more possibilities than the paper's per-source
visibility-filtered event map; no paper complexity bound applies. The
`rational_chart_between` routine supplies a provably interior rational sample
for every adjacent pair of supported-degree event keys, including unbounded
chart cells and arbitrarily close algebraic roots.

`sweep_exact_staircase_topology` rebuilds a staircase on the far side of every
catalogue moment. It compares consecutive step sequences by endpoint and
oblique-edge identity, preserves unchanged step generations, and commits the
minimal changed contiguous range through `EventEngine`. It can audit the
right-hand staircase by applying the directed quarter-turn.
`sweep_exact_double_staircase_topology` commits **both** chains in one
same-time transaction against the same immutable before-state. Tests exercise
actual concave polygons, merge/split/oblique edits, coincident possibilities,
both directed chains, and three exact rational probes per cell.
Those probes can expose a missing event, but sampling **cannot prove** that
every topology change lies in the catalogue.

The first paper contact relation now built on these snapshots is B1. For an
active top-side reflex source `u`, `exact_b1_contact_possibilities` finds a
left-chain step with consecutive tips `(p,q)` and the right-chain step whose
height range contains `q`; its upper tip in the original coordinates is
`v=f(q)`. All four side positions and source activation are checked with exact
rational comparisons. `exact_b1_structural_intervals` tracks the same directed
`(u,p,q,v)` relation across adjacent event cells and records its exact birth
and end event keys. A cross-shaped polygon test exercises a real nonempty B1
relation, not only a symbolic chain. These are *structural* intervals: the
routine does not yet prove rectangle containment throughout the interval,
check breaking configurations (BC), or include relations that exist only at
an event angle. A separate exact event-incidence path handles the latter below.

For fixed B1 side contacts `(u,p,q,v)`, the chart-area function is
`((w0+w1*t)*(h0+h1*t))/(1+t*t)`, with coefficients formed exactly from the
input coordinates. Its derivative numerator is quadratic. The private
`b1_stationary_orientations` routine locates every isolated interior stationary
angle within a structural interval, including one that coincides with an
unrelated staircase event. A flat area function is reported as a persistent
equality, not an infinite set of isolated roots. The scheduled points now feed
the exact candidate certification described below.

At a **rational** orientation, `b1_rectangle_at_rational` constructs the
contact-defined rectangle and `b1_feasible_at_rational` certifies its
containment with `exact_rectangle_contained`. The latter checks each full side
by exact first-exit ray shooting, checks an interior witness, and excludes any
outer or hole boundary entering the rectangle's open interior by partitioning
every polygon edge at the four support lines. Tests cover a contained B1
diamond, a concave notch, centered/off-center holes, tangent boundary contact,
rotation and a one-ULP-wide corridor.

### Certification at algebraic B1 orientations

`QuadraticValue` represents `a+b*r` for an exact real quadratic root `r`.
For cubic sweep keys it also supports reduced rational-function arithmetic at
the selected root, including exact signs and poles. The maintained B1 consumer
adds value-polynomial construction for exact area ranking across distinct
cubic keys; see [B1 evaluation](maintained-b1.md#why-structural-lifetimes-need-feasibility-boundaries).
For quadratic candidates, arithmetic reduces modulo the root's irreducible polynomial. Sign tests use
exact root/rational comparisons. Values from different generators can be
compared through their own minimal polynomials, allowing exact area ordering
across distinct event angles. Arithmetic between different irrational
generators is explicitly rejected. No trigonometric rounding is involved.

`algebraic_rectangle_contained` transforms the polygon into the same quadratic
coordinate field as a candidate. It clips every boundary edge against the
rectangle's **open** interior, rejecting any boundary intrusion, then tests
the rectangle center against the shell and holes. For a valid closed polygonal
domain this is sufficient: the connected open rectangle has constant domain
membership if it contains no boundary, and closure preserves containment.
This covers boundary tangency and holes wholly enclosed by the rectangle.
Valid, disjoint polygon rings remain an input precondition.

`certify_b1_interval_candidates` evaluates stationary angles and both structural
endpoints. When supplied the global catalogue, it also evaluates every
catalogue moment inside the interval. This is necessary when a hole or another
boundary feature blocks the unconstrained area maximum. For fixed B1 side
contacts, changes in containment/contact validity meet a polygon vertex and
rectangle side (a vertex-alignment equation), or a rectangle corner and polygon
edge (a hinge/edge equation). Both are among the global catalogue's possibilities.
All admitted rectangles have exact positive extents and closed side incidences;
an endpoint witness that moves onto a corner retains its originating B1 family
without claiming strict B1 classification there.

`certify_b1_source_candidates` connects actual staircase-derived structural
intervals and exact event snapshots to this evaluator. The tests construct four reflex contacts whose
area is `(12+10*t+2*t*t)/(1+t*t)`. The path discovers and certifies the maximum
at `t=sqrt(2)-1`, with exact area `7+5*sqrt(2)`. Another test inserts a hole,
making the best feasible point an internal breaking configuration at `t=8/15`,
with exact area `4028/289`. These are analytic fixtures, not comparisons with
the broad enumeration solver. At catalogue events, `event_b1_contact_possibilities`
also discovers support alternatives from the actual two chains, including
aligned tips that split an otherwise single step. Exact containment is still
required. A 12-vertex regression has a four-contact rectangle of area 24 at
zero rotation, with its family blocked on both sides and absent from all open
structural intervals. Its candidate carries `event_only=true`; this flag means
no supporting open-cell lifetime was found at that angle, not a new paper type.

This is a slow audit bridge, not a replacement for the paper's maintained
double staircase. It still does not derive `C`/`L` visibility guards or prove all
event-only and determining-set birth/death cases from both chains. It is
intentionally private so users are not given an apparent guarantee that the
public solver now has the paper's completeness or complexity.

## Maintained moving-state path

`MovingStaircaseState` keeps stable step generations in linked chains with an
intrusive AVL order index. Given affected handles, a rewrite visits only its
outgoing/incoming steps and the balanced-index paths. `first_satisfying` answers
a monotone geometry predicate in `O(log n)` predicate calls, without storing
angle-dependent sort keys or relabelling the chain. A caller can evaluate the
appropriate endpoint height only at visited steps. Both chains can be changed
in one prevalidated batch; unaffected handles retain their addresses.

`LiveCertificateQueue` stores only current certificate slots and reverse
dependency links. Retiring a generation cancels its dependent events directly,
not by scanning the queue. Each step/kind has one **next** certificate; this is
not yet the paper's separate source-level stream of all cross-chain alignment
events. Those must not be lost merely because a current step retires. Use
`next_batch`, plan against the unchanged state, then `apply`: an unresolved
geometric plan must not consume the pending event. Same-time geometric closure
is still the caller's responsibility.

The local planner currently supports these isolated interior cases:

| Event | Local rewrite | Restriction |
|---|---|---|
| Vertical extremal-vertex alignment | `(a,b),(b,c)` becomes `(a,c)` | Reclassify the merged support, including a collapsing old oblique; lower endpoint is not simultaneously collapsed |
| Horizontal extremal-vertex entry | `(a,b)` becomes `(a,v),(v,b)` | Reclassify both children, including a new lower oblique; `v` may be convex or reflex |
| Hinge/edge crossing | Replace one step's oblique support | Strict interior of a canonically directed descending edge; nonzero crossing derivative |
| Incident oblique axis alignment | Replace one step's oblique support, preserving both vertices | Finite vertical collapse or horizontal appearance; exact before/after support predicates certify the direction |

These handlers evaluate exact rational/quadratic incidences at the event, not
an angular epsilon or a reconstruction on the far side. They require a valid
before-frontier and an isolated, visibility-certified event. They do not yet
generate those certificates. Ray-foot steps and unresolved compound branches
are explicitly rejected. Unrelated simultaneous events cannot be detected
from one local witness alone. A convex extremal vertex is not a reflex *tip*:
the private endpoint factory is named `at_vertex` to preserve that distinction.

### Simultaneous interior merge runs

`plan_interior_merge_batch` handles a separate, explicit compound case:
several vertically aligned consecutive extrema in the before-frontier.
For example, if `a`, `b`, and `c` align vertically, it replaces
`(a,b),(b,c),(c,d)` by `(a,d)` in one rewrite. The uppermost vertex survives;
the lower aligned vertices disappear. It does not create transient `(a,c)`
steps, mutate the chain while discovering the run, or regenerate a staircase.

Starting from any alignment witness, the planner follows predecessor links
to the top of the run and successor links through the lower surviving step.
The affected old obliques and the removed vertices' incident edges supply the
new support candidates. Before-support checks use constant-size neighborhoods;
only the single merged step is checked against the entire candidate union.
Repeated certificates reuse the already discovered run. Independent runs,
including runs on both chains or adjacent runs sharing a retained vertex,
are planned from the same immutable state and committed together. Canonical
ordering assigns the same new generations regardless of certificate order.

For `m` witnesses and `k` affected steps, the planner uses `O(m+k)` exact
geometric predicates, `O((m+k) log(n+m+k))` container work and `O(k)` auxiliary
storage, separate from arithmetic bit cost. Tests check a 1,024-step run
with three copies of every witness, not just the final topology. Other tests
cover transformed/scaled inputs, a clockwise hole, adjacent runs, and an
actual double staircase whose two chains merge at the same global angle.

This is an implementation extension for collinear degeneracies, not a claim
that the paper specifies this batching policy or that general compound closure
is finished. It requires visibility-certified witnesses covering every changing
run and no interacting split, hinge crossing, endpoint or ray event. Such mixed
witness batches, invalid witnesses and generation exhaustion raise errors
without changing the frontier or consuming the pending queue. An unseen event
outside the supplied witness set cannot be detected by this local planner.

### Simultaneous interior split runs

`plan_interior_split_batch` handles the time-reversed, axis-reflected case:
several vertices enter the horizontal portion of one before-step at the same
angle. It produces `(a,v1),(v1,v2),...,(vk,b)` directly, with entries ordered
by exact event-chart `x`. Duplicate references do not create duplicate steps.
All witnesses name the original `(a,b)` generation, not intermediate children.
Independent affected steps on either chain are planned together and assigned
new generations in a deterministic order.

**The event map must supply the complete visible entry set.** Unlike a merge,
following the existing chain cannot discover vertices not yet on it. A single
next-event certificate for a step therefore needs a bundle of all its
equal-angle geometric witnesses; scheduling one competing step-slot per entry
would lose contacts. This handler does not construct that event map or scan
the polygon to fill in missing witnesses. Mixed merge/split, independent
hinge/edge crossings and endpoint/ray transitions remain outside its contract.

The handler checks that each entry is strictly between the old endpoints,
horizontally aligned with the lower endpoint, and on the exposed horizontal
piece, not hidden behind the old finite oblique. It checks the one before-step
against the union of incident candidates. Each child only checks its entering
endpoints' incident edges and the inherited old support: a new oblique must
meet an entering endpoint; an unchanged one comes from the old step. Thus
support classification takes `O(k)` predicates for `k` unique entries, not
`O(k^2)` child/edge combinations. For `m` supplied witnesses, grouping and exact
ordering cost `O((m+k) log(n+m+k))` container/comparison operations with `O(k)`
auxiliary storage, apart from arithmetic bit complexity.

Tests cover reflected merge traces, both chains at one global angle, adjacent
steps, hole-boundary entries, transformed/scaled coordinates and a 1,023-entry
split with repeated witnesses. The long fixture checks hand-derived steps and
oblique supports as well as work counts. Convex and collinear boundary entries
are retained even when separated by one floating-point spacing; cyclic ring
reindexing checks that geometric order is not confused with reference-ID order.
Hidden-but-aligned vertices are
explicitly rejected without consuming the event; a corrected retry succeeds.
This extends the local kernel, not the completeness claim for the sweep.

### Fixed-support endpoint changes

`plan_endpoint_step_event` handles endpoint support transitions without
changing any extremal vertex or scanning the polygon:

- A downward-directed supporting edge turns vertical; its oblique segment
  becomes vertical and the step becomes a hinge step.
- A rightward-directed supporting edge turns horizontal; the hinge step
  acquires an oblique segment on that edge.

Both are one-step, one-generation rewrites. The oblique may lie on the
source-foot edge or an edge incident to the opposite fixed tip; these are
separate witness fields. Nonincident alignments require compound vertex
handling and are rejected. The coordinate-axis alignment certificate is linear;
exact moving-foot one-sided support predicates validate both states, including
the other incident edge. The foot and hinge must lie strictly inside their
respective finite edges, the other step
endpoint must be a polygon vertex strictly southwest of the source, and the
expected before support must match.
Cases touching an edge endpoint, containing two ray feet, or requiring vertex
entries/losses or ray jumps are outside this handler's contract.

`plan_endpoint_split_event` handles a vertex meeting the horizontal part of
`(L,b)`, replacing it with `(L,v),(v,b)`. This is the `V(b)` branch of the
paper's endpoint discovery, distinct from a secondary-ray contact in `L(u,e)`.
It checks the exposed finite horizontal piece and classifies both children
from the old oblique, foot support and incoming vertex's incident edges.
An equality `v.x=L.x` is a compound corner contact, not this strict split.
The autonomous driver certifies stable first-exit ownership and containment
before scheduling either kind of endpoint change; local kernels do not scan
the polygon or prove visibility themselves.

`fixed_edge_ray_foot` supplies the exact intersection and checks finite incidence,
directed ray distance and the canonically wound edge's domain-facing direction.
**The caller must still certify first-exit ownership on both event sides.**
A hidden edge can pass these local checks. Neither the helper nor the planner
performs visibility/ray shooting or reconstructs the frontier. With that
fixed-support, isolated-event precondition, local planning uses constant-size
geometry and the maintained edit costs `O(log n)` container work, excluding
exact-number bit cost and the external query needed to obtain the support.

The endpoint suite checks shell and hole supports, both directed chains,
reflection-dual events, rotation, scale and translation. Tests compare entire
after-frontiers against independent static snapshots while checking that only
one step and its dependent certificate are replaced; invalid witnesses leave
the pending event available for a corrected retry. A real double-staircase
fixture changes both endpoint steps atomically. A hidden exterior edge behind
a hole is a contract test: finite intersection succeeds, but differs from the
first exit returned by the independent ray oracle.
A coincident-source-ray regression has a valid before-step whose opposite
vertex reaches the source's horizontal ray and leaves the frontier at the
same angle. The endpoint-only planner rejects this interacting transition,
leaving its certificate queued for a future compound/ray handler.

### Fixed-support endpoint vertex entry/loss

`plan_endpoint_vertex_event` handles an isolated visible vertex meeting the
secondary ray through a source foot. `EndpointVertexEvent::step` always names
the **before-state foot-adjacent step**, including for a loss:

| Foot | Entry | Loss |
|---|---|---|
| Left `L` | `(L,b)` to `(L,v),(v,b)` | `(L,v),(v,b)` to `(L,b)` |
| Down `D` | `(a,D)` to `(a,v),(v,D)` | `(a,v),(v,D)` to `(a,D)` |

The source foot must remain strictly inside its visibility-certified first-exit
edge on both sides of the event. This is distinct from a source ray meeting a
polygon vertex and jumping to a different support. The entering/leaving vertex
must be strictly southwest of the source, with a strictly ordered retained
neighbor. The secondary ray must point into the domain at its foot; an edge
parallel to that ray is a simultaneous support-alignment case, not this event.

The moving-foot equations give `g = X_L-X_v` or `g = Y_D-Y_v`. Presence
requires `g < 0`: an entry crosses positive to negative, and a loss crosses
negative to positive. Exact one-sided signs reject tangencies and persistent
equalities. An entry must lie on the exposed vertical/horizontal piece of its
old step, including its junction with an oblique; a merely aligned vertex
hidden beyond the oblique is rejected.

The candidate supports are the outgoing obliques, the fixed foot edge and the
two edges incident to `v`. Each old step is checked on the before side; each
new step is classified on the after side. There are at most two steps and five
distinct candidate edges. No ray scan, polygon traversal, numeric angle offset
or static staircase reconstruction is performed by the planner.

`endpoint_geometry.hpp` represents vertices and moving feet with homogeneous
chart coordinates. A vertex has linear numerators and denominator one; a foot
has quadratic numerators and a linear denominator. Supporting-edge predicates
with one moving foot can therefore have **cubic** numerators. They are evaluated
exactly at rational/quadratic/cubic event keys, using the first nonzero
Taylor coefficient for before/after signs. Evaluating a predicate alone does not require root
isolation or change the degree of the endpoint-event incidence equation.

The rewrite is pure until committed through `LiveCertificateQueue::apply`.
Only one or two old generations and their dependent certificates are retired.
Tests check explicit support identities, independent exact after-frontiers,
shell/hole supports, left/down and right-chain roles, transformed inputs, and
an irrational event with `168t^2-15t-2 = 0`.

Visibility-certified witnesses and the valid before frontier are still caller
preconditions. A loss of the last polygon tip joins the two feet when discovery
supplies a certified opposite-ray support. A vertical left support can lose its
lower endpoint together with its oblique; a horizontal down support can acquire
its left endpoint together with an oblique. These guarded local changes share
one rewrite. A tied neighboring vertex still requires a compound planner.
The kernel does not implement `L(u,e)` discovery or general mixed-event closure.

### Two-foot steps

`plan_two_foot_step_event` handles a step `(L,D)` whose two first exits may lie
on different edges. A visible polygon vertex entering through either secondary
ray splits it into `(L,v),(v,D)`. A finite hinge/edge incidence changes its
support without changing its endpoint roles. The discovery layer checks both
ray owners on both sides, finite incidence and closed-rectangle containment;
one-sided predicates classify all old/new obliques. Last-tip loss is the reverse
transition and is handled by the endpoint vertex kernel. An ordinary interior
merge reaching D uses `plan_terminal_merge` and the certified down support.

Two moving feet do **not** require quartic event keys. In a fixed quarter frame
put `h=(-1,-t)`, `v=(t,-1)`. For each directed line e let
`c_e=cross(e,u-p_e)`. Then the opposite rectangle corner is
`H=u-c_L*h/cross(e_L,h)-c_D*v/cross(e_D,v)`.
Substitution into a third edge and multiplication by the two linear denominators
gives a quadratic. Expanding homogeneous rotating coordinates first introduces
a redundant `1+t^2` factor. `two_foot_hinge_equation` forms the quadratic directly.

The analytic regression uses `L.x=(-25+50t-35t^2)/(5-t)`,
`D.y=(-5+5t-15t^2)/(1+t/2)` and the world edge
`x+y+10-1/16=0`. The event satisfies `1199t^2-2637t+10=0`.
Reflection reverses disappearance into appearance on the other chain; rotation
and scale preserve the key. Tests check support identities, stable neighboring
handles and replacement certificates, in addition to full snapshots.

A shared-edge triangle retains its constant-time geometric shortcut: until a
source-ray change, no other boundary can enter it. Other two-foot discovery
currently scans polygon features. Corner ties and interacting same-time changes
remain explicitly unsupported.

### Continuous source-ray edge changes (R-CONT)

This is an implementation subcase of a ray foot meeting a vertex, not an
additional paper event category. First compare the limiting feet from the
certified before/after exit edges. A change of edge does **not** imply that
the foot jumps. When both limits equal the same visible vertex `q`, the
continuous branch uses `q`'s incoming and outgoing edges directly:

| Directed foot / one-sided tip condition | Local replacement |
|---|---|
| Left; `q` is not a before-tip | `(L,b)` becomes `(L,b)` with a new foot owner and generation |
| Left; `q` is a before-tip | `(L,q),(q,b)` become `(L,b)` |
| Down; `q` is not an after-tip | `(a,D)` becomes `(a,D)` with a new foot owner and generation |
| Down; `q` is an after-tip | `(a,D)` becomes `(a,q),(q,D)` |

The incoming edge's one-sided horizontal direction decides the left case;
the outgoing edge's one-sided vertical direction decides the down case.
All inherited/new obliques are classified on both open sides, not copied
based only on the endpoint count. The retained endpoint may be the other
moving foot; its first-exit support must then remain unchanged.

Coverage of this **isolated local case**: with nonparallel incident ray
supports, positive before/after rays and only one visible event vertex, the
source foot continues through `q` along adjacent edges. There is no newly
exposed nonlocal chain. For a left ray `q` crosses above the source's horizontal
line; for a down ray it crosses to its left. Hence only the endpoint step and
possibly the step through `q` change, provided no independent step event
interacts with this range. Positive retained dimensions, old support checks
and rejection of tied ray witnesses enforce the supported contract. They do
not establish global isolation or complete event scheduling.

`continuous_support_change` is shared by the two existing ray planners: it
visits at most two old steps, creates at most two, and constructs no helper.
A whole two-foot range additionally performs two linear opposite-ray queries.
The 192-case test family (with no three collinear input vertices) varies foot role, tip presence, hinge/oblique support,
two-foot ranges, staircase frame, rotation and binary scale. Explicit support
identities and locality checks supplement full before/after snapshots. The
autonomous tests check one-to-one handoffs on both chains, including reflected
time order. Other jump directions, source activation and interacting ties are
not silently treated as this case: the isolated inward-left/outward-down jumps
have their own guards, and activation has separate interval bookkeeping.

### Inward left and outward down jumps

When the left limiting foot jumps inward to q, the visible first tip q leaves
the source's lower half-plane. The rewrite is `(L,q),(q,b) -> (L,b)`.
The time-reversed down-foot case is `(a,D) -> (a,q),(q,D)` with the foot jumping
outward from q. Both incident edges must lie on the prescribed side of the ray;
both first-exit limits determine the branch. The unchanged splice endpoint
can be the other moving foot, whose support is independently certified.

These cases share the constant-size endpoint rewrite with continuous handoffs.
They use no helper or chain search. The 32-case ray-tip family varies jump
direction, inherited hinge/oblique form, two-foot range, chain frame and rotation.

### Isolated down-ray suffix contraction

`plan_down_ray_shift` consumes the before/after ownership from `SourceRayIndex`
for a supported ray jump: one visible vertex `q` begins the right-going
edge that becomes the new down-ray support. The limiting foot jumps strictly
upward, and both neighboring rays have positive initial segments.

The planner searches the maintained AVL order for the old step whose vertical
extent straddles `q`'s event height. It replaces that step and its suffix and
preserves every preceding generation. The new edge's one-sided slope decides
whether the replacement has one or two steps:

- Ascending afterward: the new foot is above `q`, giving `(a,D)`.
- Descending afterward: the new foot is below `q`; insert the tip and emit
  `(a,q),(q,D)`. The latter has the new ray edge as its oblique support.

The cut step's old oblique is classified on the after side: it may be retained
with a shorter extent or disappear into a hinge. There is no staircase
reconstruction in either branch. A range reaching the left foot additionally
performs the two linear ownership checks described below.

In the ascending branch, `q` is a ray witness, not an after-state extremal
vertex. Unconditionally inserting it is wrong; unconditionally omitting it
is wrong in the descending branch. The exact event's closed ray geometry is
retained separately in the ray index for later event-only contact processing.

For `k` retired steps, locating and collecting the changed range takes
`O(log n + k)` geometric/container operations; committing it costs
`O((k+1) log(n+k))`, excluding exact-number bit costs and the opposite-ray
queries when the range reaches both feet. The tests exercise a
three-step-to-one-step replacement, preserving the three preceding steps and
their addresses/certificates. A second fixture cuts inside an oblique; both
are tested under right-chain conversion, rotation, scale and translation.

In the untransformed fixture, `u=(0,10)`, `q=(0,0)` and the new edge is
`q -> (20,4)`. Immediately after `t=0` its down-foot height is
`10*t*(4-20*t)/(20+4*t) > 0`, whereas `q` has height zero. The suffix
`(13,16),(16,19),(19,D)` becomes `(13,D)`, retaining vertex 13 at `(-8,2)`.
Moving the notch down to `q.y=-15/4` instead cuts the old oblique edge 15
from `(-22,-2)` to `(-5,-4)`: at the event it meets the new foot's horizontal
level at `(-57/8,-15/4)`, strictly right of the retained vertex's vertical
line `x=-8`. This gives a direct geometric reason to retain the truncated
oblique in that variant, independent of snapshot agreement.

Changing the new edge to `q -> (20,-2)` gives
`D.Y=10*t*(-2-20*t)/(20-2*t)<0` immediately after zero, and `q.X=0<u.X=10*t`.
Thus `q` must be inserted between the retained vertex and the down foot.
For a horizontal new edge `q -> (20,0)`, the exact height is `D.Y=-10*t^2`:
the terminal step is small but genuinely nonzero. The derivative-based
one-sided predicates retain it without an angular tolerance. The reflected
case has a vertical old left support and a before-step width of second order.

These are isolated contraction branches, not every ray shift. Source activation,
multiple visible ray witnesses and cuts at an existing extremal height are
explicitly rejected without consuming the pending event. Opposite-ray changes
are checked when the affected range reaches that foot, not on every update.
A singleton ray witness does **not** exclude an independent simultaneous
step change elsewhere: the valid-before-state/no-interacting-event precondition
still requires the future mixed-event scheduler. The complementary isolated
left-ray expansion is implemented below; other shift/compound branches remain
unfinished.

### Isolated left-ray prefix expansion

`plan_left_ray_shift` implements the complementary Lemma 12 construction: a
left-ray blocker `q` disappears and the limiting foot jumps strictly leftward.
The replaced old range is `(L,b)` if `q` was not an extremal vertex, or
`(L,q),(q,b)` if it was. In the latter case the first step's support must be
the departing ray edge; both old steps are validated before the helper is built.
The new prefix bridges to `b`, using the old **body** step's oblique rather than
the departing first edge. All later step generations, addresses and unrelated certificates are
preserved. The ray index must certify active rays on both sides, one visible
witness, and the expected departing support. A splice at `q.X=b.X` remains
unresolved. The terminal endpoint may instead be the down foot, as below.

The paper constructs the helper `S(q)` at the event. Our after-state needs an
additional distinction: immediately afterward `q.Y>u.Y`, so constructing
`S(q)` at that *later* orientation may hide a main-staircase vertex in the
narrow strip between the two top edges. [`left_ray_helper`](../cpp/src/ray_shift_helper.hpp)
instead uses `w=(q.X,u.Y)`. At the event `w=q`; on the after side its top edge
is exactly the main top edge. The certified main left-ray segment contains
`w`, so the helper's left foot is the new main foot. Its downward first exit
is computed exactly, and its right boundary ends at `q.X<b.X`, before the
retained suffix. This is an explicit one-sided refinement of the paper's
event-time construction, not a claim that the paper specifies rational germs.

The narrow-strip regression has `u=(10,0)`, `q=(0,0)`, a far-left edge on
`y=x+11`, and `v=(-11,-15)`. As `t` increases from zero, the main left foot's
local X coordinate is `-11-21t+O(t^2)`, the literal `S(q)` foot's is
`-11-11t+O(t^2)`, and `v.X=-11-15t`. Thus `v` belongs to the main frontier
but is strictly left of the literal helper frontier. Exact ray queries and
separate static staircases confirm both inequalities and the differing tip
sets. A hole variant blocks this corner and introduces hole-boundary contacts;
the projected helper handles both cases.

The helper enumerates the anchored-rectangle frontier in this left subdomain.
Its internal polygon vertices above `b.Y` become new main extrema in order.
Neither helper foot nor `q` is inserted as a polygon extremum. If the helper
crosses `b.Y`, its crossing step supplies the bridge support. If it ends above
`b.Y`, its last support and the old first-step oblique supply the bridge;
the old support may need extending rather than simply copying the helper's
terminal step. Exact one-sided finite-edge predicates classify that bridge.
The valid old first step and the isolated-event precondition certify the
unchanged right-hand portion; the retained suffix is not traversed.

For example, reflecting the down-ray fixture gives `u=(10,0)`,
`q=(-15/4,0)` and retained `b=(2,-8)`. At the event the helper's downward foot
is `(-15/4,-57/8)`, above `b`. Its last extremal vertex is `(-4,-5)` and the
edge from `(-4,-5)` to `(-2,-22)` must continue beyond that helper foot into
the bridge to `b`. Stopping at the helper foot would omit part of the step.
The tests explicitly check this support and the one-old-to-three-new rewrite,
including right-chain conversion, non-axis-aligned events, scaling and translation.

[`EventGerm`](../cpp/src/event_germ.hpp) is an ordered field of reduced rational
functions in the chart variable `t`, with the event root and before/after side
as context. Comparisons use the first nonzero Taylor coefficient at the exact
rational/quadratic/cubic root. Equality means function identity, not equality only
at the root: `t-r` is nonzero on either open side even when its limiting value
is zero. Polynomial GCD cancellation controls expression growth; removable
zeros and poles do not require a guessed angular offset. This field is used
for helper construction and the two-moving-foot ray predicate below; the
existing one-foot/interior local predicates retain their small degree bounds.

One helper is constructed per supported left-ray jump. The current generic
frontier builder costs `O(n^2)` ordered-field operations, with `O(n)` stored
geometry, plus `O((k+1) log(n+k))` to commit `k` new steps. Rational-function
normalization and exact-number bit costs are additional. This is **not** the
paper's prepared linear helper construction or its total kinetic bound.
Completeness of the supported splice takes priority here; ordinary supported
step events still perform no helper or full-frontier reconstruction. General
mixed events, whole-chain activation and the remaining ray branches are not
implemented by this handler.

### Ray-shift ranges spanning both feet

A valid affected range can have no retained polygon vertex: for example,
`(L,D)` becomes `(L,q),(q,D)`, or a whole old chain contracts into `(L,D)`.
Both ray planners now handle such ranges. The one-foot support predicates
above do not accept two moving endpoints;
`plan_two_foot_step_event` handles their ordinary changes separately.

The opposite ray must stay positive with the same first-exit edge on the
before and after sides. Two `source_ray_side` queries certify this, with
`opposite_ray_edges_tested=2*n`. A simultaneous ownership change is left
pending without changing the state or queue. Stable ownership is not a proof
of global event isolation or an excuse to omit event-only tangent contacts.

[`ray_step_geometry.hpp`](../cpp/src/ray_step_geometry.hpp) intersects the two
moving rays with their separately certified supports using `EventGerm`.
It applies the same finite-edge/domain-side/hinge predicate as the one-foot
kernel, without its cubic numerator restriction. Candidate supports are the
old cut/body oblique, the new ray edge where relevant, the helper crossing
support for left expansion, and the known stable opposite-ray edge. It does
not enumerate all edges to classify a step or rebuild the main frontier.

For left expansion, helper clipping uses the down foot's **after-side height
function**, not its limiting height at the event. This preserves the correct
ordering when a helper vertex and the down foot have equal event-time heights.
The unchanged-support checks add `O(n)` operations only to these ray updates;
ordinary down-ray contractions retain their `O(log n+k)` geometric cost.
Whole-chain replacement is distinct from whole-chain activation: both rays
and a valid before-chain must already exist. Activation and mixed events are
still outstanding.

### One-sided support selection

For an interior vertex entry/loss, the planner considers only the old step obliques and
the entering/leaving vertex's two incident edges. Under the isolated-event
precondition this is a constant-size set; no polygon scan is required. For each
new step `(a,b)`, an edge `p->q` supplies its oblique only if, immediately after
the event:

- it descends rightwards (`p.x < q.x`, `p.y > q.y`);
- both axis intersections are on the finite edge
  (`p.x <= a.x <= q.x`, `q.y <= b.y <= p.y`);
- `a` and `b` lie on the edge's domain-side half-plane; and
- the hinge `(a.x,b.y)` lies strictly on its exterior side.

The same checks validate the supplied old supports on the event's before-side.
Interior signs are linear or quadratic in the exact chart coordinate; the
moving-foot extension above also supports cubic numerators. At an event
root, the first nonzero Taylor coefficient determines its one-sided sign;
a double root does not spuriously flip sign, and an identically zero equation
stays zero. No small angular offset or guessed post-event ray is used.
No compatible oblique means a hinge step; multiple compatible obliques remain
unresolved rather than selecting one without a visibility argument. This local
rule does not establish event-map coverage or source visibility on its own.

For a constant-size event and affected-dependency set, maintained-state work is `O(log n)`
ordered-container operations, apart from exact-number bit complexity and
external geometric queries. A shift involving `k` steps costs `O(k log(n+k))`.
Invalidating `d` dependent certificate slots adds `O(d log n)` for bounded-size
certificates; unrelated slots are not visited.
This is a local data-structure bound, **not** a complete sweep bound. The
paper permits ray events to replace many endpoint steps, charging their shifts
separately; it does not rebuild every staircase at every ordinary step event.

Tests verify constant touched-step counts on a 20,000-step chain, logarithmic
ordered searches, bounded rescheduling, and dependency-local invalidation
among 10,000 queued certificates. Geometric fixtures check local before/after
transitions, convex as well as reflex extremal vertices, clockwise hole
boundaries, directed right-chain roles, reflection-dual split/merge pairs,
translation/scale/rotation variants and an irrational hinge event. Static
snapshots are used only as test checks for these edits.

## Atomic state and lifetime processing

`EventEngine` consumes already-guarded `EventCertificate`s. `EventState`
contains ordered steps of each directed chain, relation instances and active
families. Step/relation instances have unique IDs that are never reused:
an ID represents one generation, not a permanent feature of the polygon.
Reappearing geometry therefore cannot reactivate an old certificate.

Each relation records its supporting **step generations**. Retiring a step
automatically retires dependent relations; families depending on either
close with their original contact witnesses. Relations currently depend on
steps directly, not on other relations. New relations must be initialized
explicitly with the appropriate generation dependencies.

An event transaction:

1. Groups provably equal event keys; distinct nearby keys form separate batches.
2. Excludes certificates whose recorded generations have retired.
3. Gives a pure planner the immutable before-state and the whole known batch.
4. Repeats planning when it reveals another registered same-time certificate.
5. Validates and stages the final chain rewrites and relation changes together.
6. Closes outgoing family intervals, retains event-only witnesses, then opens
   incoming lifetimes and commits the queue and state.

The registered certificate catalogue is finite and cannot be extended during
the transaction. Every extra closure pass adds an ID, so this closure process
terminates without a numerical iteration cap. Deferred same-time certificates
must be justified by **before-state** instances. An induced event depending
on tentative new geometry must be expressed through its before-state witness
and a compound plan; this interface is not a solver for arbitrary mutually
recursive geometric transitions.

Rewrites name a contiguous outgoing range in the original chain. Independent
ranges can be changed together. Overlapping rewrites must be resolved into
one compound before-to-after rewrite; applying them in incidental queue order
is rejected. Merge/split/oblique counts, endpoint continuity, stable external
endpoints and unique internal extremal vertices are checked. The planner is
still responsible for proving that the chain is the correct geometric frontier.

Ordinary planner or validation exceptions leave the queue, frontier position,
generations and family histories unchanged, allowing a corrected retry.
Preparation states are separate from production initialization. A family
that disappears and returns has separate closed lifetimes; one born and
lost within a batch is recorded with equal endpoints, not discarded. The
terminal cut flushes surviving lifetimes only after pending geometric events
have been processed.

## Bounded autonomous double-chain integration

`AutonomousStaircaseSweep(polygon, source, begin, end)` accepts no event witnesses
from its caller. It initializes both directed frontiers once, obtains the next
event of each live step, plans a complete queued batch against the before-state,
prepares replacement discoveries, then commits local rewrites. Unchanged steps
retain their identities and addresses. Only new steps and immediate neighbors
are rediscovered; retired generations lose their certificates. Ordinary events
do not invoke the static frontier builder or the global audit catalogue.

The initial **development scope** is a canonical, hole-free polygon and a
rational regular start inside an interval where both chains are active. The
requested interval is at most one turn. General isolated two-foot step changes,
both jump directions for each foot, terminal merges and last-tip losses are
handled. Pure merge/split runs and overlapping step changes with fixed ray
owners are now grouped and applied atomically, including hinge/vertex contacts.
Compound ray ranges now have the complete boundary-feature query described
below. These local mechanisms alone do not establish discovery coverage;
the current sweep also uses the conservative certificates described in the
[full-rotation argument](staircase-completeness.md).

`source_active_intervals` computes the paper's source tangent intervals, clipped
to a requested directed range. The source must be reflex, and both incident
boundary directions must be above the rectangle's top side. Merely testing
three positive axis rays is insufficient: an excluded wedge can lie between
two of those rays. The interval finder also checks first-exit activation in
both staircase frames and distinguishes activation/deactivation from user cuts.

At a true activation boundary, `initial_staircase_after` constructs the exact
right-limit topology using rational-function germs. There is no sampled initial
angle, so events arbitrarily close to activation are not skipped. At deactivation
the run closes with its left-limit topology. For example, privately:

```cpp
for (const auto& interval : source_active_intervals(polygon, source, begin, end)) {
    AutonomousStaircaseSweep run(polygon, source, interval.begin, interval.end,
                                {true, interval.ends_at_deactivation});
    while (run.advance()) { /* inspect run.trace().back() */ }
}
```

There are two initial frontier constructions per active interval; ordinary
events still use local rewrites. Closed-boundary rectangle/family processing
belongs to G2 and is not implemented by this lifecycle bookkeeping. The interval
list represents positive-width active ranges; an isolated boundary orientation
is not returned as a zero-length sweep.

The [nine-vertex executable trace](../examples/README.md#experimental-native-moving-staircase-trace)
demonstrates actual automatic rescheduling:

| Global chart coordinate | Discovered change | Consequence |
|---|---|---|
| `t=0` | Left endpoint vertex 1 disappears | Two steps retire; their replacement gets a fresh next-event certificate |
| `t=2/21` | The same vertex reappears | A new interior step is created and queried for its next event |
| `t=3/13` | That interior step's oblique becomes vertical | One local support is removed; both extremal vertices survive |
| `t=1/4` | The last step's oblique becomes vertical while its down foot stays on another edge | One endpoint-step support is removed, without a ray shift |

The opposite chain keeps its original step handle; each edit also preserves
the untouched prefix/suffix. The run reports two initial frontier builds,
four batches, and five retired/five created step generations. Extending the
interval to `t=1` now processes the continuous ray handoff at `t=2/5` and
a subsequent down-foot vertex loss at a quadratic key. The inward left jump at
`t=5/8` removes the last tip and creates `(L,D)`; the next two-foot entry restores
a tip at the other root of `570t^2-621t+163=0`. The interval finishes with eight
batches, eleven retired and ten created step generations, and two initial
frontier builds. A reflected run processes the whole interval in reverse,
including last-tip loss and outward down jumps. Separate fixtures discover horizontal
first-step splits, with both hinge and oblique before-states.

Fixed-vertex discovery now queries cached common-visibility event lists;
endpoint discovery still scans features and reuses fixed-support endpoint
indices and source-ray streams. Visibility/containment filters can make an
endpoint discovery quadratic in polygon size; this is deliberately slower
than the paper's `C`/`L` query bounds. The established local-update costs
must not be advertised as a bound for this whole driver. A full frontier scan
or broad rectangle enumeration is not used as a fallback.

Integration also exposed a necessary arithmetic boundary: a moving-foot hinge
meeting a **third**, nonincident edge can have a genuine cubic event angle.
For a constructed valid polygon the equation is
`623*t^3 - 539*t^2 - 401*t + 5 = 0`, with a root between `0` and `1/50`.
The driver now isolates these roots exactly, rejects roots on irrelevant
line extensions or hidden geometry, and schedules finite visible incidences.
One-sided support predicates distinguish appearance, disappearance and tangent
contacts. The existing endpoint-step planner handles isolated strict incidences
by replacing one step and its certificate. Edge-endpoint contacts are passed
to the compound step planner described below. This replaces the old conservative
root-absence refusal. Ray interactions use the complete range query below.

### Atomic step batches with stable ray owners

The batch groups certificates whose **before-state step ranges overlap**,
including transitive overlap. This matters when `(a,b)` merges while `(b,c)`
splits: applying either event first would retire a dependency of the other.
All groups are planned before any topology or queue mutation. Pure interior
merge/split runs use the existing output-sensitive kernels. Isolated ordinary
events retain their original kernels.

For mixed step groups, `plan_compound_step_event` resolves only the connected
affected range. It collects its old obliques, incidence witnesses, and their
incident edges. At an aligned oblique collapse, the edge's endpoint and its
other incident edge can both become exposed; those features must be included
together. Hinge/vertex witnesses from two incident edges or secondary rays
are deduplicated, but boundary-only contacts remain in the event trace.

The kernel constructs this bounded patch over exact one-sided rational
functions. Its before topology must reproduce the supplied old steps, and its
after topology supplies one rewrite. An unchanged after topology consumes no
step generations. Neither an angle epsilon, a traversal of the remaining
staircase, nor a scan of the polygon is used by this kernel. It is **local patch
construction**, not a constant-time update: for `k` supplied features it costs
`O(k^2)` geometric work. The work counters `compound_patches`,
`compound_old_steps`, and `compound_edges` report this work separately from
whole-frontier initialization and ray helpers.

The autonomous driver queries **all boundary edges meeting the closed range
box** before invoking this kernel, including stable-foot compound changes.
Consequently the after-patch no longer depends on certificates enumerating
every coincident vertex and support. The coverage argument is local: any
finite edge meeting the before/after patch arbitrarily close to the event
must have a point in its closed limiting box. An edge excluded by a strict
bounding-box gap cannot enter an infinitesimal neighborhood. Touching boxes
are retained, including collapsed dimensions; hidden features are rejected
by the patch envelope.

The supplied range must contain every disappearing extremal endpoint.
`close_changing_range()` now expands each seeded range to surviving after-state
extrema before overlapping requests are grouped. This closes the former
changing-range obligation within the [scoped argument](staircase-completeness.md).
The generic kernel can still take an explicitly certified local witness set;
the autonomous driver uses the complete boundary query for compound patches.
`step_patch_queries` and `step_patch_edges_tested` account for stable-foot
queries separately. Ordinary isolated and pure merge/split-run kernels retain
their specialized updates.

### Compound ray ranges and validation

Ray ownership is taken independently from the before and after sides of the
same exact event key. The ordered chain identifies the affected prefix or
suffix using the **limiting** new foot coordinates. Tied extremal coordinates
are included in the range. Searching the old tree with after-germ coordinates
would be incorrect: equal-coordinate tips can reverse their order at the event.
Overlapping prefixes, suffixes and step changes are merged before planning.
Several visible witnesses of one ray share one range collection and remain
separate witnesses in the trace.

Isolated ray kernels remain the fast proposal path. Before accepting a proposal,
`ray_proposal_feasible` checks its incoming steps against all polygon edges in
the exact after-neighborhood. For a hinge step, the union of source-anchored
rectangles is the source/hinge rectangle. An oblique clips that rectangle by
its interior half-plane. A boundary edge entering the open convex region
invalidates the proposal; edges on its boundary are allowed. The active source
tangent interval establishes the interior side near the source. This check
uses rational-function germs and segment clipping, not another staircase
construction or a sampled angle. It costs `O(n*k)` predicates for `k` proposed
steps, counted by `ray_validation_edges_tested`.

A rejected isolated proposal, tied cut or overlapping ray batch uses
`complete_boundary_patch`. This scans polygon edges for overlap with the closed
bounding box of the affected before/after range. The query includes newly
exposed, possibly distant boundary and all boundary-touching features; it does
not assume they were incident to the old steps. The bounded patch then verifies
the old topology and computes its exact after topology with the new ray owners.
Even when endpoint/oblique labels are unchanged, a changed foot owner starts
new step generations and replaces their certificates.

This handles the tested simultaneous continuous handoffs, discontinuous jumps,
and multiple aligned ray witnesses. It is an explicit correctness-first
extension of the isolated kernels. The query costs `O(n)` and the selected
patch envelope costs `O(m^2)` for `m` included features; a ray event may legitimately
affect the whole chain. **This is not the paper's ray-update complexity.**
`ray_patch_queries` and `ray_patch_edges_tested` account for the extra queries.
Ordinary step events still use local kernels; the implementation does not
reconstruct both source staircases at every event.

All-source interval tests also exposed and now guard two discovery errors:
the foot edge's own endpoint reaching a hinge during an axis alignment, and
an entry being incorrectly filtered out when a different old oblique becomes
axis-aligned at the same key. Closed aligned segments remain valid contact
locations even when their open-before slope has become zero.

Tests combine hand-derived event times/topologies, generation and locality
checks, transformed inputs, the reflected right-chain sequence, retained-endpoint
double contacts, exact cubic appearance/disappearance with reflection, rotation
and scaling, and exact-cell snapshot audits. The snapshots share
the initialization frontier builder. The older quadratic catalogue alone
does not cover cubic cases; the root-partition audit below includes them.
Passing this slice is evidence
of integration and its checked transitions, not general candidate completeness.

### Double staircase events and the opposite step

Section 4.3 of the pinned manuscript requires horizontal alignments between
visible vertices in addition to events that change a single staircase.
`DoubleStaircaseEventIndex` in
[`double_staircase_events.hpp`](../cpp/src/double_staircase_events.hpp) now
builds that stream. Visible polygon vertices are collected from the existing
closed source-ray index, including tangent-only visibility. Every pair contributes
its exact horizontal-alignment keys; coincident keys retain every pair.
This takes `O(v^2 log v)` comparison/arithmetic work and `O(v^2)` storage for
`v` visible polygon vertices, separate from the slower visibility preprocessing.

The autonomous sweep merges this stream with the live step/ray queue. Between
structural events, extremal membership is constant: a pair can affect the
opposite step query only when it consists of opposite live extremal vertices.
Convex frontier endpoints are included as well as reflex tips; the query can
cross between oblique steps at a convex endpoint. Other alignments
are passed over until the next structural event. At a structural event all tied
visible pairs are retained, including vertices born or lost at that angle.
An alignment-only batch advances the event position and records both affected
contact ranges while preserving every live step and pending step certificate.
No new step generations are allocated.

Coverage of this stream follows from the staircase definition: a live extremal
vertex's source-anchored rectangle contains the source-to-vertex segment, so it is
a visible polygon vertex. Within a directed chart the two tips' height
difference is linear in `t`; its isolated roots are all stored in the index.
With fixed extremal membership, the opposite-step height ordering can change only
at one of these roots. Membership changes are processed by the structural
queue, with coincident alignments kept in the same batch.

`AutonomousStaircaseSweep::f(t, after, visited)` implements Section 4.4's opposite
step query using the maintained AVL order. Right-local X equals global Y, so a
monotone height query finds the step and its upper endpoint in `O(log n)` tree
visits. Exact one-sided functions distinguish the two owners at an alignment.
The current topology must represent the requested side; outgoing structural
relations must be queried before committing their retirement. An upper endpoint
that is a source-ray foot remains an endpoint. `OppositeStep::upper_is_tip`
distinguishes an actual reflex side contact from a convex frontier endpoint
or a source-ray foot; these alternatives must not be used as B1 side contacts.
This query and the queue events are available to future family/lifetime
consumers; [maintained B1](maintained-b1.md) now attaches its lifetime evaluation
without changing the topology scheduler.

The analytic regression has opposite tips `(0,3)` and `(10,3)` with source
`(8,8)`. At zero rotation `f` changes while neither staircase changes shape.
It is also tested at directed quadrant cuts after quarter rotations. The
full-interval audit independently checks every critical angle for an unscheduled
horizontal alignment of opposite live extremal vertices. Separate regressions
cover convex upper endpoints, coincident step/alignments and an alignment at
the requested open or closed interval end.

### Geometry at an event and at interval boundaries

Open before/after topology alone does not describe the closed frontier at the
event. `AutonomousSweepTrace` now records structured contact vertices, edges
and local ray roles; exact source rays with their before/at/after data; and
`ClosedStaircasePatch` geometry for each connected affected range. Contact-only
steps participate even when no rewrite occurs. The patch query includes every
boundary feature touching its closed box and preserves aligned polygon
vertices, so a zero-duration contact is not inferred from neighboring labels.
The live chains continue through their open after-state.

Full closed frontiers are constructed at the requested interval's start and
finish, including activation/deactivation cuts, and exposed as `initial_closed()`
and `terminal_closed()`. These extra constructions are counted separately by
`boundary_frontier_builds` (two per endpoint). Interior batches construct only
affected ranges. `closed_patches` and `closed_patch_edge_tests` report their
cost: an `O(n)` feature query plus an `O(m^2)` envelope for `m` selected features.
These contact queries do not yet achieve the paper's update bound.

A hand-derived simultaneous-ray regression demonstrates why this is necessary.
At its event the exact left foot is `(-144/7,10)` and the down foot is
`(0,-226/11)`. The rectangle `[-20,0] x [-20,10]` is feasible there. Before the
event the left ray stops near `(-15,10)`; after it the down ray stops near
`(0,0)`. Thus neither neighboring frontier supplies the complete event geometry.
Tests compare the affected closed patches with full exact event snapshots,
including cubic event keys, aligned vertex contacts and lifecycle boundaries.
The maintained updates do not use those full snapshots.

### Checking gaps between scheduled events

`gap_partition` in `test_autonomous_staircase_sweep.cpp` is a **test-only**
check of discovery, independent of the scheduler's finite-segment, visibility,
entry/loss and support filters. One probe in each queued interval was not enough:
two missed changes could leave the same topology at that probe. The new audit
partitions each gap using the following unfiltered exact roots:

| Geometric boundary | Audit equations |
|---|---|
| Vertex order / edge alignment | Every pair's rotated x- and y-coordinate differences |
| Secondary-ray vertex incidence | Each current source foot's x/y differences from every polygon vertex |
| Hinge meeting a boundary edge | For every live step and every edge, the cleared line equation at `(first.x,last.y)` |
| Singular foot formula | Both current ray/support denominators |
| Source-ray ownership / directed chart | All source-ray index moments and quadrant cuts |

Each live endpoint is represented by homogeneous rational chart coordinates.
The hinge equation is expanded without the production discovery filters;
one-foot incidences can be cubic. For two feet, the audit independently expands
the homogeneous expression and requires exact division by `1+t^2`, leaving
the quadratic used by the geometric model. Identically zero polynomials do
not introduce isolated cuts; other finite-boundary predicates still participate.

Every resulting open cell is checked against an exact static frontier on both
chains. The reasoning is a *first omitted change* check: the current endpoint
formulas remain valid up to the first missed change, which must encounter a
boundary of one of the listed geometric predicates. The test does not need to
guess the topology after a missed event to expose that first discrepancy.
Its cubic regression deliberately leaves an event unapplied and verifies that
the audit detects the resulting stale topology, also under reflection and
coordinate transforms.

The full-interval audit covers every reflex source in 17 polygons: concave,
star, corridor, simultaneous-event and spiral cases, two sheared spirals,
and eight deterministically generated integer-coordinate radial polygons.
This is stronger regression evidence, **not a proof for arbitrary input**.
Snapshots still share the frontier primitive. At critical angles inside queued
gaps, separate checks now reject unreported finite vertex/hinge-edge contacts
and opposite-extremal alignments. Rectangle-family ownership is not established by
these geometry checks. No
audit catalogue or static reconstruction is added to the production sweep.

## Verification scope and remaining work

The transaction tests include both symbolic chain/lifetime traces and
polygon-driven one-sided topology traces. They establish old-state
preservation, closure, invalidation, rollback and interval handling. The ray
tests establish rational geometric queries; the equation tests establish
algebraic identities. The polygon tests show that the new components work
together on their tested shapes. They do **not** establish that every topology
change of an arbitrary polygon is discovered by this catalogue.

Current obligations, after the [scoped topology milestone](staircase-completeness.md):

- **B1 is connected.** `maintained_b1.hpp` tracks step/tip/opposite-relation
  lifetimes, evaluates old determining sets before mutation, retains closed
  contacts and visits all sources across arbitrary full-turn cuts. The shared
  algebra also checks family-specific feasibility boundaries. See its
  [coverage argument and conservative costs](maintained-b1.md).
- **B2/B3 are connected privately.** [Their contracts](maintained-b2-b3.md)
  cover `g(q)` histories, visibility BCs, reflected forms and B3's separate
  finite-edge procedure. Structural intervals are not assumed feasible.
- **C/D/E/F generators are connected privately.** [Their coverage map](paper-generators.md)
  records C/D event families, E relationship lifetimes and cross-source routes,
  separate F events and shared BC ownership. The opt-in maintained A--F dispatch
  and exceptional-branch closure are described in the
  [candidate-coverage ledger](candidate-coverage.md). See also the
  [acceptance gates](staircase-specification.md#10-acceptance-gates-and-trace-requirements).
- **Scope extension.** Establish autonomous hole support and any broader
  degeneracy contract separately from the current general-position argument.
- **Efficiency.** Prove complete ordered `C/L/V` queries before removing
  conservative step-validity scans; recover the paper's update/query bounds
  without losing simultaneous-event or singleton-contact coverage.

Run the new focused suites after configuring native tests:

```console
cmake --build cpp/build-release
ctest --test-dir cpp/build-release --output-on-failure -R "projectmir_(event_|exact_|algebraic_candidates|moving_staircase_state|interior_step_events|endpoint_|source_ray_events|ray_step_events|left_ray_step_events|continuous_ray_events|ray_tip_events|two_foot_ray_events|autonomous_staircase_sweep)"
```

For source builds using another build directory, substitute that directory.
The later A--F integration made this the library's only solver; there is no
fallback to another solver.
