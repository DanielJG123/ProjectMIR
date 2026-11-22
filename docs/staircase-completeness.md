# Full-rotation staircase maintenance: the coverage argument

This milestone concerns the two maintained chains and their event geometry.
Rectangle families, MC/BC optimization, `g(t)` and the public MIR solver are
outside it. Code is in `AutonomousStaircaseSweep`, `SourceRayIndex`, and the
range/validity predicates in `compound_step_events.hpp`.

## Scope and mathematical obligation

The argument assumes a bounded, canonical, hole-free simple polygon with
distinct vertices, nonzero edges and the paper's no-three-collinear condition.
Coordinates are treated as the exact rational values supplied to C++.
Several additional degeneracies have regression coverage, but they are not
silently included in this general-position argument. Exact arithmetic routines
and the shared static frontier constructor are trusted geometric primitives;
the tests challenge them but are not a formal verification of their C++ code.

A full turn means examining every source-active interval in a directed
`[theta0, theta0 + 2*pi]` rotation, maintaining both chains throughout each
interval and retaining its exact endpoint geometry. Inactive intervals are
explicitly excluded by the local top-side-contact condition. This is the
Section 4.3 use of the double staircase, not a claim that the top contact is
admissible at every angle. `source_active_intervals()` and the native
`--full-turn` example make this lifecycle explicit.

The obligation is: starting with the correct right-limit chains, the next
queued orientation cannot lie strictly after their first geometric change;
processing its entire batch must produce the correct right-limit chains and
retain the geometry exactly at that orientation.

## 1. What certifies one step?

Let `(a,b)` be consecutive extremal endpoints, ordered from the left foot
toward the down foot in the chain's own coordinates, and let `u` be its source.
The region swept by rectangles anchored at `u` with opposite corner on this
step is the box `[a.x,u.x] x [b.y,u.y]`, clipped to the polygon-interior
half-plane of its oblique support when that support exists.

`ray_proposal_feasible()` checks, in the exact ordered field of one-sided
rational functions:

1. the endpoints are correctly ordered and inside the source's quadrant;
2. any oblique support has the correct orientation and finite intersections;
3. no polygon boundary segment enters this region's open interior.

The source's active interval supplies interior points near `u`. With no
boundary crossing the connected region, it is contained in the polygon.
Finite vertex endpoints and the oblique polygon edge block further southwest
expansion; actual first-exit feet block expansion past the end rays. Thus a
valid proposed step represents the frontier between those extremal endpoints.
In an open angular neighborhood, distinct vertices cannot lie on the same
axis-aligned segment. Intermediate polygon vertices on an oblique edge are
excluded by the input's general-position condition. Consequently this
geometric certificate also determines its open-neighborhood step topology.

The predicate now checks specialized replacement proposals as well as
compound proposals. An incomplete specialized proposal falls through to the
complete local patch before any topology is committed.

## 2. Where can this certificate first cease to hold?

While primary ray owners are fixed, a live endpoint has homogeneous chart
coordinates `(X(t)/W(t), Y(t)/W(t))`, for `t = tan(theta)` in its directed
quadrant. Fixed vertices have linear coordinates; moving feet have quadratic
numerators and linear denominators. Put `H=(a.x,b.y)`.

`discover()` constructs the isolated real roots of these active-step
incidences, independently of the guarded `V/C/L` proposals:

| Boundary of a validity predicate | Included equations |
|---|---|
| Vertex meeting an axis-aligned portion or a finite oblique endpoint | Each polygon vertex's x/y coordinate minus each endpoint's x/y coordinate |
| Hinge touching a finite boundary edge | Cleared line equation of every polygon edge at `H` |
| Support flattening or changing its finite endpoint role | Every polygon edge's rotated x/y differences |
| Moving-foot singularity | Endpoint denominators |
| Change entering through a source ray | The independently complete `SourceRayIndex` stream |

Endpoint ordering and source-quadrant limits are included because polygon
endpoints and the source itself participate in the coordinate equations.
For a hinge with two moving feet, the redundant `1+t^2` factor is divided out
exactly; the quotient is quadratic. One-foot hinge incidences may be cubic.

Why this list is sufficient: a finite segment first entering a region bounded
by horizontal/vertical lines must enter at a segment endpoint, a corner, or
an aligned edge. Those are the coordinate, hinge and flattening cases above.
An unrelated polygon edge cannot cross the interior of an active oblique
polygon edge because the polygon is simple. Contacts at its ends are already
included. Changes through the top/right source sides are primary ray events.
First-exit ownership cannot change between directed source/vertex alignments:
distinct disjoint finite edges cannot exchange nearest-exit order without a
boundary intersection. This is the separate source-ray coverage argument.

Between consecutive roots, the finite incidence signs are fixed. Therefore
the validity of the current step cannot change inside such an open cell.
Identically zero equations describe persistent contacts; finite endpoint,
ordering and support-orientation boundaries still have their own equations.
They do not introduce an isolated change in the middle of a cell.

## 3. Selecting the next actual event

The paper-derived `discover_candidates()` continues to propose step/ray
events from cached `C/L` queries and visibility/support guards. Its result
bounds the conservative certificate search. For each earlier incidence,
`discover()` evaluates the current step's validity in the exact after-germ.
An invalid step queues a compound-repair certificate at that key. A tangent
proposal at the same key cannot suppress a repair. No static staircase is
constructed during this search.

If the old step remains valid, it cannot have a different open topology under
the conditions in Section 1. Irrelevant roots can therefore be skipped. Finite
vertex and hinge/edge contacts are also checked at the exact root so a contact
existing only at that angle is retained even when the two limiting topologies
agree. Primary-foot boundary keys belong to the separately queued ray batch;
the stale fixed-support formula is not evaluated there.

This is deliberately conservative. It removes completeness's dependency on
every exclusion in the faster discovery filters. It scans features of each
live step and checks proposals against boundary edges, so **the paper's
maintenance complexity is not established**. These costs are necessary to
the current argument until equivalent complete ordered queries replace them.

## 4. Closing a simultaneous changing range

An old fixed extremal vertex `v` can remain a patch boundary exactly when its
rectangle with `u` is still contained in the after-neighborhood. Necessity is
immediate. For sufficiency, every strictly southwest enlargement puts `v` in
the rectangle's interior, contradicting that it is a boundary vertex of a
simple polygon. `vertex_remains_extremal()` tests this using exact segment
clipping and the same inward-source condition as Section 1.

`close_changing_range()` expands a seeded before-range past every endpoint
that fails this test. Each expansion consumes an old neighboring step; it
must terminate at a surviving extremum or a first-exit foot. There is no
iteration budget. Requests are expanded **before** overlapping ranges are
merged, so one expansion can connect formerly independent requests.

With surviving extrema as anchors, monotonicity separates this subfrontier
from its unchanged prefix/suffix. `complete_boundary_patch()` includes every
boundary edge whose closed bounding box meets the union of the range's
before/after limiting boxes, including touches. An excluded edge has a strict
separation and cannot enter that infinitesimal patch. The patch envelope is
then constructed directly in the exact after-germ, accounting for all
simultaneous consequences within the range without ordering individual edits.
It must reproduce the supplied before-state and pass the after-state
validity certificate before commit.

Disjoint closed ranges can be committed independently: their shared or
intervening extrema have been certified to survive. Exact-event patches use
the closed first-exit rays, which can differ from both one-sided limits.
Their geometry is retained separately from the after-state generations.

## 5. Induction through the full rotation

Initialization constructs the correct right-limit chains. Suppose they are
correct at the current queue position. If a first change occurred earlier
than the next queue key, it would either be a primary ray event or a first
failure of an active step certificate. Sections 2--3 place either event no
later than that change, a contradiction. Section 4 and the checked local
proposals establish the correct after-state at the queued key.

Retired generations invalidate their old certificates. New steps and
surviving immediate neighbors receive new discoveries. A surviving remote
step's endpoint formulas, support and anchored region are unchanged; its
certificate has no dependency on the identities of distant steps. Ray-foot
dependents belong to the endpoint range and are refreshed there. Thus remote
certificates remain valid.

This repeats across both chains. The separate complete visible-pair stream
retains their horizontal alignments; `f(t)` is queried from the current
monotone opposite chain. Interval endpoints retain full closed geometry and
activation starts from the exact right limit. Processing every active
interval covers one directed full rotation. There are finitely many feature
choices and polynomial roots, and discoveries resume strictly after each
atomic batch, so the bounded rotation terminates.

## Tests that can refute the argument

- The autonomous suite independently partitions every queue gap at geometric
  critical roots and compares each open cell with an exact static frontier.
  It checks singleton contacts separately. A deliberately unapplied cubic
  event confirms that the audit can detect a missed transition.
- The changing-range test deliberately supplies undersized ranges and uses
  independent after snapshots to identify the surviving outer extrema, under
  reflection, rotation, scaling and translation. Closure must be minimal and
  idempotent, and must preserve the live before-state.
- Every reflex source in the polygon-family audit is run across all active
  intervals in a full turn. Both chains, ray contacts, exact-event patches,
  deactivation and completion are checked.
- `projectmir_moving_staircase_trace --full-turn` demonstrates the same
  lifecycle without a rectangle search or a static reconstruction oracle.

Passing these checks is evidence for the implementation of this argument;
it does not prove the C++ arithmetic or establish a global MIR optimum.

The trace distinguishes `completeness_checks` (candidate validity queries),
`completeness_repairs` (scheduled repair proposals, possibly superseded by an
earlier event), and its final count of committed repair witnesses.
`range_expanded_steps` counts absorption work, including repeated work by
overlapping requests. The historical `ray_validation_edges_tested` counter
now also includes validation of non-ray replacement proposals. These are
private diagnostic counters, not the public benchmark schema.

## Recorded validation

The final Release build on 24 October 2026 passed all 29 focused native
geometry/event/staircase suites. The full-rotation audit reported 17 polygons,
68 reflex sources, 79 active intervals, 567 batches, 2,916 open cells,
5,834 validity checks, 137 committed repair witnesses and 162 range-absorption
operations. Repair witnesses can coincide with other events already in a
batch; this is not a count of previously incorrect answers. The audit took
55.72 seconds and the focused run took 79.57 seconds on that machine.

The standalone nine-vertex `--full-turn` demonstration completed four reflex
sources, five active intervals and 44 batches, including seven committed
repair witnesses. Each interval used two initial frontier constructions.

A broader native run timed out in the unchanged public `projectmir_rectangles`
test and was stopped during the separate contact-pruning comparison suite.
It is not reported as a full-suite pass. The focused run above verified the
final staircase sources, and a Ninja dry run confirmed the build was current.
