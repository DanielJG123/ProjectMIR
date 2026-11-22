# Verification and experimental methodology

The solver connects the maintained staircase consumers and the separate
A/B3/F procedures to one exact reduction. Its
[candidate-coverage ledger](candidate-coverage.md) states the supported scope,
breaking-configuration ownership and exceptional-branch argument. The
`maintained_solver` and `candidate_coverage` suites exercise this integration;
the Python `test_exact_solver.py` suite checks the public contract. Test
completion and performance must be reported separately from this design argument.

## Independent oracle

Agreement between code paths that share algebra is regression evidence, not
proof of optimality. [`tests/_oracle.py`](../tests/_oracle.py) is an
independent check that shares no code with the solver. For a centre inside a
hole-free polygon, an angle and an aspect ratio, the largest contained
rectangle's scale is exactly the minimum weighted-Chebyshev distance from the
centre to the edges, so every area it reports belongs to a genuinely contained
rectangle. Multistart Nelder--Mead search over (centre, angle, aspect), also
started from the solver's own answer, gives a lower bound on the optimum. A
value above the solver's area would prove the solver wrong; it also checks the
answer's local optimality.

`tests/test_correctness.py` applies the oracle to fixed concave polygons and
seeded random polygons. During development the same oracle was run on 90
random 5--7-vertex polygons and 33 rectilinear and lattice polygons; the
solver's area was never beaten and was matched to 8--12 significant digits.

The private moving-staircase milestone has a separate
[coverage argument](staircase-completeness.md) and native `--full-turn`
demonstration. Its tests compare both maintained chains against exact static
frontiers across every critical open cell, check singleton contacts, and
challenge range closure with deliberately undersized before-ranges. This is
topology verification; it does not certify the public MIR solver's optimum.

The private [maintained B1 integration](maintained-b1.md) has a separate
candidate-coverage argument. `projectmir_maintained_b1` challenges it with
analytic polygon optima, an obstructed stationary rectangle whose optimum
occurs at a finite-edge contact, relation lifetimes, re-rooted roles,
full-turn seams, exact event-only contacts and transformations. Its static
checks are state checks; the known optima come from independent area formulas.
The B1 argument alone does not establish A--F coverage or paper bounds.

[B2/B3](maintained-b2-b3.md) and the [remaining paper-derived generators](paper-generators.md)
have the `maintained_b2`, `exact_b3` and `paper_generators` native suites.
They check visibility-boundary maxima and reflected roles, separate B3 finite
branches, C/D/E lifetimes, cross-source E relation loss on live steps, shared
D/F BC ownership, and separate F events on convex and rotated known optima.
These component tests do not alone establish integrated coverage or the paper's
query bound.

For the maintained engine's design argument, use the
[specification's proof obligations and acceptance gates](staircase-specification.md#7-completeness-and-output-ownership)
and [subtype boundary-case ledger](staircase-cases.md#boundary-case-ledger-and-test-obligations).
Those gates and the current coverage ledger are distinct from the tests below.
Containment proves feasibility; candidate coverage needs the separate
paper-to-code argument, complemented by the independent oracle above.

The private [G1 workstream suites](event-engine.md) are `event_angle`,
`event_geometry`, `event_equations`, `event_engine`, `exact_staircase`,
`exact_event_catalogue`, `exact_topology_sweep`, `exact_b1_contacts`,
`exact_b1_optimization`, `exact_rectangle`, `algebraic_candidates`, and
`event_b1_contacts`. They test exact ordering,
first-exit geometry, certificate algebra, symbolic transactions, real-polygon
one-sided double-staircase changes, B1 structural contact lifetimes and MC
angles, and rational/quadratic-algebraic containment. The algebraic suite
certifies a constructed B1 maximum with area `7+5*sqrt(2)` from actual staircase
lifetimes, and an internal hole-induced breaking configuration of area
`4028/289`. They do **not** yet prove complete event or determining-set discovery.
The `event_b1_contacts` suite adds a 12-vertex isolated alignment whose area-24
contact family exists only at the event, and rational/algebraic snapshot checks.
The `moving_staircase_state` suite checks local edit counts, logarithmic AVL
search, preserved handles, simultaneous double-chain updates, and bounded live
certificate storage on large synthetic chains. `interior_step_events` checks
actual polygon merge/split/oblique transitions, incident oblique creation and
collapse, convex extremal vertices, hole boundaries, reflection-dual transitions,
scale/translation/rotation invariance and an irrational hinge/edge crossing.
One-sided signs distinguish double roots, persistent equalities and nearby
distinct incidences. Simultaneous vertical merge runs are checked against
hand-derived endpoints and independent static after-frontiers, including both
chains at one global angle, adjacent runs sharing an endpoint, and a hole.
Top/bottom merge witnesses, permutations and duplicates produce identical rewrites
and generation IDs. Reflected fixtures test simultaneous horizontal entries,
including both chains, adjacent steps and holes. A 1,024-step merge and a
1,023-entry split check linear support-test counts even with repeated witnesses;
split-entry ordering is checked against a logarithmic sorting bound. A vertex
aligned with the lower endpoint but hidden behind an oblique is rejected, and
a corrected split bundle can be retried. Invalid or unsupported mixed batches stay
queued and leave both chains unchanged. Collinear entries separated by one
floating-point spacing remain distinct, including after cyclic ring reindexing.
Split witnesses must include every visible entry; the local handler cannot
discover missing vertices. The static oracle is test-only in that
local path. These tests establish the supported edits, not complete event discovery.
The `endpoint_step_events` suite checks one-step support changes while a ray
foot stays strictly inside a fixed shell/hole edge. It covers the two directed
chains, reflected endpoint roles, transformed coordinates, dependency-local
invalidation and invalid-witness retry. It also checks oblique support distinct
from the foot support, including a collinear but too-distant hole edge that
must fail finite incidence. The `endpoint_split_events` suite checks horizontal
entry on `(L,b)`, both resulting supports, unchanged neighboring handles and
compound-corner rejection, for hinge and oblique before-steps. First-exit ownership remains a caller
precondition; finite line intersection alone is not a visibility certificate.
The equation suite independently checks moving-foot/vertex coordinate
differences in all quadrants, including irrational roots, tangencies,
persistent equality, common numerator/denominator zeros and near-cut roots.
The `endpoint_geometry` suite checks exact one-sided cubic signs and homogeneous
moving-foot intersections. It also checks the non-persistence identity for
one-foot hinge equations across both foot roles, all charts and every edge
pair in its fixture. `endpoint_vertex_events` compares local entry/loss
rewrites with exact static before/after frontiers and explicit expected supports,
including shell/hole foot edges, reflection-dual events, both chains,
rotated/scaled/translated inputs and an irrational moving-foot incidence.
It checks that only one or two old steps are touched, unaffected handles and
certificates survive, and invalid witnesses remain retryable. Hidden aligned
vertices are rejected in both endpoint roles; a coincident support alignment
is left pending for a compound planner.
The `endpoint_event_index` suite discovers exact candidates from polygon
geometry, then connects isolated witnesses to the maintained local updater.
It checks shell/hole supports, both feet/chains, an irrational event, sorted
equal-angle batches, double-root touches, directed-turn reuse and logarithmic
query comparison counts. Hidden secondary-ray vertices are filtered during
preprocessing; nested rays whose anchored rectangles enclose holes remain in
`L` and are rejected by the sweep's separate rectangle guard. Boundary-foot,
parallel-support and alternating tangent-hole fixtures check actual closed
first-exit semantics. An independent rational world-circle audit checks
finite-root coverage against exact nested ray shooting for both feet, shell
and hole supports. Segment tests cover boundary overlap, irrational endpoints,
zero-length contacts and exits followed by re-entry. A source-ray tangent-hole fixture retains a
flagged at-root-visible candidate, demonstrating why this is not yet a
one-sided ownership certificate. Complete visibility/event discovery still
requires the combined event-map guards and remaining range-closure argument.
The `source_ray_events` suite independently constructs every directed
source-to-vertex alignment and checks each resulting open cell against exact
closed-domain ray shooting. It checks both one-sided ownership states and all
event-time contacts, including convex/reflex/flat sources, hole boundaries,
tangencies, boundary overlaps, hidden vertices, immediate exits with later
re-entry, near-coincident keys and right-chain/periodic queries. The endpoint
tangent-hole regression now rejects fixed support using the actual before/after
ray owners, not merely a diagnostic flag. Its coverage argument concerns the
source ray stream only, not complete staircase or rectangle discovery.
The `exact_visibility` suite checks exact areas and occlusion-window endpoints,
hole/flat/reflex sources, rational and quadratic point queries and event-only
needle tails. An alternating-hole fixture is visible exactly on one ray but
hidden at offsets of `2^-200` on either side. Work counters check logarithmic
lookups with at most one edge intersection; independent first-exit probes and
hand-derived regions supplement the shared source-ray partition.
The `common_visibility` suite checks the diameter-disk distinction, irrational
clipped endpoints, isolated disk tangencies, interior occlusion windows and
zero-width common visibility. Exact first-exit queries audit rational points
along every input boundary piece, including hole/needle fixtures; swapping
the sources must preserve the result. Algebraic endpoints are checked against
both visibility regions and the disk. Event-index tests check grouped keys,
strict/inclusive lookup, directed laps and analytically known circle contacts.
The maintained sweep's existing independent critical-root partition now tests
the cached fixed-step queries as part of each complete source-active interval.
The `autonomous_staircase_sweep` suite connects discoveries to local updates and
replacement certificates on both chains. Its extended nine-vertex trace checks eight
analytic event times, preserved untouched handles and fresh generations,
transformed inputs and exact-cell audits, including the previously unsupported
non-foot-edge oblique alignment at `t=1/4`. Separate automatic horizontal-split
fixtures verify discovery and rescheduling of both children. A simultaneous
hinge/vertex contact at a quadrant cut (also tested as the requested end) now
creates the analytically specified tip and both adjacent obliques in one local
rewrite; strict tip-entry tests alone would miss it. Exact event-key
checks cover repeated, shared, close and cubic roots. A hand-derived cubic
hinge incidence is automatically discovered, processed and rescheduled, with
both support appearance/disappearance under reflection and transformed inputs.
Only the changed step is replaced; the other chain and untouched handles
survive. The older quadratic audit catalogue is not a completeness oracle for
cubic moving-foot hinge contacts; the new unfiltered root-partition audit
includes these equations and verifies detection of a deliberately unadvanced
cubic transition. See the [integration scope](event-engine.md#bounded-autonomous-double-chain-integration).
The extended interval is also run in reverse under reflection, exercising an
ordinary last-tip loss into `(L,D)` and the subsequent outward down-ray jump.
Separate fixtures check both secondary-ray entry roles, support preservation in
a terminal merge, and a two-foot edge contact with independently derived equation
`1199t^2-2637t+10=0`. Source lifecycle tests traverse entire tangent intervals,
including their exact activation/deactivation cuts, through rotated/scaled
inputs. A regression has positive axis rays but an excluded wedge between them;
the source must be rejected there. Open-chain initialization counts remain two per
active interval. Full closed geometry at the start and finish is counted separately
(four boundary constructions total); internal closed patches cover only affected
ranges. An analytic simultaneous tangent-ray regression admits a rectangle at
the event which is excluded by both neighboring open limits. Exact ray feet,
aligned vertex contacts, cubic event geometry and interval endpoint frontiers
are checked against closed-domain constructions.
Autonomous compound tests also exercise simultaneous merge
and split runs, overlapping merge/split certificates, and aligned support
collapse exposing a vertex and its other incident edge. Reflections reverse
time and exchange chain roles; rational rotations move events away from chart
cuts. Local work counters, exact before/after topology and explicit support
identities check the affected range. Invalid range plans leave generations,
addresses and queued certificates unchanged. These checks do not establish
coverage of all interacting events. The
compound patch and snapshot checks share a frontier primitive, so the
hand-derived support identities remain essential independent evidence.
The autonomous suite additionally sweeps every reflex source's active intervals
in 17 polygons: the original concave polygon, star and orthogonal corridor;
three simultaneous-event fixtures; a spiral and two sheared variants;
and eight reproducible integer-coordinate radial polygons (8 or 12 vertices,
fixed seed `20261022`). Every queued gap is independently partitioned at
vertex orderings, endpoint contacts, hinge/edge roots (including cubics),
support poles, ray moments and chart cuts. Both chains are checked against
exact static geometry in **every resulting open cell**, not just at one
sample between queued events. The executable reports source, interval, batch
and cell counts. See the [audit contract and limitations](event-engine.md#checking-gaps-between-scheduled-events).
Earlier all-source tests found two now-fixed discovery errors: the foot support's
own hinge/endpoint equality and an entry hidden by an overly strict filter on
an oblique collapsing elsewhere at the same key. Separate regressions specify
their exact angles and after-state vertices/supports explicitly. Critical angles
inside queued gaps are additionally checked for unreported finite vertex/hinge
contacts and horizontal alignments of opposite live extremal vertices.

A separate nine-vertex fixture tests a double staircase event with unchanged
single-chain topologies. `f(t)` changes at the analytic horizontal alignment
of `(0,3)` and `(10,3)`; exact one-sided queries select the proper opposite
step in logarithmic tree visits. Both chains keep their step IDs, no generations
are allocated, and their scheduled geometric certificates remain valid. Quarter
rotations place this regression at other directed chart cuts. The native
`--alignment` trace exposes the same transition.
Additional cases verify an alignment at an open/closed interval endpoint,
a pair whose tip retires in the same atomic batch, and a convex endpoint between
two oblique frontier links. The latter still changes the opposite step, but
the query explicitly reports that its upper endpoint is not a reflex side contact.

Thirty-eight ray-batch parameter combinations cover two simultaneous continuous
handoffs, two discontinuous jumps, and multiple visible aligned witnesses,
with time reversal and quarter rotations. They check atomic completion, both
chains' after topology, unchanged initialization counts, and boundary-query
work. The fast ray proposal is also checked by an independent geometric
predicate: exact germ clipping rejects polygon edges entering the proposed
step's anchored region. A deliberately omitted tip/edge fails this check,
while the analytically correct two-step proposal passes. Full discovery
coverage and closed-event rectangle witnesses still require a separate audit.
The `ray_step_events` suite checks an isolated down-ray jump replacing three
steps by one, including a truncated oblique and an event witness that must
not be inserted as an after-state tip. Exact before/after snapshots and explicit
support/vertex identities check the geometry; work counters, stable addresses
and live certificates check locality. Unsupported mixed-height changes remain
queued, and invalid witnesses can be corrected and retried.
The `continuous_ray_events` suite instead covers the incident-edge handoff
category: 192 parameter combinations exercise both feet and chain frames,
optional tip deletion/insertion, retained obliques, both-foot ranges, rotations
and binary scaling. It asserts exact support identities, constant-size local
rewrites, no helper construction, unchanged neighbors and retryable rejection
of invalid/multiple witnesses. Full snapshots are comparison evidence, not
an independent completeness proof. Autonomous handoff tests verify that changed
foot ownership also replaces the event certificate, even if endpoint topology
is unchanged. The [coverage ledger](staircase-specification.md#g1-coverage-ledger-review-baseline-18-october-2026)
keeps unimplemented ray/lifecycle cases separate from this tested category.
The `left_ray_step_events` suite checks the complementary expansion: replace
one first step by three and retain the suffix's identities and certificates.
It checks the oblique bridge that must extend beyond the helper's downward
foot, reflected before/after tip/support identities, both chain roles and
transformed polygons. An analytic narrow-strip regression shows that literal
after-state `S(q)` loses a valid main-frontier vertex; the projected helper
retains it. A hole variant blocks that vertex and produces hole contacts.
`event_germ` tests exact one-sided rational-function
arithmetic, irrational roots, repeated zeros, poles, removable factors,
context mismatches and field/order identities. These are local transition
and arithmetic tests, not an end-to-end optimality proof. Full main snapshots
and the helper share the generic frontier builder; their agreement checks
the splice, not an independently implemented frontier algorithm. Explicit
expected tip/support identities and analytic strip inequalities supplement
that comparison.
The `ray_tip_events` suite adds descending-support tip entry/removal and
horizontal/vertical limiting supports. Exact second-order step dimensions
remain nonzero; explicit tip/support sequences supplement the snapshot checks.
`two_foot_ray_events` covers whole-range rewrites, stable opposite supports on
shells and holes, and checks the extra opposite-ray ownership work. A polygon
with two simultaneous notch contacts verifies explicit rejection and an
unchanged pending queue/state in both reflected foot roles. Two-foot support geometry uses exact rational functions
rather than forcing both feet into the one-foot cubic predicate bound.
These are rejection contracts of the isolated kernels; the autonomous
compound range planner now completes the corresponding two-ray examples.
Run this focused workstream with
`ctest --test-dir cpp/build-release --output-on-failure -R "projectmir_(event_|exact_|algebraic_candidates|moving_staircase_state|interior_step_events|endpoint_|source_ray_events|ray_step_events|left_ray_step_events|continuous_ray_events|ray_tip_events|two_foot_ray_events|autonomous_staircase_sweep)"`.

ProjectMIR uses constructed geometric oracles and invariants rather than code
coverage as its primary correctness evidence. Run all Python and native tests
from the repository root with:

```console
python -m pytest
cmake --build cpp/build
ctest --test-dir cpp/build --output-on-failure
```

The correctness suite includes:

- exact areas for squares, rectangles, a right triangle and a tilted
  integer square, compared with `==`, not a tolerance;
- arbitrarily rotated scalene triangles with a half-area upper bound and
  ellipse-contained polygons with an attainable parallelogram area bound;
- the independent oracle on fixed and seeded random concave polygons;
- containment, area, contact-witness, and candidate-deduplication invariants,
  including equality of the shared search with the union of isolated ones;
- invariance under rotation, translation and uniform scaling, winding changes,
  redundant input points, and large coordinate offsets;
- rejection (not approximation) of holes and of three collinear vertices, and
  migration errors for removed options;
- deep, narrow notches that must not be ignored based on their area, and
  topology preservation under scaling down to `1e-9`;
- exact arithmetic: algebraic numbers in quadratic and higher-degree fields,
  root isolation, and cross-field comparison;
- every staircase event kind, full directed sweeps and simultaneous event
  batches compared with independent static reconstructions; and
- strict native topology validation, including self-touching rings, with
  valid one-ULP gaps as counterexamples to tolerance-based rejection.

Tests allow only output-rounding slack when checking containment of the
returned double-precision rectangle.

## Search profiling

`profile_combined_rectangle_search(polygon)` measures one shared inspection.
Its total `SearchStatistics` reports vertex counts, staircase events,
candidate tests, contact-signature evaluations, and candidate totals. Per-type
summaries contain matching/unique candidate counts and largest areas, with
shared work/time fields set to zero.

`profile_rectangle_search(polygon)` instead runs each enabled class
independently for controlled comparisons. Its results include the repeated
work; do not add these counters or timings as an estimate of combined cost.
Inspection evaluates every candidate; the maximum-only call skips candidates
that cannot beat a rectangle already proven contained. Time that API directly
when measuring end-to-end runtime. Counter values are deterministic for fixed
geometry; wall time is not.

## Reproducing experiments

The scripts in [`benchmarks/`](../benchmarks/README.md) generate deterministic
convex, radial-concave and random concave families at increasing sizes. They
write tidy CSV, a JSON provenance sidecar, and SVG plots. A standard run is:

```console
python -m benchmarks.run_benchmarks --output benchmarks/results/benchmark.csv
python -m benchmarks.plot_benchmarks benchmarks/results/benchmark.csv
```

Schema version 5 records a maximum-only row, a combined-inspection row, and
six isolated-type rows per case/repeat. The total-work plot uses shared
counters; the type plots describe isolated experiments.

Publish the JSON sidecar with any reported data, use repeated runs and median
timings, and prefer work counters when comparing machines. These experiments
measure this implementation; they do not establish the theoretical asymptotic
bound from the paper.
