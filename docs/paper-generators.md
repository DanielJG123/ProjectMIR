# Remaining paper-derived rectangle generators

The private maintained path now has B1/B2, a separate B3 procedure,
event-dependent C/D/E consumers, and the separate Section 7 F procedure.
The source is the supplied [journal article](Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf),
Sections 4.5–7, pp. 10–16. Public C++/Python dispatch still uses the existing
floating-point enumerator by default. The [combined maintained backend](candidate-coverage.md)
is now explicitly selectable in the same public APIs. It shares one topology
owner between B1/B2/C/D/E and retains separate B3/F procedures. The paper's
complexity bound and supported-input extensions remain separate work.

| Paper procedure | Implementation | Discovery / lifetime |
|---|---|---|
| B2, Section 4.5 | [`maintained_b2.hpp`](../cpp/src/maintained_b2.hpp), [`exact_b2_optimization.hpp`](../cpp/src/exact_b2_optimization.hpp) | Steps, `f(q)`, independent first-exit `g(q)` histories and source-foot edges; all reflected forms |
| B3, Section 4.6 | [`exact_b3.hpp`](../cpp/src/exact_b3.hpp) | Prescribed top-reflex/edge/right-reflex triplets, finite-edge midpoint and endpoint branches |
| C, Section 5.1 | [`MaintainedCdeSweep`](../cpp/src/maintained_cde.hpp) | Left-step changes, opposite source-foot changes, opposite root-step changes, and lower-tip/root-tip alignments; reflected BR/TL forms too |
| D, Section 5.2 | Same consumer | Both source-foot edges and the two endpoint-adjacent steps; bottom-tip and bottom-corner alternatives |
| E, Section 6 | Same consumer, `prepare_e_routes()` | Qualifying oblique pairs, lower-tip first-exit changes, and pre-discovered cross-source nested-ray events |
| F, Section 7 | [`paper_f.hpp`](../cpp/src/paper_f.hpp) | All-vertex horizontal/vertical alignment events and `delta(eta(u))=p` events; ray-derived edge triplets/quadruples |

The generators do not call the broad public contact-basis enumerator or the
static reference event catalogue. They reuse the maintained topology and
exact visibility, ray, polynomial and containment operations.

## C and D: why their families close

A C family retains its determining contacts, defining step generation and
opposite endpoint-step generation. Its birth is the start of that connected
history; a later recurrence of the same polygon features gets a new lifetime.

For each left oblique and the source right-foot edge, C1 has the top sc and
opposite BL/TR ccs. C2 adds that step's upper tip; C3 adds its lower tip or
the right root tip at the intersected step. Reflection supplies BR/TL ccs,
the right lateral tip and the left root tip. These reflected families cannot
be recovered merely by rotating a single side-contact's owner.

These dependencies cover Section 5.1's four cases. A source-foot edge change
visits all relevant obliques. A root-step change closes its dependent
families directly. The paper delegates some of these bulk emissions to
other source staircases; this implementation retains the direct owners,
at a conservative cost. Existing double-staircase alignment events change
which step contains the opposite root-tip height.

D's open families use only the steps incident to `eta_bar(u)` and
`lambda_bar(u)`. D1 adds their bottom corner contacts; D2 adds the applicable
bottom tip. The D2 extra BL/BR cc is a corner/edge incidence of its determined
coordinate curve, and is recorded as an additional realized contact.

An optimal free C1 corner outside the active oblique is owned by a clamped
tip/foot branch (C2/C3 or the adjacent type). Finite polygon-edge endpoint
branches are also evaluated. Full containment rejects an extended-edge
point obstructed by another anchored step. Closed-event candidates draw
their features from maintained steps and supplied closed patches, retaining
plateau contacts absent from both open histories.

## E: the relationship and the routed event

Let `(p,q)` be a left step and `(t,v)` a right step, with labels in `C_theta`.
Actual oblique endpoints are computed from their supporting edges and step
endpoints. A monotone merge identifies potential partners. The selector then
requires the paper's horizontal first-exit incidence:

- If `q_y <= t_y`, `eta_bar(t)` lies on the clipped left oblique.
- Otherwise, `lambda_bar(q)` lies on the clipped right oblique.

For vertex tips the exact first-exit index verifies the owner edge, as well
as finite oblique membership. For a source-foot endpoint, anchored staircase
containment supplies the horizontal connector. Overlapping height ranges
alone do not create an E family.

The selector's height tests compare clipped oblique ends across the two
chains. A clipped end is the projection of a step endpoint (a vertex or a
moving source foot) onto the oblique's edge, so its height moves while every
step, foot edge and first-exit edge stays the same. An earlier version
claimed that such a lifetime was bounded by the source-foot and step
histories; that was false. Testing uncovered a 10-vertex star polygon
where an E3 pair began to qualify between two scheduled events, so its
interior optimum was never evaluated, and the mirror image of the polygon
gave a larger answer.
`MaintainedCdeSweep::guard_crossings()` now schedules, as relationship
events, every root of a difference between a left-chain height and a
right-chain height (clipped oblique ends, tip heights and the source height)
within the current quadrant chart, plus the next quadrant cut. The C3
root-tip guards use the same heights and are covered by the same events.
Such a crossing changes no chain, foot edge or first-exit edge and supplies
no closed patch, so only the families that stop qualifying are certified
there (on their closed lifetimes, endpoints included); the closed-event pool
is not re-evaluated.

E1 retains the top sc and two bottom ccs. E2 adds either lateral tip. E3
adds the upper corner when its oblique is endpoint-adjacent. Family histories
close when either step, foot edge or qualifying incidence changes. A change
can happen while both steps remain live.

`prepare_e_routes()` precomputes the visibility-certified nested-ray
incidences required to schedule that last case. At recipient orientation
`theta`, the right event has
`eta_bar(delta_bar(v))=q`, equivalently
`lambda_bar(q)=delta_bar(v)` on the right edge. It is the event of source
`v` at `theta-pi/2`: in that producer frame the paper writes
`delta_bar(lambda_bar(v))=q`. The frame change matters; those two expressions
must not be interpreted in the same coordinate system.

The reflected event uses source `p` at `theta+pi/2`. The descriptors record
the producer, opposite tip, supporting edge and both directed angles.
They come from exact `L` incidence streams, with conservative preprocessing,
rather than a preliminary replay of every producer sweep. A recipient resolves
them against its live participant steps. The route is delivered with both
step IDs; irrelevant descriptors are harmless extra event times.
Pre-discovery and directed lap lifting include events whose producer lies
across the full-turn cut. Equal geometry/relationship keys use one consumer
transaction. At an earlier relationship key the chains are retained.

The journal's opening reference to `delta_bar(t)` conflicts with its worked
case, Figure 9(d), and Lemma 17, which use `v`. The implementation follows
the latter geometry, with the explicit frame transformation above.

## Shared area and BC evaluation

[`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp) solves only the
contact sets supplied by these generators. Rational-function elimination
produces the coordinate curve for four contacts or the fixed-angle area
extremum for three. It evaluates stationary orientations, closed lifetime
ends, and family-specific vertex/side and corner/edge incidences.

The incidence scan conservatively includes feasibility boundaries that
could otherwise be missed by rejecting an infeasible stationary rectangle.
It does not discover arbitrary additional determining sets. Finite-edge
endpoint branches, identically dependent rows and isolated consistency
equations are handled separately. Gaussian pivot roots are retained even
if a rational coordinate formula cancels the corresponding factor.
At a singular key the actual system is solved again exactly; rank-increasing
finite endpoint restrictions handle flat directions and parallel supports.

Every output passes finite contact checks and exact full rectangle
containment. `additional_contacts` records the BC witnesses, including
repeated side roles. `paper_candidate_types()` classifies the realized
contacts with strict reflex side incidences. Consequently an E3-owned
four-corner-plus-side BC remains available to D and F output filters.
An output type mask must filter the result **after** keeping these producer
dependencies; disabling E3 merely because only D/F was requested loses BCs.

Outputs are conservative candidates: a stationary minimum or dominated
endpoint branch can be retained. Finding the largest candidate is unaffected;
the subtype is its producer, not a proof that it is a strict isolated LMR.

## F: a separate procedure including convex polygons

`discover_paper_f()` uses every polygon vertex. At a vertex alignment it
queries `eta(u),lambda(v)` and the downward rays from those feet, obtaining
the two F1 triples and the F2 quadruple in Section 7. All directed quadrants
supply the vertical and cyclic variants. At a nested-ray event it obtains
the prescribed triplet from `eta(u),lambda(u),delta(p)`, and both fourth-edge
alternatives from `delta(lambda(u))` and `lambda(p)`.

Closed ray-prefix contacts include tangent vertices, source incidences and
both incident edges, so a closed ray continuing past a limiting exit does
not erase the limiting support. The implementation conservatively retains
the ray-derived alternatives instead of selecting only a single losing
pair/triplet. It does not enumerate all three/four-edge tuples.

The evaluator deduplicates discovered determining sets and solves their
whole-turn MC and finite-endpoint BC branches, as Section 7 prescribes.
It does not give F a staircase lifetime. E3 supplies F's additional-side
BCs; F1's remaining-corner BCs are F2. This dependency is required even for
a caller interested only in type F.

## Verification and remaining scope

`test_paper_generators.cpp` checks C1 finite clamping, a D2 extra-corner BC,
an E3 BC classified as D/F, all eight C/D/E subtype histories on a general
position polygon, a C root-tip alignment, and an E relation loss on two live
steps. The E fixture records producer `v`, recipient `u`, supporting edge,
the quarter-turn route across the cut, and exact area 36; its rotated/scaled
copy has area 144. F exercises both event families without reflex vertices,
an analytic convex optimum, parallel rank-two contacts and a rotated optimum.
See also [B2/B3 checks](maintained-b2-b3.md).

These tests challenge the discovery/lifetime argument; containment and
agreement with shared algebra do not independently certify a complex global
optimum. The [installed maintained A–F backend](candidate-coverage.md) now closes
the scoped G6 integration and candidate-coverage ledger. Maintained
hole support and broader input degeneracies remain scoped separately from
the canonical hole-free/general-position topology argument. Paper-optimal
event-map preprocessing, direct/bulk emission costs and query bounds are
not claimed. Exact number operations also have coefficient/root-separation
costs; the combined solver now uses fraction-free value determinants and exact
enclosure comparisons, but does not claim a bit-complexity bound.

Recorded validation: **33/33 focused native suites passed**, including the
existing exact geometry, event engine, maintained topology and B1 tests plus
the three new generator suites (152.81 seconds in the release build).
The installed public solver and Python suite were not changed or re-certified
by this private-generator work. All 416 checked local documentation links resolved.

To rerun just the new generator checks after configuring native tests:

```console
cmake --build cpp/build-release --target projectmir_test_maintained_b2 projectmir_test_exact_b3 projectmir_test_paper_generators
ctest --test-dir cpp/build-release --output-on-failure -R "projectmir_(maintained_b2|exact_b3|paper_generators)$" --timeout 600
```
