# Maintained A–F coverage and reduction

This is the acceptance ledger for the **hole-free, general-position** maintained
backend. The source is the supplied [2021 journal article](Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf),
Sections 2–7. Its overall breaking-configuration diagram is **Figure 2, page 5**.
The earlier manuscript calls that diagram Figure 10; journal Figure 10 concerns
the separate F procedure. These references must not be interchanged.

This is the library's only solver; every public answer, inspection, per-type
and profiling function uses it. Input outside its scope raises an error.

## Contract and complete execution path

Input is a bounded simple polygon with no holes; collinear vertices are
accepted. Native validation remains mandatory for this backend,
including when `validate=false` is supplied. Normalization removes repeated
closure, consecutive duplicate vertices and redundant collinear intermediate
vertices, and chooses counterclockwise winding. The exact arithmetic represents
the supplied binary floating-point coordinates, not idealized decimal values.

[`maintained_solver.hpp`](../cpp/src/maintained_solver.hpp) runs:

1. Exact Type-A squares from pairs of convex vertices (journal Lemmas 4–5).
2. One [`MaintainedFamiliesSweep`](../cpp/src/maintained_families.hpp) for each
   reflex source and source-active interval. The same topology instance supplies
   B1, B2 and C/D/E consumers. Their private standalone drivers remain test paths.
3. The separate B3 reflex/edge/reflex procedure, Section 4.6.
4. The separate F vertex-pair and nested-ray procedures, Section 7, including
   polygons with no reflex vertices.
5. Exact realized-contact classification, requested-type filtering, area ranking
   and per-type geometric deduplication. Only final public output uses doubles.

F evaluates each discovered contact family over a closed full turn. Cyclic
corner relabellings therefore differ only by a quarter-turn shift of the axes;
one canonical representative suffices for their extrema. This quotient is
**not** applied to maintained subintervals, whose directed roles and lifetimes
must remain distinct. The cyclic-role regression checks all four representatives
across a non-axis-aligned full-turn cut.

Closed ray alternatives assigning opposite rectangle corners to the same
finite polygon edge are rejected before F evaluation. That edge would contain
the rectangle's diagonal, placing polygon boundary in the interior of a
positive rectangle. This is a geometric impossibility, not a numerical or
heuristic filter. Raw discovery records are retained for inspection.

At an ordinary topology key all consumers prepare their outgoing candidates
inside the same pre-commit callback. If an evaluator throws, no consumer has
published its replacement history and no geometric rewrite is committed.
B2 visibility and E relationship keys are merged with the topology queue.
An earlier external key advances only the consumers due there; B1's histories
remain intact. Equal keys enter one topology transaction. Terminal cuts flush
every consumer before the active interval finishes. Allocation failure during
publication has the ordinary container exception limitations; this is not a
durable transaction system.

The [topology argument](staircase-completeness.md) establishes the geometric
premise; [B1](maintained-b1.md), [B2/B3](maintained-b2-b3.md) and
[C/D/E/F](paper-generators.md) establish discovery and lifetime ownership.
This ledger completes the branch/BC and output-reduction obligations. It is a
mathematical implementation argument supported by tests, not formal verification
of the arithmetic or an independent oracle for an arbitrary polygon's optimum.

## Inventory of the journal's 27 illustrated BCs

The diagrams were inspected directly. In each row below the extra contact is
the bold addition to the gray subtype, read left to right. `T,R,B,L` denote
sides; `TL,TR,BR,BL` denote corners. “Second” means a different vertex on the
same side, not a replacement of the original witness.

For a side contact `S(w)`, the equation is the side coordinate minus the
corresponding coordinate of vertex `w`. For `CC(e)`, it is the line determinant
of corner `C` and finite supporting edge `e`. Both equations are included in
the supplied family's exact feasibility-incidence roots. Finite membership and
whole-rectangle containment are checked at the root. The equations may share a
root with other contacts; exact equality does not discard any witnesses.

| Journal panel | Extra contact | Candidate owner / exact evaluator |
|---|---|---|
| B1-1 | Second T side contact | B1 closed lifetime / `b1_feasibility_boundaries` |
| B1-2 | TR corner contact | Same |
| B2-1 | Second B side contact | B2 history / `rectangle_curve_critical_angles` |
| B2-2 | Second R side contact | Same |
| B2-3 | BR corner contact | Same |
| B2-4 | Second T side contact | Same |
| B2-5 | TR corner contact | Same |
| B3-1 | Second T side contact | Separate B3 curve and common-visibility boundary |
| B3-2 | Second R side contact | Same |
| B3-3 | TR corner contact | Same |
| C1-1 | Second T side contact | C1 history / `certify_paper_family` |
| C2-1 | Second T side contact | C2 history / same evaluator |
| C2-2 | TL corner contact | Same |
| C3-1 | Second B side contact | C3 history / same evaluator |
| D1-1 | Second T side contact | D1 history / same evaluator |
| D2-1 | Second T side contact | D2 history / same evaluator |
| D2-2 | Second B side contact | Same |
| D2-3 | BL corner contact | Same; retains the original bottom contact |
| E1-1 | Second T side contact | Paired E1 history / same evaluator |
| E2-1 | Second T side contact | Paired E2 history / same evaluator |
| E2-2 | Second L side contact | Same |
| E2-3 | TL corner contact | Same |
| E2-4 | TR corner contact | Same |
| E2-5 | R side contact | Same |
| E3-1 | Second T side contact | Paired E3 history / same evaluator |
| E3-2 | R side contact | Same; also a boundary of F1 |
| E3-3 | TR corner contact | Same; D1/F2 shared BC, including F2's extra side |

This is an inventory of canonical extra-contact **patterns**, not 27 distinct
polygons or a claim that one plotted example establishes each family. Their
coverage follows from the explicit incidence equations for every polygon
vertex/edge on each supplied curve, together with its maintained lifetime.
Named regression witnesses below challenge the mechanisms and shared ownership.

The figure omits duplicate patterns already covered under another subtype:

- F1 gains a side contact: D1 or E3 owns it (journal Lemma 19 and Figure 2 caption).
- F1 gains its fourth corner: F2 owns it.
- F2 gains a side contact: E3 owns it.
- Corner contacts reaching finite edge endpoints: B3 and F explicitly include
  endpoint branches; the shared evaluator includes finite endpoint restrictions
  and singular-key solutions. Closed ray-prefix alternatives preserve limiting
  supporting edges when the exact ray continues through a tangency.

For these reasons every requested B–F output currently retains **all** B–F
producers. A D-only or F-only request does not disable E3. The exact sink filters
realized contact labels, never the name of the producer. Additional contacts are
kept, including repeated side roles. Conservative candidates need not themselves
be strict isolated local maxima; retaining them does not enlarge the optimum
because all emitted rectangles satisfy their contacts and exact containment.

## Constrained, flat and singular families

For a regular four-contact determining set, elimination supplies `L,R,B,T` as
rational functions of the chart variable. The maintained B/C/D/E evaluators
isolate area extrema and every feasibility incidence exactly, with lifetime
endpoints and chart cuts included.
Between roots, finite contact/containment signs cannot change: a first polygon
boundary incursion into a rectangle crosses a vertex/side, corner/edge or aligned
edge incidence. Thus each feasible curve component contributes a stationary
point or a closed endpoint. Persistent equalities do not erase finite incidence
boundaries; a constant-area component has a feasible closure representative.

The separate F evaluator follows journal Lemmas 19--21: regular area extrema,
finite-corner endpoint branches, chart cuts and singular keys. It does not
repeat all polygon-incidence roots for a regular F curve: additional side
contacts are owned by D/E, and F1's additional corner is owned by F2, as listed
above. This is why the combined solver must retain all B--F producers even for
an F-only request. Exceptional affine completion below still scans all incidence
boundaries, including in F. The conservative full-boundary evaluator remains
available as the default of `certify_paper_family` for reference tests.
For regular F2, the four contacts already determine the rectangle at each
orientation: finite-endpoint BCs are isolated explicitly from both endpoint
coordinate equations, rather than relying on F1's free-corner endpoint branches.
The rotated area-1440 regression checks such a BC at `tan(theta)=1/2`, strictly
inside a lifetime and away from a chart cut.

A three-contact family has a free coordinate at fixed orientation. Its area is
a quadratic in that coordinate. The regular concave maximum and finite endpoint
branches are evaluated. If the maximizer leaves an **active oblique**, its
clamped owner must be retained: C1's upper/lower tip gives C2/C3; an opposite
root-tip lower bound also gives C3. A source-foot clamp gives an additional corner
or turns the source side contact into a corner, retained by the D/F procedures.
For E1, upper lateral tips give E2, adjacent source feet give E3, and lower-tip
clamps give the rotated D2 family. B3's extra lateral/bottom constraints are
B2/E families. The explicit reflected consumers and all-source rotation retain
these owners. The C active-oblique regression checks a clamp strictly inside
the polygon edge, so a finite-edge-only calculation cannot pass it accidentally.

The previous evaluator silently skipped persistent rank below three and
linear/flat free area functions. It now closes these **supplied** exceptional
families by exact boundary restriction:

- At fixed orientation the feasible set in `(L,R,B,T)` is bounded. Its finite
  boundary hyperplanes are vertex/side and corner/support-line incidences.
- With at least two free dimensions, an interior positive area maximum either
  has a translation direction preserving width/height, or admits a width/height
  increase. Following an area-preserving direction reaches a finite boundary.
- A one-dimensional linear/flat objective reaches a boundary; a concave optimum
  obstructed by the polygon is clipped by a boundary. Zero-width/height limits
  cannot own a positive maximum.
- Restricting to an independent boundary raises rank. Recursion therefore stops
  at rank four, without a numerical iteration limit. Exceptional interval
  branches include both their regular extrema and further incidence boundaries.

This adds constraints only to an already discovered family; it does not replace
the paper's discovery with arbitrary contact-basis enumeration. It is deliberately
slower for exceptional configurations. All results still realize the original
finite contacts and pass exact containment.

Gaussian pivot roots, consistency roots and coordinate poles are retained.
At each singular key the actual equations are solved afresh with the same
finite-boundary closure; cancellation of a rational formula cannot erase the
key. Parallel supporting edges and simultaneous event orientations can occur
even when no three input vertices are collinear, so this is necessary within
the accepted scope, not merely an optional degeneracy extension.

## Directed roles, re-rooting and the seam

Corner indices are `BL,BR,TR,TL = 0,1,2,3`, side indices `B,R,T,L = 0,1,2,3`.
Rotating the coordinate axes by `k*pi/2` maps either role `i` to `(i-k) mod 4`.
Reflection in the vertical axis maps corners by `[1,0,3,2]` and sides by
`[0,3,2,1]`; winding reversal also maps vertex `i` to `n-1-i` and edge `i` to
`(n-2-i) mod n`. The reflected B2/C consumers explicitly implement the handed
cases; B1 retains both bottom-on-left and bottom-on-right ownership. B3 visits
ordered adjacent reflex pairs over all four charts. F visits all vertices over
all four charts. No type mask removes a source or a boundary owner.

The implementation directly closes opposite-chain dependent families instead
of suppressing them using the paper's re-rooting optimization. That overgenerates
but does not require a missing delegated emission. E's routed event records its
producer angle `theta-pi/2` (or the reflected `theta+pi/2`) separately from the
recipient angle. Directed lap lifting includes routes crossing the turn cut.
Each artificial seam closes old histories and begins new ones with both closed
endpoints evaluated. Zero-duration contacts use maintained/closed-event geometry.

## Exact reduction and public boundary

Type A constructs rational square corners before containment; it no longer
depends on floating-point square construction in this backend. All accepted
candidates are classified from actual exact corner/edge and strict reflex-side
contacts. A square with opposite convex-vertex contacts can receive label A.

Areas from different algebraic keys are compared exactly. Disjoint rational
enclosures are an inexpensive sufficient comparison; overlap falls through to
exact value-polynomial comparison. Fraction-free determinant elimination and
cached value roots avoid factorial expansion. Equal maxima use A–F order.
Inspection deduplicates by exact cyclic world-corner coordinates per type, not
tolerance buckets. Maximum and inspection therefore use the same candidates
and preserve their largest area before any conversion.

Public geometry/area remain doubles. Final root refinement brackets conversion
within adjacent representable doubles; this rounding is not an inward-containment
certificate. Unrepresentable area/coordinates raise rather than return infinity
or a zero-area rectangle. `relative_tolerance` never changes maintained event
ordering, contact classification or candidate ranking.

## Evidence and remaining scope

- `test_maintained_solver.cpp`: shared topology identity and candidate-equivalence
  against standalone consumers across a seam; exact rotated Type-A square;
  analytic triangle optimum; public max/inspection/type/profile dispatch;
  a concave all-source A–F run retaining the analytic B1 maximum; F-only dependency
  closure; mandatory input rejection and empty type selection.
- `test_candidate_coverage.cpp`: a rank-three linear and rank-two family whose
  maximum is clipped by a non-determining reflex vertex, C1's second-top BC under
  all eight dihedral role maps, E3/D/F realized labels, and higher-degree exact
  ranking/ties, cyclic full-turn F roles and F2's regular finite-endpoint BC.
- Existing maintained B1/B2/B3 and C/D/E/F suites challenge event-only contacts,
  visibility-limited maxima, finite-edge and active-oblique clamps, root-step
  changes, live-pair E losses, cross-source routes, parallel F systems and convex
  F discovery. The topology suite independently checks cells between queue keys.

These tests challenge the argument; none is promoted into a general optimum
oracle. Holes, the maximum-perimeter problem,
paper-optimal preprocessing/maintenance bounds and changing the compatibility
default are outside this milestone. The retained histories and extra incidence
work also mean this implementation does not claim the paper's space bound.
