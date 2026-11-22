# Private B2 and B3 generators

These implement the two different procedures in Sections 4.5 and 4.6 of the
[2021 journal article](Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf),
pp. 10–11. They do not change public dispatch or establish
the paper's running-time bound. The maintained topology's canonical,
hole-free input contract still applies to B2.

## B2: determining-set histories

[`MaintainedB2Sweep`](../cpp/src/maintained_b2.hpp) has three producers:

| Producer | Determining set | Lifetime ends when |
|---|---|---|
| Left oblique | `top:u, BL:e, bottom:q, right:f(q)` | Defining left step or opposite-tip relation changes |
| Right step | `top:u, BL:g(q), bottom:q, right:v` | Right step `(q,v)` or first-exit edge `g(q)` changes |
| Top-right corner | `top:u, left:p, bottom:q, TR:e` | Left step `(p,q)` or source right-foot edge changes |

The history of `g(q)` belongs to the live right tip, not to a left staircase
edge. It can survive a step change, and its edge need not be an oblique of
the left chain. This resolves the implementation interpretation of Q2:
the right-step family's interval is the intersection of its step and
visibility-edge lifetimes, not a nonexistent left-edge membership interval.

`SourceRayIndex` supplies all first-exit ownership changes and exact tangent
contacts. The consumer merges its next live-tip ray key with the next
maintained staircase key. A strictly earlier visibility key does **not**
advance or reconstruct the topology; an equal key is processed in the same
consumer transaction as the topology batch. Inactive ray histories are also
watched, so later activation cannot be missed.

Before a topology commit, outgoing families are evaluated over their closed
lifetimes. New histories/results are published after a successful commit.
Closed-event evaluation uses maintained tips, closed patch supports, and
the **at-event** ray's incident edges, not just limiting ray owners.

`maintained_b2_candidates()` visits every source's active intervals over a
directed full turn. It handles opposite-chain changes directly, instead of
suppressing the paper's re-rooted duplicates. Lifetimes crossing the chosen
cut are split into closed pieces. Neither duplication nor such splitting
removes stationary or endpoint candidates.

## B2: visibility-boundary candidates and exact algebra

[`exact_b2_optimization.hpp`](../cpp/src/exact_b2_optimization.hpp) reconstructs
the BL form using `T=u_y, B=q_y, R=v_x` and the finite intersection of edge
`e` with `y=B`. The TR form uses `L=p_x` and `e` intersected with `y=T`.
Coordinates use the existing unnormalized rational rotation chart.

The area is rational in `t=tan(theta)`. Its derivative can have degree four,
so `AlgebraicRoot` now permits the existing exact Sturm isolator to process
higher-degree rectangle equations as well as cubic staircase certificates.
No floating roots are converted into purportedly exact keys. Small-degree
value-polynomial comparison supports exact quartic candidate ranking too;
the determinant implementation is not efficient for large degrees.

The journal searches `C(q,v)` for feasible orientations nearest each MC.
This implementation conservatively evaluates **all** relevant boundary
pieces of `C(q,v)` within the lifetime. It intersects the moving orthogonal
corner with each piece and verifies membership in the closed, disk-clipped
common-visibility boundary. For TR, the `theta+pi` contact relabelling uses
`C(old top, old left)`. Visibility flags retain that witness.

In addition, family-local vertex/side and corner/edge equations partition
possible losses of containment, finite contacts and positive dimensions.
These do not enumerate new determining sets. Each retained orientation is
reconstructed and checked with exact rectangle containment. At a horizontal
corner-support edge, finite endpoints and incidence coordinates are tried
instead of dividing by zero. They are candidate possibilities, not assertions
that every returned rectangle is a strict local maximum of subtype B2.

The coverage reason is a first-change argument: a regular family's support
relations persist until a defining step, `f`, `g`, source-foot or activation
change. On a rational coordinate branch, a feasible maximum occurs at an
area stationary key, a lifetime endpoint or a geometric feasibility boundary.
All three are evaluated. This supplements, rather than substitutes for,
the maintained topology's separate coverage argument. Broader degenerate
input coverage remains outside the maintained contract. The complete Figure 2
ownership inventory and opt-in integration are recorded in the
[candidate-coverage ledger](candidate-coverage.md).

## B3: separate finite-edge procedure

[`visit_exact_b3_candidates()`](../cpp/src/exact_b3.hpp) enumerates exactly
the prescribed `(top reflex u, polygon edge e, right reflex v)` triplets.
It does not create or invoke a double staircase and does not assign a B1-like
historical interval to a triplet.

At a fixed orientation, the BL corner is the midpoint of the two intercepts
of the supporting line with the horizontal line through `u` and vertical
line through `v`. For a descending support this is the concave quadratic's
maximum. The finite-edge procedure evaluates this interior branch and both
endpoint branches, including each branch's orientation extrema and incidence
boundaries. Endpoint branches are retained conservatively even where the
interior branch dominates. Horizontal/vertical singular midpoint formulas
are rejected at that key, while endpoint alternatives remain available.

The visibility restriction is `C(u,v)` at the top-right corner, followed by
full rectangle containment. Extra-contact BCs owned by other subtypes still
require those generators: this is not a replacement for C/D/E/F. The empty
reflex-pair search on a convex polygon is expected; F must handle its own
edge-pair/triplet events.

## Checks and remaining work

Focused suites: `projectmir_maintained_b2` and `projectmir_exact_b3`.

```console
cmake --build cpp/build-release
ctest --test-dir cpp/build-release --output-on-failure -R "projectmir_(maintained_b[12]|exact_b3|event_angle|event_germ)$"
```

The B2 tests cover quartic isolation/ranking, all three producer forms, `g`
changes on surviving right steps, an edge absent from the left chain,
visibility-only scheduling, shifted full-turn cuts, and an obstructed
stationary rectangle. In the latter fixture the feasible-boundary optimum
is at the smaller root of `13*t^2 - 8*t + 1`, not at a lifetime endpoint.
Its TR relabelling checks the visibility query's role mapping.

B3 tests use independent fixed-angle areas: midpoint area 36 and a shortened
edge's endpoint area 35. They exercise the separate triplet generator and
the convex/no-reflex case. These are support-family checks, not proofs of a
global polygon optimum or an independent oracle for arbitrary polygons.

The [C/D/E/F generators](paper-generators.md) now implement their separate
event/lifetime procedures, including E's producer/recipient frame transform
and D/F-owned BC metadata. That document records the Section 6 `t`/`v`
interpretation; the [combined ledger](candidate-coverage.md) records integration
and the remaining scope exclusions.

Costs are deliberately conservative: histories scan maintained metadata,
visibility indexes use slower exact preprocessing, common-visibility pieces
and family feasibility incidences are scanned, and closed events overgenerate
contact combinations from maintained/closed geometry. No paper complexity
claim follows from these generators. The combined solver's coverage argument
requires the additional branch closure and reduction described in that ledger.
