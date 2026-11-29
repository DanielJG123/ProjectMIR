# Rectangle subtype contracts

Rectangle-integration companion to the [solver specification](staircase-specification.md).
Scoped staircase maintenance and the [private B1 consumer](maintained-b1.md)
are implemented. [B2/B3](maintained-b2-b3.md) and the [C/D/E/F generators](paper-generators.md)
now have private implementations and focused tests. These are generator
contracts, not claims that the public contact enumerator or maintained sweep
already implements every case.
References use the full [2019 arXiv v1 manuscript](https://arxiv.org/pdf/1910.08686v1).
Its [HTML version](https://arxiv.org/html/1910.08686v1) is searchable; use the PDF
for figure geometry. Unresolved details use the main specification's Q identifiers.

## How to use a contract

Before implementing a case, identify its directed contacts, state dependencies,
discovery/closing events, evaluation domain, MC/BC rules and completeness owner.
Then build a hand-worked event trace and a focused test. A subtype is not
complete merely because its contact signature can be recognized afterward.

`u` is the top side-contact unless stated otherwise. `L,R,B,T` below are
ordinary coordinates in `C_theta`, not the existing algebra kernel's unnormalized
support coordinates. Edges name finite boundary segments. Mirror and cyclic
variants need explicit role transformations; do not mirror just the angle.

| Subtype | Representative directed contacts | Generator and proof anchor |
|---|---|---|
| A | Opposite corners at two domain-convex vertices | Diagonal-square construction; 3, Lemmas 7--8 |
| B1 | `top:u, left:p, bottom:q, right:v` | Double staircase; 4.4, Lemmas 14--15 |
| B2 | `top:u, bottom:q, right:v, BL:e` | Double staircase plus `f/g`; 4.5, Lemma 16 |
| B3 | `top:u, right:v, BL:e` | Prescribed `(u,e,v)` generator; 4.6, Lemma 17 |
| C1 | `top:u, BL:e_left, TR:e_top` | Double staircase; 5.1, Lemma 18 |
| C2 | C1 plus `left:p` | Same, with left-tip lifetime |
| C3 | C1 plus `bottom:q` or `bottom:v` | Same, with bottom-support/alignment lifetime |
| D1 | `top:u, TL:e_left, TR:e_right, BL:e_bottom` (or BR) | Endpoint-adjacent staircase steps; 5.2, Lemma 18 |
| D2 | `top:u, bottom:q, TL:e_left, TR:e_right` | Endpoint steps and tip alignments; 5.2 |
| E1 | `top:u, BL:e_left, BR:e_right` | Paired obliques and cross-source events; 6, Lemma 20 |
| E2 | E1 plus a lateral side-contact | Same, with the corresponding tip lifetime |
| E3 | E1 plus an upper corner-contact | Same, with the corresponding ray-foot support |
| F1 | Three corner-contacts, e.g. `TL:e1, BL:el, TR:e2` | Separate edge-alignment event generator; 7, Lemmas 22--24 |
| F2 | Four corner-contacts | Same generator with its fourth-edge alternatives |

These are representative determining contacts, not an assertion that a
realized rectangle has no extra contacts. Canonical A--F output classification
and the ownership of a candidate-generating procedure are different concepts.

## A: diagonal squares

**Paper (Section 3, pp. 4--5):** use pairs of visible domain-convex vertices
as opposite corners. Lemma 7 reduces the Type-A LMR family to squares. There
is no rotating contact lifetime to maintain for this case.

For a diagonal `a,b`, the center is `(a+b)/2`; rotate `(b-a)/2` through a right
angle to construct the remaining corners. Its area is `|b-a|^2/2`. Check full
containment and then classify all realized contacts. A slower implementation
may construct all convex-vertex pairs and reject by containment instead of
using a visibility index. It must not drop hole-ring vertices that are convex
relative to the free domain.

Acceptance: independent diagonal construction, an analytic square optimum,
and a thin-notch/contained-hole rejection. Existing Type-A code is reusable;
this stage does not rewrite it.

## B1

**Paper (4.4, pp. 8--10):** `(p,q)` is a consecutive left-chain step; the
opposite right-chain step at height `q_y` supplies `v=f(q)`, its upper tip
measured in `C_theta`. Then

```text
L = p_x, R = v_x, B = q_y, T = u_y
A(theta) = (v_x - p_x) * (u_y - q_y)
```

Retain the step's birth time, the lifetime of tip `v`, and the time at which
`f(q)` acquired value `v`. On an outgoing step/shift or `f` change at `beta`,
close the relevant family with
`J=[max(step_birth, tip_birth, f_birth, activation_start), beta]`.
The formula applies to one connected lifetime, not all past occurrences of
the same feature IDs. Evaluate stationary orientations in `J` and both ends.

Candidate ownership is essential:

- Right-chain step/shift changes can affect many left-chain lookups. The
  paper accounts for these through the appropriate staircase re-rooted at
  `q` in the `theta+pi` frame (Fig. 5). Structural updates still occur on both
  chains; only duplicate candidate emission is delegated.
- The bottom support may occur on the other chain. Section 4.4 assigns the
  corresponding coverage to the re-rooted top source `p`; this needs a
  source/role trace, not a blanket test that `q` must be on the left.
- Process the old family before destroying its step or `f` relation.

Coverage obligation: every feasible B1 determining set must have an owner
when one of those required relations first disappears (Lemma 15), including
initial/terminal cut handling. Fig. 10's full BC symmetry ledger remains Q7.

### Worked B1 algebra and lifetime check

This is an independently constructed **support-system** example, not a polygon
with a proved global optimum or a claim that these abstract events occur in
a particular polygon.

Take world points `u=(0,3), p=(-2,1), q=(0,-1), v=(3,0)`. Suppose a valid
family's recorded births are `-0.30`, `-0.25`, `-0.20` and its next closing
event is `0.20`, all in an unwrapped radian chart. Then `J=[-0.20,0.20]`.
The coordinate transform gives

```text
width  = 5*cos(theta) - sin(theta)
height = 4*cos(theta)
area   = 10 + 10*cos(2*theta) - 2*sin(2*theta)
theta* = -atan(1/5)/2 = -0.09869777992494039
area*  = 10 + sqrt(104) = 20.19803902718557
```

The endpoint areas are approximately `19.989446624646153` and
`18.431773255411553`. Here the derivative vanishes at `theta*` and the second
derivative is negative. A future evaluator must find the interior candidate
as well as evaluate both endpoints, not just inspect a frame midpoint.

This standalone check uses only Python's standard library:

```python
from math import atan, cos, isclose, sin, sqrt

begin = max(-0.30, -0.25, -0.20)
end = 0.20
stationary = -atan(1 / 5) / 2

def area(theta):
    return (5 * cos(theta) - sin(theta)) * (4 * cos(theta))

assert begin < stationary < end
assert isclose(area(stationary), 10 + sqrt(104), rel_tol=1e-14)
assert area(stationary) > max(area(begin), area(end))
assert abs(-20 * sin(2 * stationary) - 4 * cos(2 * stationary)) < 1e-12
assert -40 * cos(2 * stationary) + 8 * sin(2 * stationary) < 0
print(stationary, area(stationary))
```

## B2

**Paper (4.5, pp. 10--11):** three producer forms must be represented.

| Form | Relations / contact roles | Closing event |
|---|---|---|
| Left oblique | Left step adjacent to bottom tip `q`, its BL edge `e`, right tip `v=f(q)` | Step/shift or `f(q)` change |
| Right step | Right-chain step `(q,v)` in the paper's world-role notation; BL edge `e=g(q)` contains `eta_bar(q)` | Right step retires or `g(q)` changes |
| Top-right corner | Left step `(p,q)`; `top:u, left:p, bottom:q, TR:e`, with `e` containing `lambda_bar(u)` | Left step retires, or the source right foot leaves `e`; the latter visits all relevant left steps |

The `g(q)` edge need not occur on `S_theta(u)`. The implemented lifetime
intersects the right-step and `g(q)=e` lifetimes,
not nonexistent left-chain membership. Q2's interpretation is now exercised
by a separate hidden-left-boundary fixture. The `f` path uses step/tip/relationship
histories analogous to B1. Both paths retain source activation and branch cuts.

Independent fixed-orientation equations:

```text
BL-edge form: T=u_y, B=q_y, R=v_x; L = x(e intersect {y=B})
TR-edge form: T=u_y, B=q_y, L=p_x; R = x(e intersect {y=T})
```

In addition to stationary angles and lifetime endpoints, Section 4.5 searches
`C(q,v)` for the canonical BL forms' feasible orientations nearest each
stationary angle on either side within `J`. The TR form has no contact named
`v`: it must be relabelled before using that query. The derived `theta+pi`
mapping is `(old top u, left p, bottom q, TR e)` to
`(new top q, right p, bottom u, BL e)`, so the corresponding query is `C(u,p)`
in the transformed chart, with the interval and query directions transformed
too. This explicit role mapping requires a regression witness, not just a
canonicalized angle. These queries capture constrained maxima at visibility boundaries.
Simply discarding an infeasible stationary rectangle is not equivalent.
Record the visibility boundary witness; reconstruct and check the full rectangle.

Right-chain bulk changes delegated to source `q` must keep their rotated
contact-role ownership. Coverage rests on detecting loss of staircase,
`f`, or `g` conditions, not enumerating every polygon edge as `g` (Lemma 16).
Acceptance cases must separately exercise all three producer forms and an
infeasible stationary angle with a feasible-boundary candidate.

## B3

**Paper (4.6, p. 11):** for each top reflex source `u`, enumerate the specified
edge/reflex-vertex pairs `(e,v)` defining `top:u, right:v, BL:e`.
This enumeration is deliberate in the paper and must not be confused with
the current arbitrary B--F contact-basis enumeration.

Optimize the free BL corner on its finite edge, including changes between
interior and endpoint branches. For the orientation extrema of that
piecewise family, use `C(u,v)` to find the nearest orientations on either side
with an admissible top-right corner, then check the entire rectangle.
Store `(u,e,v)`, the branch, and the visibility witness. Do not invent a B1
step lifetime for this procedure (Lemma 17).

### Independent corner-area derivation (also used by C1)

In an ordinary `C_theta` frame, write the SW supporting line as `y=m*x+b`,
with `m<0`, and fixed opposite coordinates `R,T`. For a corner at `(x,m*x+b)`:

```text
A(x)   = (R-x)*(T-m*x-b)
A''(x) = 2*m < 0
x*     = (R + (T-b)/m)/2
```

Thus the fixed-angle interior maximum is the midpoint of the two intercepts
on that line; clamp it to the applicable finite segment. B3 uses the finite
edge; C1 uses the currently active oblique piece. Also enforce positive
dimensions and the side contacts' relative-interior conditions, then
containment. If the admissible domain is further restricted, those boundaries
must be accounted for, not hidden by this unconstrained formula.

This derivation explains the paper's midpoint rule but contradicts the word
"convex" used in Sections 4.6 and 5.1 for this branch. Treat that wording as a
suspected error (Q6). Horizontal/vertical supports, opposite slope regimes and
singular intercepts need their own branches (Q5/Q10); do not divide by zero or
assume this formula proves all degeneracies.

## C1, C2 and C3

**Paper (5.1, pp. 11--12):** let `e_top` contain `lambda_bar(u)` and let
`e_left` contain the oblique part of left step `(p,q)`. The right endpoint
step has world-role tip `v`. Base contacts are `top:u, BL:e_left, TR:e_top`.
C2 adds `left:p`; C3 adds the appropriate bottom support `q` or `v`.

The following are the paper's four event cases, not four independent sweeps:

| Case | Event and lookup | Candidate families to finalize |
|---|---|---|
| C-1 | Left step/shift/ray-induced step change | C1 on its oblique, C2 adding its upper tip `p`, C3 adding lower tip `q` |
| C-2 | `lambda_bar(u)` leaves its old edge at a vertex | Relevant left obliques yield C1/C2/C3, including bottom-tip `v` alternatives from the right root step |
| C-3 | Right root step changes | Find left step intersected by the horizontal ray from the relevant old/new right tip; emit C1/C2 and appropriate C3 |
| C-4 | Left lower tip `q` and right root-step tip `v` align horizontally | C3 with bottom support `v`, at the affected oblique pair of constraints |

Histories include the relevant left-step birth, right-foot edge lifetime,
right root-step dependencies and the lower-tip alignment relation. Close
possibly-feasible intervals using these dependencies. Section 5.1 delegates
some otherwise bulk C-3 changes to staircases rooted at `p` or `q` with
orientation shifted by `pi`; Q8 requires an explicit mapping for those owners.

C2/C3 have determined support coordinates at fixed orientation. C1 optimizes
a free BL corner using the midpoint rule above, **clamped to the oblique
piece**, not merely the containing full polygon edge. Evaluate its branch
changes, interval endpoints and orientation stationary points.

BCs explicitly assigned in the prose:

- C2 plus an upper-left cc: C-1.
- C3 plus a second bottom sc: C-1/C-3/C-4; keep both vertex witnesses when
  they align, rather than overwriting the old bottom contact.
- Additional top sc: C-2.

Coverage anchor: Lemma 18. Acceptance must exercise each event case, a clamped
C1 branch and the delegated-source mapping, not only a polygon labelled C.

## D1 and D2

**Paper (5.2, pp. 12--13):** the fixed top-side contacts are `top:u`,
`TL:e_left` at `eta_bar(u)` and `TR:e_right` at `lambda_bar(u)`.
D1 adds a bottom corner on an oblique segment of an **endpoint-adjacent**
step. D2 adds the appropriate bottom side-contact.

State: both horizontal source-ray edge lifetimes, both endpoint steps and
their lower constraints. Watch either foot meeting a vertex, either endpoint
step changing, and alignment of the relevant lower tips. These define the
applicable lifetime boundaries; compute MCs and the relevant BCs within them.
Scanning every oblique in both chains is not the paper's D1 selection rule.

Two boundary obligations must not disappear in a generic evaluator:

1. D2 can gain a bottom-left cc on the edge containing
   `delta_bar(eta_bar(u))` while retaining the right-chain bottom tip. Solve
   this additional constraint when handling the D2 family; also account for
   its reflected roles. The paper describes a constant-size linear system.
2. D1 gaining its remaining bottom cc is deliberately handled by E3's BC
   procedure, not discarded. D-only output must keep that producer active.

Coverage anchor: Lemma 18. Acceptance includes both root steps, lower-tip
alignment, the explicit D2 extra-corner case and the D1-to-E3 ownership case.

## E1, E2 and E3

**Paper (Section 6, pp. 13--15):** use left oblique `ob(p,q)` on `e_left`
and right oblique `ob(t,v)` on `e_right`. They qualify through the stated
horizontal-foot/oblique incidence relationships, not merely coexistence in
the two chains. Base contacts are `top:u, BL:e_left, BR:e_right`. E2 adds
a lateral tip; E3 adds an upper corner on a source-foot edge.

The Section 6 pairing selector, with heights measured in `C_theta`, is:
if `q_y <= t_y`, require `eta_bar(t)` on `ob(p,q)`; otherwise require
`lambda_bar(q)` on `ob(t,v)`. Here `(t,v)` uses the paper's world-role labels,
not an automatic copy of the second chain's local endpoint ordering. This
selector is distinct from the lifetime bounds using `L` below; equality is
handled by the event-batch boundary rules.

Two producer mechanisms are required:

1. A step/shift/ray-induced change affecting an oblique. Discover its
   qualifying opposite oblique by the foot-incidence relation. Produce E1,
   the applicable E2 tip alternative and the E3 upper-corner alternative
   when the step is endpoint-adjacent. Handle both chains symmetrically.
2. The cross-oblique incidence `lambda_bar(q)=delta_bar(v)` changes on a
   boundary edge. Its producer is an event on the staircase of `v` at
   `theta_E-pi/2`; its consumer is the source `u` at `theta_E`. Record the
   source, participant steps, angle transform and recipient witness.

Section 6's opening `delta_bar(t)` conflicts with its subsequent case,
Fig. 8(d) caption and Lemma 20, which use `v`. The proposed contract follows
`v` (Q3); recipient discovery must be derived, not inferred from a single
snapshot. Pre-discover cross-source descriptors before consuming them,
including events that cross the chosen full-turn cut.

The possibly-feasible intervals require both oblique lifetimes and the
appropriate incidences such as `lambda_bar(delta_bar(p))` or `lambda_bar(q)`
lying on the opposite oblique. Section 6 uses `L(p,e_left)` and `L(v,e_right)`
to locate the relevant boundaries. E2 adds the tip lifetime; E3 adds the
upper ray-foot edge lifetime. Two overlapping y-ranges at one angle do not
establish these intervals.

Evaluate the area extrema, branch/interval endpoints and explicit BC
equations. When the family contains the extra left sc or upper-left cc,
consider the additional right sc or upper-right cc described in Section 6.
In particular, retain the four-corner-plus-side boundary family shared with
D1/F2. Classify it into every requested applicable output type.

Coverage anchor: Lemma 20's first lost oblique/incidence condition.
Acceptance must include an E interval lost **without an oblique disappearing**,
a cross-source/cyclic event and an E3-owned candidate requested through D/F.

## F1 and F2

**Paper (Section 7, pp. 15--17):** this is a separate event-derived generator
that also works when there are no reflex vertices. An h-/v-aligned edge pair
has a contained horizontal/vertical connector. A t-aligned ordered triplet
has the common-point, two-ray relationship defined in Section 7. These are
visibility relationships, not just overlapping projections of supporting lines.

Representative corner roles are `e1:TL, el:BL, e2:TR, er:BR`.

| Event family | Ray queries and discovered contact sets |
|---|---|
| F-PAIR | At horizontal vertex alignment `u_x < v_x`, find the pair `(e1,e2)` losing h-alignment via `eta(u),lambda(v)`. Find `el` at `delta_bar(eta_bar(u))` and `er` at `delta_bar(lambda_bar(v))`. Consider triples `(e1,el,e2)`, `(e1,er,e2)` with their respective corner roles, and quadruple `(e1,el,er,e2)`. Vertical alignment is the rotated case. |
| F-TRIPLE | At `delta_bar(eta_bar(u))=p`, obtain the losing triplet via `eta(u),lambda(u),delta(p)`. Obtain fourth-edge alternatives from `delta_bar(lambda_bar(u))` and `lambda_bar(p)`. Consider the triplet and both quadruple alternatives, in the required quarter-turn charts. |

Use **all relevant polygon vertices**, not just reflex sources, for these
alignment generators. Events discover edge families; do not replace this
with enumeration of every three/four-edge tuple.

For each discovered family, compute its applicable angular MCs and BCs in
which a corner reaches an endpoint of its supporting edge, then containment.
F1 includes a free-corner midpoint/clamped branch. Section 7 does not prescribe
the same historical `J` as B1/C/E: any unified evaluator must separately derive
F's admissible branch domains (Q10). An unrestricted supporting-line solution
with a corner outside the finite edge is not a valid F rectangle.

BC ownership (Lemma 22 and Fig. 10 caption):

- F1 gaining an sc is covered by D1 or E3.
- F1 gaining its fourth cc is F2.
- F2 gaining an sc is an E3-owned BC.
- The F generator explicitly handles cc-at-edge-endpoint BCs.

The coverage argument in Lemma 24 uses the first relevant alignment loss:
three potential losses for F1 and eight for F2. Acceptance must demonstrate
both event families, their directed mappings, finite-edge endpoint branches,
and a convex polygon where the reflex sweep is empty. The special convex
acceleration in Section 9 can be deferred; A and F coverage cannot.

## Boundary-case ledger and test obligations

The complete visually checked inventory is now in [candidate coverage](candidate-coverage.md):
journal Figure 2 has 27 BC panels (the manuscript labels it Figure 10).
The table below records the original mechanism-level test obligations;
the current ledger supplies the directed role mappings, exact equations,
implementation owners and regression links.

| ID | Boundary / invariant to demonstrate | Required producer or result |
|---|---|---|
| B1-OLD | Step or `f` disappears at an event | Evaluate old contacts on the closed lifetime before mutation |
| B1-ROOT | Right-chain/bottom-on-right configuration | Named re-rooted source with transformed roles; no missing family |
| B2-G | `g(q)` changes; its edge is absent from the left chain | Visibility-edge history still yields the family |
| B2-TOP | Right top-foot edge changes | TR-cc variant for relevant left steps |
| B2-VIS | Stationary angle is infeasible | Nearest applicable visibility-boundary candidate is still evaluated |
| B3-CLAMP | Free-corner optimum leaves the finite edge | Endpoint branch and visibility restriction are evaluated |
| C-CLAMP | Midpoint lies on the edge but outside its active oblique piece | Clamp to the oblique piece, not the full edge |
| C-BC | Extra upper-left cc, second bottom sc or additional top sc | Respect C-1 through C-4 ownership; preserve repeated-role witnesses |
| D2-BC | Extra bottom-left cc with top/bottom scs | Explicit D2 boundary equation, not just an MC search |
| DE-OWNER | D1 gains remaining bottom cc | E3 producer remains active for D output |
| E-REL | Paired-oblique relation starts or ends without a chain topology change | Incidence event closes the lifetime; a clipped oblique end crossing an opposite height is a scheduled relationship event (`guard_crossings`) |
| E-ROUTE | Producer and consumer are different sources/charts | Event reaches the correct source, including across the cut |
| F-LOSS | Pair or triplet first loses alignment | Event-derived F family and correct corner roles |
| F-END | A corner reaches a polygon-edge endpoint | F endpoint BC survives finite-edge/rank handling |
| EF-OWNER | F2 gains a side-contact | E3 producer remains active for F output |
| HOLE | All four rectangle sides are contained but a hole is enclosed | Candidate is rejected by interior emptiness |
| BATCH | Simultaneous or isolated boundary-only contacts | Result independent of queue insertion order; no epsilon-erased interval |

Every completed ledger row must link to a source case, a directed contact
witness, an implementation handler and a reproducible fixture. This gives
local correctness evidence even when an arbitrary complex polygon has no
independently known global optimum. It does not turn the ledger into a formal
proof or make comparison with the existing enumerator independent ground truth.
