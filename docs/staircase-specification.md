# Paper-derived solver specification

Current milestone: the [maintained A–F backend and coverage ledger](candidate-coverage.md)
connect exact Type A, shared B1/B2/C/D/E consumers, separate B3/F procedures and
exact reduction to the public APIs. Its input contract is checked: hole-free,
simple polygons with no three normalized vertices collinear. The compatibility
default remains enumeration; maintained requests never fall back to it.

The [topology argument](staircase-completeness.md), [B1](maintained-b1.md),
[B2/B3](maintained-b2-b3.md), [C/D/E/F](paper-generators.md) and the new
[27-panel BC/branch ledger](candidate-coverage.md) supply the scoped G1–G6
acceptance argument. Holes, broader input degeneracies and paper-optimal
preprocessing/maintenance bounds remain open. The historical query-only ledger
below explains the conservative certificates; it is not the current status list.

## Source and reading order

The source baseline is Choi, Lee, and Ahn, *Maximum-Area Rectangles in a Simple
Polygon*, **arXiv:1910.08686v1, 19 October 2019, full 19-page manuscript**:
[PDF](https://arxiv.org/pdf/1910.08686v1) and
[searchable HTML](https://arxiv.org/html/1910.08686v1).
All section, page, figure, and lemma references here use that version; page
numbers are the printed PDF numbers, starting at 1. This is not a conference
abstract. Both the [local manuscript](<1910.08686v1 (1).pdf>) and the
[2021 journal article](Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf)
are now available. Sections 4.1--4.4 have been compared in the
[component audit](staircase-code-map.md#local-sources-and-bounded-journal-reconciliation).
Full-article reconciliation remains pending; do not attribute manuscript
numbering to the journal version.

Read this document for state, events and acceptance requirements; then read
the [subtype contracts](staircase-cases.md) for A, B1--B3, C1--C3, D1--D2,
E1--E3 and F1--F2. The existing [paper-to-code guide](paper-to-code.md) describes
the code that exists today, not the proposed replacement.

Labels used throughout:

- **Paper:** a mathematical requirement or construction in the cited source.
- **Decision:** our proposed implementation choice; it is not a paper theorem.
- **Open:** a derivation, source ambiguity or numerical contract requiring review.

## 1. Objective and boundaries

The target is a maximum-area, arbitrarily oriented rectangle contained in the
closed polygonal domain. Holes are obstacles. Preprocessing and queries may
be slower than the paper's bounds, but must preserve its event and candidate
coverage. In particular:

1. The double staircase must generate the B1/B2/C/D/E search families through
   their geometric events, not merely seed a subsequent all-contact search.
2. A, B3 and F retain their specified separate generators. Sharing preparation
   and evaluation does not mean forcing these cases into the staircase sweep.
3. Max-only and inspection modes consume the same generated families. Output
   type selection must not disable another type's required BC owner.
4. The existing broad contact enumerator stays available as a development
   comparison during migration. It is neither the target production engine
   nor an independent optimality oracle.
5. No existing public solver is switched to an incomplete event generator.
   Stage 1 changed documentation only; subsequent private G1 work is described
   separately and has not switched the public solver.

The reference proof assumes no three polygon vertices are collinear (Section
2). That does not make all event times distinct. The package also accepts many
degenerate inputs: extending the proof to those cases requires explicit work,
not merely increasing a tolerance. Current simple, boundary-disjoint ring
assumptions remain in force; see [API input rules](api.md).

## 2. Coordinates, contacts and identity

Keep the polygon fixed. In `C_theta`, a world point `(x,y)` has coordinates
`(x*cos(theta)+y*sin(theta), -x*sin(theta)+y*cos(theta))`.
`eta`, `lambda`, `delta` mean left, right, down; a bar means the first-exit
foot of the corresponding ray. A ray tangent to the boundary must not jump
across exterior space to a later positive intersection.

**Decision:** maintain unwrapped, directed orientations over a full turn,
with explicit quarter-turn role permutations at evaluator boundaries.
Rectangle output can be canonical modulo `pi/2`; a source's directed staircase
cannot. A source's locally admissible top-contact intervals are explicit
activation intervals, including their endpoints, not midpoint heuristics.

| Item | Required identity/convention |
|---|---|
| Polygon feature | Stable `(ring, vertex)` or `(ring, edge)` after normalization; retain input-index mapping if exposing original contacts |
| Rectangle corners | `BL=0, BR=1, TR=2, TL=3`, counter-clockwise |
| Rectangle sides | `bottom=0, right=1, top=2, left=3` |
| `sc` | Reflex domain vertex in the relative interior of a rectangle side |
| `cc` | Rectangle corner on a finite polygon edge or vertex, not just its supporting line |
| DS | Determining set of contacts (Definition 4); never an abbreviation for double staircase |
| `Gamma_theta(Z)` | Largest aligned rectangle satisfying directed contacts `Z` in the applicable branch |
| MC / BC | Maximal / breaking configuration; an additional contact can move the result into another subtype |

The double staircase at `u` is `(S_theta(u), S_(theta+pi/2)(u))`.
Each chain is ordered in **its own** coordinates. In `C_theta`, the second
chain runs from the down foot toward the right foot: its local down foot is
`lambda_bar(u)`, not `delta_bar(u)`. Its local lower endpoint of an oblique
step supplies the right-side role and its upper endpoint the bottom role.
No handler may silently use left-chain roles for the right chain.

Keep generating-contact identity separate from all contacts realized by the
final rectangle. At a vertex, both incident edges can witness the same corner;
at a BC, two vertices can witness the same side. A fixed array with only one
contact per role is insufficient for a complete boundary-event witness.

## 3. State and query contracts

The names below are specification records, not new public C++ APIs.

| Record | Required contents | Invariant / reason |
|---|---|---|
| `PreparedDomain` | Normalized rings, stable feature references, convex/reflex lists, geometric query provider | Every consumer sees the same polygon and domain-relative reflex classification |
| `DirectedChain` | Ordered extremal features, tips, hinges, active oblique edge pieces, endpoint ray feet | Represents the Section 4.1 frontier, not just a monotone chain |
| `StepState` | Consecutive extremal endpoints, hinge/oblique form, support edge, birth event, generation | Replacing a step retires its certificates; reappearance starts a new lifetime |
| `SourceState` | Both chains, current directed chart, top-contact activation, queue, relation histories | Owns the state needed by all enabled-output dependencies, not one rectangle type |
| `RelationState` | `f(q)`, `g(q)`, ray-foot edge ownership and E overlap witnesses, each with birth time/generation | A contact family can change while the chain's feature list stays unchanged |
| `EventCertificate` | Kind, source/chart, participants, defining equality, admissibility guards, ordered angle, dependency generations | Distinguishes a real active transition from an algebraic event candidate |
| `FamilyLifetime` | Directed contact key, branch, source, birth/death witnesses, possibly-feasible interval(s), BC ownership | Geometry at one sampled angle does not prove interval coverage |
| `CandidateWitness` | Generator/subtype, family, interval, MC/BC reason, angle/root evidence, all realized contacts, containment result | Permits a trace from a returned rectangle back to the paper case |

### Geometric services

The following semantics are mandatory even if implemented using linear scans:

- First-exit ray query from a vertex, arbitrary interior point or moving ray
  foot; return all incident feature witnesses when the exit is a vertex.
- Closed segment and rectangle containment, including hole-interior exclusion.
- Ordered visibility-boundary queries, including transitions along edge
  interiors. A list of visible polygon vertices alone is not `V(p)`.
- `C(p,q)` queries for the angularly ordered parts of
  `boundary(V(p) intersect V(q)) intersect D(pq)` (Section 4.2, pp. 7--8).
  Here `D(pq)` is the diameter **disk**. Intersections of polygon edges with
  its circumference alone are not a substitute for this visibility structure.
- `L(p,e)` queries for guarded nested-ray/vertex incidences while the first
  ray foot lies on `e`. Roots of a diameter-circle equation are possibilities;
  first-hit, direction, visibility and active-edge guards decide validity.
- Next-change and predecessor/successor queries on those angular structures.
  They must report absence or numerical uncertainty explicitly.

**Decision:** initially allow polygon scans and straightforward ordered
containers. Preserve the above interfaces and semantics; optimize their cost
only after coverage is reviewed. Do not reuse the current `VisibilityRegion`
or `EventMap` as if they already meet these stronger contracts.

## 4. Event catalogue

Each row requires a before-state witness, a transition and an after-state
witness. These are semantic cases; they need not become separate enum values.
`X-F`, `X-G`, `X-E` and `F-*` below are relation/generator events, not all
literal names in the current `EventKind` enum.

| ID | Trigger and necessary guards | State transition / candidate consequence | Source |
|---|---|---|---|
| `S-MERGE` | Consecutive steps `(a,b),(b,c)`; `delta_bar(a)` reaches tip `b` | Retire both steps, remove `b`, create `(a,c)`; close families before deleting their witnesses | 4.2, Fig. 3(b), Lemma 12 |
| `S-SPLIT` | In active `(a,b)`, `eta_bar(b)` reaches visible vertex `v` | Replace by `(a,v),(v,b)`; initialize new step and relation histories | 4.2, Fig. 3(c) |
| `S-OBLIQUE` | Active hinge reaches a visible finite edge, or active oblique piece collapses to a point | Change hinge/oblique form; preserve the zero-length boundary configuration | 4.2, Fig. 3(d) |
| `S-END` | `delta_bar(eta_bar(u))` or `eta_bar(delta_bar(u))` reaches a vertex, with correct endpoint supporting edge | Insert/remove the endpoint-adjacent extremal feature and possibly its edge; use `L` and visibility queries | 4.2, Lemma 12 |
| `R-LEFT` | Source's left first-exit foot reaches a vertex | Replace the endpoint-adjacent step by the prescribed chain; generate every resulting shift change | 4.2, Fig. 3(e) |
| `R-DOWN` | Source's down first-exit foot reaches a vertex | Replace the disappearing subchain by its new endpoint step; retire every affected certificate | 4.2, Fig. 3(f) |
| `SHIFT` | A step appears/disappears as part of a ray event | Notify all relevant family handlers; one ray event may produce many shifts | 4.2, Lemmas 10--12 |
| `X-F` | Tips in opposite chains align in `C_theta`, changing the opposite-step lookup `f(q)` | Close the old relation's families; start the new relation lifetime; also informs C/D alignments | 4.3--4.5, 5 |
| `X-G` | Leftward first-exit edge of a right-chain tip `q` changes | Close `g(q)=e` families even if `e` is absent from the source's left chain | 4.5; Open Q2 |
| `X-E` | Guarded `lambda_bar(q)=delta_bar(v)` on the paired oblique geometry | Split the E overlap lifetime and route the associated event across sources/charts | 6, Fig. 8(d); Open Q3 |
| `F-PAIR` | A vertex alignment causes an edge pair to lose h-/v-alignment | Ray queries discover the Section 7 edge triples/quads; no sweep over all edge combinations | 7, Fig. 9, Lemma 24 |
| `F-TRIPLE` | Guarded `delta_bar(eta_bar(u))=p` causes a triplet to lose t-alignment | Discover the Section 7 alternatives by nested ray queries, over the required directed charts | 7, Lemmas 23--24 |
| `CUT` | Start/end of a directed sweep, activation interval or algebraic chart | Evaluate boundary candidates and flush/split lifetimes; this bookkeeping is not a geometric BC by itself | Decision |

The same chain rules apply to the second staircase in its rotated coordinate
frame. In particular, `R-DOWN` there concerns the source's **right** foot in
`C_theta`. Skipping a duplicate candidate handler by symmetry must never skip
the structural update itself.

### G1 coverage ledger (review baseline: 18 October 2026)

This is the historical query-only baseline, retained to explain the need for
conservative validity certificates and the work required to remove them.
Its open range/discovery entries are superseded for the scoped maintained
path by the [coverage argument](staircase-completeness.md). They are not the
current B1 work queue. **Discovery**, **local transition**, and **autonomous
integration** remain distinct obligations; these are not new paper event names.

| Catalogue case / boundary role | Discovery required | Baseline transition and evidence | Gap at the query-only baseline |
|---|---|---|---|
| `S-MERGE`, fixed-vertex steps | `C(a,b)` / visible vertical incidence | Cached fixed-pair event list; interior, terminal and simultaneous-run kernels integrated; overlapping ranges batched | Complete range coverage for compound events still requires audit |
| `S-SPLIT`, fixed-vertex steps | `C(a,b)` / first visible horizontal incidence | Continuous common-visibility/disk boundary filters cached split events; interior/split-run kernels and mixed regression | Simultaneous witness/guard completeness still requires audit; query may skip inadmissible moments |
| `S-SPLIT`, left-foot first step | `V(b)` horizontal incidence, competing with `L(u,e)` | `plan_endpoint_split_event` plus bounded compound step patches; autonomous corner and support-alignment fixtures | Complete simultaneous witness/range coverage and interacting rays remain open |
| `S-OBLIQUE`, fixed-vertex steps | Visible finite hinge/edge intersection and axis-aligned boundary cases | Cached finite hinge contacts on `C`, axis-alignment candidates and interior oblique kernel | Endpoint ties and interacting event guards not closed; preparation/query bounds slower than paper |
| `S-OBLIQUE`, one moving foot | Finite moving-hinge incidence plus fixed-tip/foot-edge alignments | Cubic keys, hinge/vertex witnesses and stable-ray patches; non-persistence derived for distinct valid inputs | Complete witness coverage and interacting rays remain open |
| `S-END`, one moving foot | Guarded `L(u,e)` entry/loss and `V(v)` competitors | Closed nested-ray `L` map, ordered queries, shared L/V hinge contacts, endpoint vertex kernel and last-tip loss | Complete changing-range coverage and simultaneous ray changes remain open |
| Step with both moving feet | Both ray owners, secondary-ray vertex entry, finite hinge/edge contact | `two_foot_hinge_equation`, isolated kernel, bounded compound dispatch and automatic discovery | Compound witness/range coverage and interacting source-ray changes remain open |
| `R-LEFT` / `R-DOWN`, continuous edge change | Source-ray stream, equal one-sided feet on adjacent edges | Isolated kernels, exact proposal feasibility, and compound range planning; parameterized local/autonomous tests | Full compound range and event-only witness coverage still needs audit |
| `R-LEFT`, discontinuous expansion | Source-ray stream plus prescribed helper/splice query | `plan_left_ray_shift`; complete affected-range query for compound changes | Full compound range coverage still needs audit; exceptional patch construction is slower than the paper |
| `R-DOWN`, discontinuous contraction | Source-ray stream plus ordered suffix cut | `plan_down_ray_shift`; tied cuts and compound changes use complete affected-range query | Full compound range coverage still needs audit; exceptional patch construction is slower than the paper |
| Inward left / outward down jump | Same source-ray stream; classify BOTH limiting feet before choosing an update | `tip_endpoint_jump` uses the shared endpoint rewrite; 32 branch/transform fixtures | Isolated silhouette changes covered; interacting witnesses and source changes remain separate cases |
| Ray contact without ownership change | Closed ray at the event, not just limiting supports | `SourceRayIndex`; contact-only autonomous batches | Rectangle/event-only consumers belong to G2; coincident step contacts need combined handling |
| Ray activation/deactivation and `CUT` | Source tangent interval and positive first exits, in both frames | `source_active_intervals`, `initial_staircase_after` and explicit one-sided sweep limits | G1 initialization/closure implemented; boundary rectangle/family consumers belong to G2 |
| `SHIFT` | Every retired/created step in a ray rewrite | Structural rewrites and generations recorded | Rectangle-family notifications/lifetimes not connected (G2) |
| `X-F` double-staircase event | Opposite-chain horizontal alignment and `f` relation changes | Visible-pair alignment index merged with live queue; logarithmic maintained `f(t)` query, exact before/after tie ownership and alignment-only regression | B1 relation lifetimes and evaluation not integrated (G2); `g(t)` remains separate |
| Same-angle interactions, all rows | Complete witness bundle from a common before-state | Overlap grouping, complete boundary query within compound ranges, exact closed contact patches and tied visible-pair alignments | Changing-range and discovery-guard coverage remains open; selected-patch feature coverage no longer relies on enumerating every coincident witness |

Query audit: `SourceRayIndex` has a source-ray coverage argument and tests of
every alignment cell. `ExactVisibilityRegion` supplies closed vertex visibility,
not the complete next-step query. `ExactCommonVisibility` now constructs the
continuous pairwise `C`; its cached fixed-step projection is integrated with
the sweep. The endpoint index now covers closed nested-ray `L` incidences,
including finite endpoints and parallel supports, separately from anchored
rectangle feasibility. An empty `L` list still does not exclude competing
`V`/oblique/source-ray events. Static reconstruction
and the broad quadratic catalogue are test tools, not substitutes for these
coverage obligations (the catalogue misses general cubic incidences).
The Section 4.3 visible-pair alignment stream is now integrated separately
from step/ray discovery; alignment-only batches preserve live chain generations.
Scheduled events retain exact closed patches, and interval endpoints expose
their full closed frontiers. These close the representation gap between before,
at and after geometry; they do not prove that every required event is scheduled.

#### Historical G1 work order and acceptance rule

The following sequence motivated the completed scoped topology milestone.
G2 is now connected as described in [maintained B1](maintained-b1.md);
current work proceeds to G3 below. Faster query coverage remains separate.

1. **Audit interacting same-angle transition coverage:** step and ray changes
   now share an immutable before-state and one rewrite per overlapping range.
   Compound rays query newly exposed boundary; isolated ray proposals have an
   exact one-sided feasibility check. Audit complete changing ranges and closed
   event contacts, including those not needed by the after-state topology.
2. **Finish event discovery and its coverage argument:** continuous `C` and
   closed nested-ray `L` are implemented; close their combined `V`/support/ray
   guard and range coverage, including event-only contacts. Keep
   discovery and transition obligations together. Derive predicates before
   broadening event-number types: two moving feet reduced to a quadratic,
   while one moving foot and a fixed tip can require a genuine cubic.
3. **Close G1 over entire active intervals**, then attach G2's B1 relation and
   rectangle lifetimes. Keep additional unsupported-input degeneracies separate
   from events that can occur under the paper's own assumptions.

For each work item record (a) its geometric case partition and guards,
(b) discovery and before/after update ownership, (c) why no other feature can
change in the isolated case, (d) parameterized witnesses covering its branches,
and (e) locality/invalidation checks. One successful trace, a passing test count
or a new arithmetic helper cannot mark a row complete. The existing public
solver remains unchanged until the later production-switch gate is met.

### Event scheduling obligations

After an active step changes, invalidate its old certificates and obtain its
next admissible changes from `C`, `L` and visibility queries. A heap entry is
discardable as stale only because its recorded dependencies have expired,
not merely because a nearby event already ran.

The paper's E producer can live at source `v` and angle `theta_E-pi/2`, while
its consumer is source `u` at `theta_E`. A priority queue cannot insert into an
already processed angular interval. **Decision:** use the paper's preliminary
event-discovery approach for E cross-source descriptors, including wraparound,
before consuming those descriptors in the candidate sweep. This is geometric
event preparation, not a separate B/C/D/E search. The source-routing rule and
its coverage still require the Q3 review; a full-turn queue alone is not a fix.

## 5. Lifetime and event-batch protocol

For B1/B2/C/D/E, record a connected interval over which the required
combinatorial relations hold. This is a **possibly-feasible** interval: the
maximizing rectangle can still fail containment within it. Do not discard a
whole interval because its midpoint is infeasible, and do not assume its
feasible subset is connected. B2 needs the additional visibility-boundary
queries described in the [case contract](staircase-cases.md#b2).

For example, B1's birth time is the latest of its required step birth, right
tip birth and `f(q)=v` relation birth; its death event must be processed using
the old contacts. A relation that disappears and returns has two lifetimes,
not one interval spanning the gap.

Proposed batch protocol (implementation design, not executable code):

```text
prepare cross-source descriptors with separate discovery states, including wraparound
initialize fresh production chains and histories; enumerate initial active families
while the queue has an admissible event before the terminal cut:
    establish the next event time and all provably simultaneous events
    preserve an immutable left-limit state, including all family dependencies
    discover same-time derived events and stage the resulting right-limit state
    repeat discovery/staging until the complete event batch is closed
    identify every outgoing family against the immutable left-limit state
    close their lifetimes using the complete batch, including newly found events
    evaluate their interval candidates and explicit boundary configurations
    evaluate event-only configurations, including families born and lost in the batch
    commit staged chain/shift changes and f/g, ray-foot and oblique relations
    start right-limit family lifetimes only after all outgoing closures are complete
    register replacement certificates; assert structural and history invariants
flush surviving families at the terminal cut and check cyclic consistency
```

Preparation must not advance production histories. Staging must preserve old
contacts even when a derived same-time event is discovered after its supporting
step was tentatively removed. Copying full states is not prescribed; immutable
records or a transition journal can provide the same semantics. The maintained
topology path resolves simultaneous changes with exact after-germ range patches;
its termination argument is in [topology coverage](staircase-completeness.md).
The family-closure protocol in this pseudocode remains a consumer requirement.

Zero-duration configurations are not disposable. Equal-angle processing must
not depend on the incidental order of enum values or vertex indices.
Conversely, close but distinct events must not be merged by a fixed epsilon.
Exact event ordering/equality is implemented. Q4 still requires the rectangle
consumers to preserve the resulting simultaneous and event-only configurations.

## 6. Candidate evaluation contract

Separate discovery from evaluation. Discovery supplies directed contacts,
the relevant domain/branch and the paper case that justifies considering them.
Evaluation must return either candidates, a justified empty result, or an
explicit unresolved numerical result. An unresolved result is not empty.

For a family, evaluation must account for:

1. Orientation stationary points on every applicable smooth branch.
2. Both endpoints of each closed search interval, including one-sided limits
   where a rational formula is singular but the geometry is finite.
3. Branch boundaries where a free corner reaches an endpoint of its finite
   edge or active oblique segment; a free-coordinate stationary solution
   alone is not the clamped solution.
4. Visibility-induced feasible boundaries required by the subtype, and all
   explicitly owned BCs. The paper does not replace these with a global scan
   of every possible additional polygon contact.
5. Rank-deficient, identically stationary and event-only cases under the
   reviewed numerical policy (Q5); no division by a zero determinant and
   silent return of no candidate.
6. Positive dimensions, finite-edge/side-incidence constraints, complete
   rectangle containment, then classification and per-type deduplication.

Existing polynomial/support-coordinate code can be reused only after its
branch and endpoint behavior satisfies these contracts. In particular,
three-contact free-coordinate optimization may need a clamped boundary branch.
MC/BC computation may use equivalent algebra instead of the paper's printed
trigonometric formulas, provided the equivalence and domain are derived.

B3 and F use their own generator-specific domain rules, not a fictional
staircase lifetime; see the [case contracts](staircase-cases.md).
For holes, checking four sides is insufficient: also exclude a hole wholly
inside the rectangle (Section 8). A slower exact-topology scan is acceptable.

## 7. Completeness and output ownership

The intended correctness argument has separate obligations:

| ID | Obligation | Paper anchor | Evidence required from implementation |
|---|---|---|---|
| `P-CLASS` | Every optimum has an applicable canonical determining class | 2.2, Fig. 1 | Directed-role mapping for all subtype and BC cases |
| `P-EVENT` | Every relevant structure/relation change is scheduled | 4.2--4.3; 6; 7 | Certificate inventory, event guards, routing and initialization/termination argument |
| `P-LIFE` | Every relevant family is discovered with the necessary domain | Lemmas 15, 16, 18, 20, 24 | Birth/death histories and a named owner for each symmetry/delegation case |
| `P-EXTREMA` | Each generated domain contributes all required MCs/BCs | Lemma 6; subtype derivations | Branch/root/endpoint derivations, including constrained boundaries |
| `P-FEASIBLE` | Accepted candidates really lie in the polygonal domain | 3 and 8 | Contact, boundary and hole checks; uncertainty is not acceptance |
| `P-REDUCE` | Output selection preserves the largest accepted candidate of every requested class | Decision | Shared candidate sink, dependency-aware masks and per-type deduplication |

These are proof obligations, not claims established by the present tests.
For a complex polygon with unknown optimum, an implementation disagreement
exposes a problem but agreement does not discharge `P-EVENT` or `P-LIFE`.
Likewise, containment proves feasibility, not global optimality.

| Boundary family | Generator responsible in the paper | Consequence for type selection |
|---|---|---|
| B1/B2 right-chain changes delegated by re-rooting | Other reflex source under the specified rotated chart | Keep required sources and structural updates even in B-only runs |
| C right-root-step bulk changes | Double staircases of the relevant `p` or `q` | C-only cannot restrict itself to one arbitrary source |
| D1 gaining its remaining bottom corner | E3 boundary handling | D-only still needs that boundary producer |
| F1 gaining a side contact | D1/E3; gaining a fourth corner is F2 | F-only must retain the required producers and classify their results |
| F2 gaining a side contact | E3 boundary handling | E-disabled output does not authorize disabling E3-owned BC generation |

**Decision:** initially run the complete required generator dependency closure
and filter labels at the sink. Do not optimize per-type generation until a
reviewed dependency table proves the shortcut safe. Public inspection retains
tolerance-qualified candidates; it must not claim every emitted rectangle is
a strict mathematical LMR merely because it came from a determining family.

## 8. Dependency map and implementation boundaries

```text
normalized domain + stable features + robust geometric queries
    |-- A: convex-vertex diagonal squares -----------------------|
    |-- visibility / C / L --> directed chains + event engine    |
    |                              |-- B1, B2, C, D, E ----------|
    |                              `-- cross-source descriptors |
    |-- B3: prescribed (u,e,v) families + visibility queries ----|
    `-- F: pair/triplet event generator ------------------------|
                                                               v
                         domain-aware MC/BC evaluator -> containment
                                      -> classify -> candidate sink
```

The diagram shows dependencies, not separate preprocessing for each type.
The staged development order is engine -> B1 -> B2 -> C/D -> E, with A/B3/F
integration and BC ownership reviewed before the replacement becomes default.
It is not a direction to run five independent production staircase sweeps.

| Existing code | Reuse/replacement boundary |
|---|---|
| [`geometry.cpp`](../cpp/src/geometry.cpp), `PreparedPolygon` | Retain useful normalization, feature classification and containment; audit first-exit and uncertainty semantics |
| [`paper_structures.hpp`](../cpp/include/projectmir/paper_structures.hpp), [`paper_structures.cpp`](../cpp/src/paper_structures.cpp) | Reuse feature IDs and static geometry; current vertex visibility and static event catalogue do not fulfill Section 3 above |
| [`staircase_sweep.cpp`](../cpp/src/staircase_sweep.cpp) | Current midpoint move/check/rebuild path is a study/reference facility, not event-transition completeness |
| [`staircase_contacts.cpp`](../cpp/src/staircase_contacts.cpp) | Current observed sets and Cartesian pairings are not maintained `f/g` or E-overlap lifetimes |
| [`contact_families.hpp`](../cpp/src/contact_families.hpp), [`contact_solver.cpp`](../cpp/src/contact_solver.cpp) | Candidate algebra may be retained after domain/branch contracts are audited |
| [`contact_enumeration.cpp`](../cpp/src/contact_enumeration.cpp) | Current optional seeding plus unconditional broad traversal remains unchanged until replacement gates pass; eventual diagnostic backend |
| [`largest_rectangle.cpp`](../cpp/src/largest_rectangle.cpp) and Python API | Preserve simple public calls; later dispatch both max and inspection through the same verified generators |

Completeness takes priority over matching the paper's efficiency: every
event branch and candidate lifetime needs a coverage argument before the
production switch. An unsupported branch must stay explicit, never be dropped
to make a sweep finish or run faster.

Allowed cost compromises: linear ray/visibility queries, slower event-map
preparation and polygon-scanning containment. The moving staircase itself must
use local edits and logarithmic ordered queries; rebuilding every event or
copying the whole state/queue is only acceptable in a verification oracle.
The [maintained-state path](event-engine.md#maintained-moving-state-path) now
has an AVL index, dependency-local queue maintenance, initial geometric
handlers, output-sensitive simultaneous merge/split runs and fixed-support
endpoint oblique changes, isolated vertex entries/losses and first-step horizontal
splits. Endpoint alignment changes include obliques incident to the fixed tip,
not only obliques on the source-foot edge. A preprocessed
fixed-support endpoint index now filters exact candidates by whole-rectangle
visibility and supplies logarithmic successor queries. Source-ray ownership
and visible-contact discovery has a complete alignment-partition argument,
and isolated down-ray suffix contraction / left-ray prefix expansion are
implemented, including tip entry/removal and two-foot ranges with a certified
stable opposite ray. The left-ray helper uses exact one-sided rational functions and
does not rebuild the retained suffix; its construction is not yet paper-linear.
Conservative active-step certificates and expansion to surviving range anchors
now supply the scoped discovery and mixed-event closure argument.
Continuous closed vertex visibility `V(v)` is now implemented privately, with
visible edge portions, radial windows and event-only needle tails. Its exact
point queries are logarithmic, but preprocessing is slower than the paper;
this alone does not schedule secondary-ray or interior-step events.
The [bounded autonomous integration](event-engine.md#bounded-autonomous-double-chain-integration)
now demonstrates discovery, local updates and replacement certificates on both
chains through complete tested source-active intervals. Moving-foot/third-edge
hinge events use exact cubic keys. Two-foot changes, both ray-jump directions,
terminal merges, last-tip losses and exact one-sided activation/closure are
implemented. Connected step/ray batches use bounded compound patches; these
are not yet paper-optimal. The [unfiltered root-partition audit](event-engine.md#checking-gaps-between-scheduled-events)
checks both chains throughout every reflex source's active intervals in 17
polygons, including narrow spiral passages and simultaneous-event fixtures.
It is regression evidence, not a general completeness proof. The separate
[coverage argument](staircase-completeness.md) explains discovery, closure and
event-only geometry under the stated input assumptions. Paper-optimal event-map
queries remain unfinished. [Maintained B1](maintained-b1.md) now connects
lifetimes and candidate evaluation; [B2/B3](maintained-b2-b3.md) and
[C/D/E/F](paper-generators.md) now have their corresponding private generators.
Not equivalent compromises: sampled orientations, all-pairs oblique matching
in place of E relations, dropping unresolved cells, skipping BC owners, or
substituting broad contact enumeration for missing event coverage.

## 9. Open questions and decisions requiring review

These are tracked explicitly so that another coding pass cannot silently
turn an assumption into an implementation claim.

| ID | Question / evidence | Disposition and blocking scope |
|---|---|---|
| Q1 | Does the 2021 journal text resolve manuscript ambiguities or change a relevant procedure? | Local PDFs compared for Sections 4--7. Core staircase procedure retained; later generator changes/interpretations are recorded in the generator map. Maximum perimeter remains outside scope. |
| Q2 | B2 allows `g(q)`'s edge to be absent from the left chain, then describes `J` using staircase membership; scheduling language around changes of `g` is terse | Implemented independent visibility-edge history, merged event stream and a hidden-left-boundary fixture; see B2/B3 coverage. |
| Q3 | E first describes `delta_bar(t)` but later text, Fig. 8(d)'s caption and Lemma 20 use `delta_bar(v)`; source routing must handle cyclic angles | Implemented the `v` geometry with explicit producer/recipient coordinate frames, reflected route and a cut-crossing fixture; see the generator map. |
| Q4 | Simultaneous, very close and event-only configurations; directed-chart wraparound | Exact keys/closed patches feed all consumers in one pre-commit transaction. The [coverage ledger](candidate-coverage.md) gives seam and boundary ownership; broader input degeneracies remain excluded. |
| Q5 | Singular support systems, parallel supports, flat area functions, clamped branches and nearly multiple roots | Supplied exceptional families now use finite incidence restrictions with strictly increasing rank; singular keys are solved afresh. See the [branch argument and clipping witnesses](candidate-coverage.md#constrained-flat-and-singular-families). No silent rank/flatness skip. |
| Q6 | B3 and C1 call corner area convex while maximizing it at a midpoint | The independent quadratic derivation in the case document is concave in the admissible descending-edge regime. Treat the word as a suspected error, not a change to the midpoint rule; cover other/degenerate regimes explicitly. |
| Q7 | Complete BC inventory and directed symmetry mapping | Journal Figure 2 (manuscript Figure 10) visually inventoried as 27 BC panels in [candidate coverage](candidate-coverage.md); every row has its added contact equation and producer/evaluator owner. |
| Q8 | C/F source re-rooting and all chart role permutations, including enabled-type dependency closure | Explicit cyclic/reflection maps, direct opposite-chain ownership, E producer/recipient angle offsets and full producer closure before output filtering are recorded and tested in [candidate coverage](candidate-coverage.md). |
| Q9 | Hole-domain visibility/frontiers and tangent first-exit semantics | Reuse Section 8's domain model; validate query/frontier contracts with hole and boundary-touching witnesses, not shell-only assumptions. |
| Q10 | F and B3 evaluator domains are not identical to staircase lifetimes; constrained corner branches may change within an angular chart | Separate full-turn B3/F procedures retain finite endpoint branches, visibility/incidence boundaries and singular solutions. They are integrated without fabricated staircase lifetimes. |

## 10. Acceptance gates and trace requirements

G0–G6 are implemented and connected for the explicitly checked hole-free,
general-position scope, with the [candidate ledger](candidate-coverage.md)
recording the branch/ownership and reduction argument. G5's hole extension and
broader degeneracies and paper-optimal cost remain separate work; the former
compatibility enumerator has been removed, so this is the only solver. A test count alone does not close a mathematical gate;
the derivation, source symbols and relevant fixtures remain reviewable.

| Gate | Required evidence before advancing |
|---|---|
| G0: specification | Every subtype and semantic event has a contract; paper statements, decisions and open questions are distinguished; links and source references checked |
| G1: event engine | The [scoped full-rotation argument](staircase-completeness.md) uses active-step validity certificates, stable-anchor range closure, checked proposals and exact-event geometry. The maintained path has a full-turn demonstration and independent critical-cell audits. Paper-optimal query complexity and extension beyond the stated hole-free/general-position scope remain separate obligations. |
| G2: B1 vertical slice | Implemented in `maintained_b1.hpp`: step/tip/`f` histories, pre-commit emission, symmetric/re-rooted owners, arbitrary full-turn cuts, MC/endpoints and conservative feasible-boundary checks. [Coverage and fixtures](maintained-b1.md) include exact analytic polygon optima and event-only contacts; no broad enumerator or snapshot scheduler is invoked. Paper-optimal cost remains open. |
| G3: B2 | Q2 resolved; both `f` and `g` paths, top-ray-foot alternative, feasible-boundary queries and owned BCs tested |
| G4: C/D/E | All four C event cases, endpoint-adjacent D cases, D2 extra corner, E overlap routing and D1/E3 ownership covered; Q3/Q7/Q8 resolved for these cases |
| G5: A/B3/F and holes | Separate generators implemented as specified; F pair/triplet loss and endpoint BCs; Q5/Q9/Q10 handled for supported inputs; convex domains need no reflex sweep |
| G6: production switch | `P-CLASS` through `P-REDUCE` reviewed; max/inspection and type-mask checks; numerical unresolved behavior documented; broad traversal not silently invoked by the new path |

Each future trace fixture should record input rings and feature IDs, chart,
event equation/participants, ordered before/after steps, ray feet, relation
changes, closed/opened lifetimes, boundary-only candidates and their owners.
Test local geometry and transition expectations independently of the new
scheduler. Static reconstruction is a useful state check, but sampled agreement
cannot establish that the scheduler found every event.

Constructed optima, rotation/translation/scale invariance, independent small
support-system calculations and diagnostic broad-search comparisons remain
valuable. Label their purpose: feasibility, local algebra, event transition,
coverage witness, or known global optimum. Do not promote one category into
another. See [verification methodology](verification.md).
