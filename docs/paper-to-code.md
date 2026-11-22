# Paper-to-code guide

This guide maps Choi, Lee, and Ahn's
[*Maximum-Area Rectangles in a Simple Polygon*](https://arxiv.org/abs/1910.08686)
(arXiv:1910.08686, 2019) to ProjectMIR. It is intended to be read beside the
paper. Section, definition, lemma, theorem, and figure numbers below refer to
that version.

The later [journal article](https://doi.org/10.1016/j.comgeo.2020.101710)
is *Maximum-area and maximum-perimeter rectangles in polygons* (2021).
Numbering in this guide remains the 2019 full arXiv version unless explicitly
labelled journal.

Start with the [moving-staircase component map](staircase-code-map.md) for
the maintained staircase, component status labels and the bounded Sections
4.1--4.4 journal cross-reference. The [remaining generators](paper-generators.md)
reconcile journal Sections 4.5--7 with their implementation, and the
[candidate-coverage ledger](candidate-coverage.md) maps the whole A--F solver.
The [solver specification](staircase-specification.md),
[subtype contracts](staircase-cases.md) and
[exact event workstream](event-engine.md) separate source requirements,
implementation decisions and open questions.

There is one solver, and it is exact. For each reflex vertex it maintains the
double staircase over the rotation
([`AutonomousStaircaseSweep`](../cpp/src/autonomous_staircase_sweep.hpp)),
including Section 4.3's horizontal double-staircase events and Section 4.4's
opposite-step `f(t)` query
([`double_staircase_events.hpp`](../cpp/src/double_staircase_events.hpp)).
Three consumers attach determining-set lifetimes to that sweep:
[`maintained_b1.hpp`](../cpp/src/maintained_b1.hpp) (see its
[coverage argument](maintained-b1.md)), [`maintained_b2.hpp`](../cpp/src/maintained_b2.hpp)
with `g(q)` histories and visibility BCs, and
[`maintained_cde.hpp`](../cpp/src/maintained_cde.hpp) with event-dependent
families and E routes. [`exact_b3.hpp`](../cpp/src/exact_b3.hpp) and
[`paper_f.hpp`](../cpp/src/paper_f.hpp) implement the paper's separate B3 and
F procedures; exact supplied-family algebra is in
[`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp), and
[`maintained_solver.hpp`](../cpp/src/maintained_solver.hpp) reduces everything
exactly. The paper's complexity bound is not yet attained; see the
[algorithm notes](algorithm.md#complexity).

## Suggested reading path

| Goal | Read in the paper | Then inspect in ProjectMIR |
|---|---|---|
| Understand the classification | Section 2.2 and Figure 1 | [`RectangleType`, `ContactKind`](../cpp/include/projectmir/rectangles.hpp), then [`matches()`](../cpp/src/geometry.cpp) and its exact use in [`classify_maintained_candidate()`](../cpp/src/maintained_solver.hpp) |
| Understand maximal candidates | Section 2.3, especially Lemma 6 | [Maximal and breaking configurations](#maximal-and-breaking-configurations) below, then [`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp) |
| Follow Type A | Section 3, Lemmas 7--8 | [`visit_exact_type_a()`](../cpp/src/maintained_solver.hpp) |
| Understand a staircase | Section 4.1 and Figure 3(a) | [`paper_structures.hpp`](../cpp/include/projectmir/paper_structures.hpp), [`staircase()`](../cpp/src/paper_structures.cpp), and [`test_staircases.py`](../tests/test_staircases.py) |
| Follow rotation events | Sections 4.2--4.3 and Figures 3--4 | [`EventMap`](../cpp/include/projectmir/paper_structures.hpp), its [construction](../cpp/src/paper_structures.cpp), and the [interactive viewer](../examples/staircase_viewer.py) |
| Study exact local updates | Section 4.2 and Lemma 12 | [Implemented contracts and remaining gaps](event-engine.md), [`interior_step_events.hpp`](../cpp/src/interior_step_events.hpp), and [`endpoint_step_events.hpp`](../cpp/src/endpoint_step_events.hpp) |
| Run automatic discovery and replacement certificates | Section 4.2 and Lemma 12 | [`AutonomousStaircaseSweep`](../cpp/src/autonomous_staircase_sweep.hpp) and [native trace](../cpp/examples/moving_staircase_trace.cpp): both chains through a full turn's source-active intervals, with a [first-change argument](staircase-completeness.md) based on conservative step-validity certificates and stable-anchor range closure. Paper-optimal query cost remains open. |
| Initialize and close the source's tangent intervals | Section 4.3's interval I and Section 4.2 initialization | [`source_active_intervals`](../cpp/src/source_active_intervals.hpp) requires the local supporting half-plane as well as positive rays; [`initial_staircase_after`](../cpp/src/germ_staircase.hpp) constructs the exact right limit once per chain, and the sweep closes on the left limit at deactivation |
| Follow a step with both ray feet | Sections 4.1--4.2 step definition and type changes | [`two_foot_hinge_equation`](../cpp/src/event_equations.hpp) forms a quadratic without a redundant rotation factor; [`plan_two_foot_step_event`](../cpp/src/two_foot_step_events.hpp) classifies local supports and vertex entries |
| Resolve overlapping step/ray events | Section 4.2's changes; batching is an implementation decision | [`close_changing_range` and `plan_compound_step_event`](../cpp/src/compound_step_events.hpp) expand to surviving after-state extrema and query complete boundary features before resolving a connected patch. Specialized proposals are checked before commit. See the [scoped closure argument](staircase-completeness.md#4-closing-a-simultaneous-changing-range). |
| Query endpoint contacts (private workstream) | Section 4.2, `L(u,e)` and Lemma 12 | [`FixedSupportEndpointIndex`](../cpp/src/endpoint_event_index.hpp): closed nested-ray contacts, including finite edge endpoints and overlaps, with logarithmic successor queries; the sweep separately checks anchored-rectangle feasibility and competing `V(v)`/support/ray events |
| Split a first step through the opposite tip's visibility | Section 4.2, Lemma 12's `V(v)` branch | [`plan_endpoint_split_event`](../cpp/src/endpoint_step_events.hpp) replaces `(L,b)` with `(L,v),(v,b)`; the autonomous driver discovers the visible horizontal contact, separately from `L(u,e)` secondary-ray entry |
| Query continuous visibility (private workstream) | Sections 2 and 4.2, `V(p)` | [`ExactVisibilityRegion`](../cpp/src/exact_visibility.hpp): visible edge portions, radial windows and event-only needle tails, with exact logarithmic point queries |
| Prepare fixed-step events from common visibility | Section 4.2, `C(p,q)` and Lemma 12 | [`ExactCommonVisibility`](../cpp/src/common_visibility.hpp) constructs the common boundary inside the closed diameter disk; [`FixedStepEventIndex`](../cpp/src/fixed_step_event_index.hpp) caches its fixed-step event projection, used by the autonomous sweep; slower preparation and guarded forward queries are documented in the [coverage argument](event-engine.md#common-visibility-and-fixed-step-event-queries) |
| Discover source-ray changes and splice the affected range (private workstream) | Section 4.2, Figure 3(e--f), Lemmas 10--12 | [`SourceRayIndex`](../cpp/src/source_ray_events.hpp) covers first-exit ownership and visible ray contacts; [`plan_down_ray_shift` / `plan_left_ray_shift`](../cpp/src/ray_step_events.hpp) handle isolated contraction/expansion, including tip entry/removal and [two-foot ranges](event-engine.md#ray-shift-ranges-spanning-both-feet). The [left-ray helper](event-engine.md#isolated-left-ray-prefix-expansion) refines the event construction for one-sided geometry; not all shift/compound branches are covered. |
| Follow the staircase consumers | Sections 4--6 | [`maintained_families.hpp`](../cpp/src/maintained_families.hpp), then the B1/B2/C-D-E consumers it owns |
| Follow the executable search | Sections 3--7 | [`solve_maintained()`](../cpp/src/maintained_solver.hpp), [`largest_rectangle.cpp`](../cpp/src/largest_rectangle.cpp), and the [inspection API](../src/projectmir/rectangles.py) |
| Check claims against evidence | Lemmas 7--25 and Theorems 1--2 | [Verification methodology](verification.md) and the [native tests](../cpp/tests/test_rectangles.cpp) |

## Notation and definitions

The paper rotates the coordinate system while keeping the polygon stationary.
The implementation stores world coordinates and converts to the paper's
`C_theta` coordinates with `rotate(point, -theta)`.

| Paper term or notation | Meaning | Executable representation |
|---|---|---|
| `P` | The containing simple polygon, possibly with holes in Section 8 | [`Polygon`](../cpp/include/projectmir/rectangles.hpp): one outer `Ring` plus hole rings; Python accepts a Shapely `Polygon` |
| `R` | Set of all rectangles contained in `P` | Not materialized; feasibility is decided by [`rectangle_in_polygon()`](../cpp/src/geometry.cpp) |
| `mu(R)` | Rectangle area | [`Rectangle::area`](../cpp/include/projectmir/rectangles.hpp); computed as width times height |
| `C_theta` | Axes rotated counterclockwise by `theta` | Exact local coordinates `(x+t*y, y-t*x)` per quarter-turn chart `t = tan(theta - q*pi/2)`; `rotate(p,-angle)` in visualisation snapshots |
| `eta(p)`, `lambda(p)`, `delta(p)` | Left, right, and downward rays from `p` in `C_theta` | Direction vectors passed to [`RayShootingIndex::shoot()`](../cpp/src/paper_structures.cpp) |
| `eta-bar(p)`, `lambda-bar(p)`, `delta-bar(p)` | The corresponding ray feet | `Staircase::left_foot` and `Staircase::down_foot` store the left and down feet for that orientation; the perpendicular staircase supplies the relabelled directions, but there is no separately named `right_foot` field |
| `V(p)` | Continuous visibility region of `p` | Public [`VisibilityRegion`](../cpp/include/projectmir/paper_structures.hpp) remains a reduced visible-vertex model. Private [`ExactVisibilityRegion`](../cpp/src/exact_visibility.hpp) represents the continuous closed region, including holes and tangent needles; see its [coverage contract](event-engine.md#continuous-visibility-not-just-visible-vertices). |
| reflex vertex | A polygon vertex with interior angle greater than pi | [`is_reflex()`](../cpp/src/geometry.cpp); reversed hole winding makes a hole corner reflex with respect to the free polygon domain |
| `cc` | Corner-contact: a rectangle corner on the polygon boundary | `ContactSignature::corner`; detailed output is `ContactKind::corner_on_boundary` or `corner_at_convex_vertex` |
| `sc` | Side-contact: a reflex vertex in the relative interior of a rectangle side | `ContactSignature::side`; detailed output is `ContactKind::side_at_reflex_vertex` |
| DS | *Determining set of contacts* (Definition 4) | The staircase consumers' contact records (for example `ExactB1Contacts`, `ExactB2Contacts`, `PaperContacts`) record directed polygon-feature roles. [`ContactSignature`](../cpp/src/internal.hpp) and [`matches()`](../cpp/src/geometry.cpp) classify a realized rectangle. “Double staircase” is always written out here to avoid confusion with DS. |
| `Gamma_theta(Z)` | Largest aligned rectangle satisfying DS `Z` | The family evaluators eliminate `Z`'s contact rows exactly; with three contacts the remaining free coordinate is optimized in closed form ([`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp)). |
| feasible orientation | `Gamma_theta(Z)` is contained in `P` | [`rectangle_in_polygon()`](../cpp/src/geometry.cpp), followed by `contacts()` and `matches()` |
| LMR | Local maximum rectangle | No proof-carrying C++ type. The generators emit every MC/BC candidate of their supplied determining sets (a superset of the LMRs); exact containment and classification filter them. |
| MC / BC | Maximal / breaking configuration | Roots of the rational area derivative / roots after substituting an additional contact equation; see [the implementation](#maximal-and-breaking-configurations). |

`DS` in the paper never means double staircase. A double staircase is the
ordered pair `(S_theta(u), S_(theta + pi/2)(u))`.

### Terminology policy

- *Largest rectangle* means maximum-area contained rectangle, matching the
  paper; it does not mean maximum perimeter or maximum width.
- *Contained* includes boundary contact. The code uses `in_polygon` and
  `covered` for this closed-set relation rather than the stricter word
  “inside”.
- The paper's abbreviations `cc`, `sc`, DS, LMR, MC, and BC are used in this
  guide when discussing proofs. Public APIs spell out contact kinds and call
  numerical search outputs *candidates*.
- `theta` denotes the paper-axis orientation. Python result orientation follows
  the rectangle's longer side modulo pi, or modulo pi/2 for a square.
- A *type* in rectangle results means one of the canonical letters A--F.
  The separate C++ staircase study API uses `StaircaseContactSubtype` for
  proposed B1/B2/C1--C3/D1--D2/E1--E3 determining sets.

## Extremal rectangle Types A--F

Section 2.2 and Figure 1 classify determining sets. Rectangle results expose
the canonical letter; the staircase extractor additionally names subtypes.
Extra contacts mean one
geometric rectangle can satisfy several canonical predicates and therefore
appear under several types during inspection.

Rectangle sides and corners are indexed counterclockwise. Side `i` begins at
corner `i`; `opp(i) = (i + 2) mod 4`.

| Type | Paper's determining contacts | Current canonical predicate | Search entry point |
|---|---|---|---|
| A | Exactly two opposite ccs at convex vertices | Opposite `corner_at_convex_vertex` flags | [`visit_exact_type_a()`](../cpp/src/maintained_solver.hpp) |
| B | scs on the two sides incident to one corner; the remaining B1--B3 contacts distinguish subtypes | Two adjacent `side` flags, plus either both opposite-side scs or a cc at the opposite corner | [`largest_type_b()`](../cpp/src/largest_rectangle.cpp) |
| C | ccs at opposite corners and an sc on a side incident to one of them; C2/C3 add an sc | Opposite `corner` flags and at least one incident `side` flag | [`largest_type_c()`](../cpp/src/largest_rectangle.cpp) |
| D | An sc on side `e`, ccs at both endpoints of `e`, and the D1/D2 additional cc or opposite sc | `side[e]`, both endpoint `corner` flags, and an additional cc on another corner or `side[opp(e)]` | [`largest_type_d()`](../cpp/src/largest_rectangle.cpp) |
| E | An sc on `e` and ccs at both endpoints of the opposite side; E2/E3 add a contact | `side[e]` and both opposite-side endpoint `corner` flags; additional contacts do not change the canonical label | [`largest_type_e()`](../cpp/src/largest_rectangle.cpp) |
| F | F1 has ccs at three corners; F2 has all four | At least three `corner` flags | [`largest_type_f()`](../cpp/src/largest_rectangle.cpp) |

The predicates live together in [`matches()`](../cpp/src/geometry.cpp), making
the canonical classification auditable independently of candidate generation.
[`classify_maintained_candidate()`](../cpp/src/maintained_solver.hpp) computes
the signature exactly from realized contacts and records public witnesses
containing the rectangle feature, polygon ring, polygon edge or vertex.

### Type A: close correspondence

Lemma 5 explains why an otherwise unsupported pair of opposite corner contacts
must lie at convex polygon vertices. Lemma 7 proves that every Type-A LMR is a
square. The executable path follows those observations directly:

1. [`normalized_polygon()`](../cpp/src/geometry.cpp) cleans and orients the ring.
2. [`visit_exact_type_a()`](../cpp/src/maintained_solver.hpp) takes every pair of
   convex vertices and constructs, in exact rationals, the unique square having
   that pair as a diagonal.
3. `candidate_contained()` decides containment exactly (after an interval
   filter that can only prove infeasibility), so a square is never accepted
   merely because the area outside the polygon is small.
4. Each contained square enters the exact classification and reduction.

This is the same finite candidate family as Lemmas 7--8, but the containment
test and resulting complexity differ from the paper's visibility and
`O(log n)` ray-shooting method.

### Types B--F: maintained staircases and supplied families

1. For every reflex source and every interval in which it can be a top side
   contact, one exact double staircase is swept over the rotation.
2. The B1, B2 and C/D/E consumers open and close determining-set lifetimes at
   its topology events and at visibility/relationship events.
3. Each closed lifetime's family is solved exactly: area extrema (maximal
   configurations), feasibility incidences and finite-endpoint branches
   (breaking configurations), and singular orientations.
4. B3 and F are separate procedures (journal Sections 4.6 and 7).
5. Every candidate is tested for exact containment and classified by its
   realized contacts; all enabled types see the same signature.

Every requested B--F class runs all B--F producers, since some breaking
configurations are owned by another type's producer. Output masks filter
realized labels, not producers.

## Staircases and double staircases

Section 4.1 defines `S_theta(u)` as the lower-left feasibility frontier for
axis-aligned rectangles having `u` and a frontier point as opposite corners.
[`staircase()`](../cpp/src/paper_structures.cpp) constructs that frontier at one
fixed orientation.

| Paper concept | C++ representation | Construction detail |
|---|---|---|
| `S_theta(u)` | [`Staircase`](../cpp/include/projectmir/paper_structures.hpp) | Rotate into `C_theta`, find ray feet, sweep vertex y-levels, and maintain the running maximum of the first-left boundary intersection |
| extremal vertex | `StaircaseVertex` with kind `ray_foot`, `polygon_vertex`, or `tip` | Topological references use `VertexRef` so outer and hole rings remain distinguishable |
| tip | `StaircaseVertexKind::tip` and `is_tip` | A reflex polygon vertex on the frontier |
| hinge | `StaircaseVertexKind::hinge` | Interior meeting point of horizontal and vertical links |
| oblique segment | `StaircaseSegmentKind::oblique` with `boundary_edge` | A portion of an actual polygon edge on the frontier |
| step `(a,b)` | `StaircaseStep` | Portion between consecutive extremal vertices; records an optional oblique edge and whether endpoints are tips |
| double staircase of `u` | [`DoubleStaircase`](../cpp/include/projectmir/paper_structures.hpp) | `double_staircase()` returns `S_theta(u)` and `S_(theta + pi/2)(u)` |

The implementation uses an equivalent frontier invariant: at local height
`y`, let `L(y)` be the first polygon-boundary intersection encountered to the
left of the vertical ray through `u`. The frontier x-coordinate is the running
maximum of `L(t)` from `y` to `u_y`. Changes of the active boundary edge create
vertical, horizontal, or oblique links. This formulation naturally includes
hole boundaries.

The data structures are public for study:

```python
from projectmir import double_staircase, event_map, staircase

frontier = staircase(polygon, source_vertex=4, orientation=0.2)
pair = double_staircase(polygon, source_vertex=4, orientation=0.2)
events = event_map(polygon)
```

The [visualisation guide](visualization.md) explains the rendering vocabulary,
and [`staircase_viewer.py`](../examples/staircase_viewer.py) samples the native
structures over a quarter-turn.

## Events, event maps, and queues

Sections 4.2--4.3 describe kinetic maintenance while `C_theta` rotates.
ProjectMIR uses the same four event names:

| Paper event | `EventKind` | Meaning in the implementation |
|---|---|---|
| step event | `step` | A merge/split alignment or a hinge/oblique transition candidate |
| ray event | `ray` | A source ray becomes aligned with a visible polygon vertex |
| shift event | `shift` | Candidate insertion/deletion associated with a ray event |
| double-staircase event | `double_staircase` | Visible tips in the two perpendicular staircases become axis-aligned |

[`EventMap::EventMap`](../cpp/src/paper_structures.cpp) builds static event
records from visibility-filtered vertex alignments and intersections with the
Thales circle having a relevant vertex pair as diameter. These circle
intersections are the executable counterparts of the paper's `C(p,q)` and
`L(p,e)` event ingredients. An `Event` stores its canonical orientation,
reflex source, participating vertex or edge references, and an optional
geometric witness. `queue_for()` filters and orders those records for one
reflex source.

Angles are canonicalized to `[0, pi/2)` because an unoriented rectangle is
unchanged when its axes are swapped. A directed staircase is not itself
quarter-turn periodic. The event sweep lifts canonical events through all four
quadrants; keeping just one quarter-turn would miss directed contact roles.

### Static snapshots versus kinetic maintenance

Lemmas 10--13 analyze a balanced-tree staircase that is updated at every event.
The solver's `MovingStaircaseState` maintains an AVL chain and live
certificate queue; its [scoped full-rotation argument](staircase-completeness.md)
uses conservative step-validity certificates and stable-anchor range closure.
Some event queries are not yet paper-optimal. See the
[component map](staircase-code-map.md) for status labels.

The public `paper_structures.hpp` objects are different: `EventMap` is a static
floating-point catalogue and `staircase()` reconstructs a complete snapshot
for a requested angle. They exist for visualisation and experiments, accept
holes, and are not used by the solver.

## Maximal and breaking configurations

Section 2.3 introduces a maximal configuration (MC), a breaking configuration
(BC), and Lemma 6: an LMR satisfying a determining set is in one of those
configurations. Sections 4--7 derive constant-size area functions and use event
interval endpoints to enumerate them exhaustively.

ProjectMIR solves each supplied determining set in one exact, uniform
formulation rather than separate handwritten trigonometric formulas per
subtype:

| Mathematical operation | Implementation |
|---|---|
| Construct a family from contacts | Contact rows in the chart `t = tan(theta - q*pi/2)`, eliminated exactly in [`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp) (and the B1/B2/B3 evaluators) |
| Find orientation extrema | Exact real roots of the rational area derivative numerator |
| Add a boundary contact | Exact roots of every polygon incidence on the family curve |
| Handle singular orientations | Roots of pivot certificates, then an exact fixed-angle incidence recursion that closes rank-deficient and flat families |
| Check finite geometry | Exact realization of the family's contacts and exact containment |
| Retain and inspect | Exact classification, ranking and per-type deduplication |

A necessary local-support condition for corner contacts removes inadmissible
orientations before any family algebra; it is an exactly decided filter, not
a completeness-critical assumption. See the [algorithm notes](algorithm.md).

## Major executable stages

```text
Python/Shapely input
        |
        v
validate geometry and copy the ring               rectangles.py
        |
        v
clean, orient, validate; check solver scope       geometry.cpp, maintained_solver.hpp
        |
        +---------------- Type A ------------------------------+
        |  convex pairs -> exact diagonal squares               |
        +---------------- Types B1/B2/C/D/E --------------------+
        |  per reflex source: exact double staircase sweep      |
        |  -> lifetimes -> exact family extrema / BCs           |
        +---------------- Types B3 and F -----------------------+
        |  separate paper procedures, exact family algebra      |
        +------------------------+------------------------------+
                                 v
        exact containment, classification, ranking, deduplication
                                 |
                                 v
        round to doubles; attach contacts and measurements     maintained_solver.cpp, rectangles.py
```

More precisely:

1. [`_validated_polygon()`](../src/projectmir/rectangles.py) accepts Shapely or
   coordinate input and rejects empty, invalid, non-finite, or zero-area data.
2. [`normalized_polygon()`](../cpp/src/geometry.cpp) removes exact adjacent
   duplicate/collinear vertices, normalizes winding, and enforces a simple
   ring; `validate_maintained_scope()` rejects holes. Collinear vertices are
   accepted.
3. [`solve_maintained()`](../cpp/src/maintained_solver.hpp) runs Type A, the
   shared staircase consumers, B3 and F for the requested types.
4. Every candidate is tested for exact containment, classified by its realized
   contacts, ranked by exact area and deduplicated per type by exact geometry.
5. [`maintained_search()`](../cpp/src/maintained_solver.cpp) rounds the results
   to doubles, and [`_measurement()`](../src/projectmir/rectangles.py) returns
   Shapely geometry, area, dimensions, centre, orientation and `RectangleType`.

## Lemma and theorem map

“Implemented” below means the code directly realizes the stated geometric
idea. Exact arithmetic removes numerical doubt; it does not by itself make the
implementation a formal proof.

| Paper item | Role in the paper | Code relationship |
|---|---|---|
| Lemma 3 | The set of contained rectangles is compact, so a largest rectangle exists | Mathematical foundation only; no compact-set representation. Input boundedness and candidate feasibility are operational preconditions. |
| Definition 4 | Determining set of contacts | Directed staircase sets and algebraic equation bases record feature roles; realized candidates are classified by `ContactSignature` and reported with `RectangleContact` witnesses. |
| Lemma 5 | An otherwise isolated opposite-cc pair must be at convex vertices | Encoded in the Type-A predicate and convex-vertex pairs. |
| Lemma 6 | Every LMR for a DS is in an MC or BC | Each supplied family's exact area extrema and incidence boundaries are evaluated. |
| Lemma 7 | Every Type-A LMR is a square | Directly implemented by `visit_exact_type_a()`. |
| Lemma 8 | Enumerate visible convex-vertex pairs and test their squares | Same candidate family; exact whole-polygon containment replaces the paper's visibility lists and logarithmic ray queries. |
| Lemmas 9--10 | Behavior of oblique edges and `O(n^2)` staircase events | Event kinds and oblique topology are represented and tested; the amortized kinetic proof is not used as an implementation bound. |
| Lemma 11 | Build the paper event map | `EventMap` represents visibility alignments and circle/edge witnesses, but is a compact static counterpart rather than every full region/list from the proof. |
| Lemmas 12--13 | Maintain one/all staircases through rotation | Exact maintained double staircases with local updates and conservative validity certificates; some queries are not yet paper-optimal. |
| Lemmas 14--17 | Type-B1/B2/B3 LMRs and bounds | B1/B2 lifetimes from the maintained sweep, B3 by its separate procedure, all with exact family evaluation. The paper's bound is not yet attained. |
| Lemmas 18--19 | Correctness and bounds for Types C and D | C/D lifetimes from the maintained sweep, exact family evaluation. |
| Lemmas 20--21 | Correctness and bounds for Type E | E lifetimes and relation routes from the maintained sweep, exact family evaluation. |
| Lemmas 22--25 | Reduce Type F to edge-pair/triplet alignment events | F families are discovered at vertex-alignment and nested-ray events; each is evaluated exactly over a full turn rather than only at its events. |
| Section 8 | Extend the algorithm to holes | Not supported: the solver rejects holes. |
| Theorem 1 | Exact `O(n^3 log n)` algorithm for polygons, possibly with holes | The six-type decomposition is mirrored and exact for hole-free general-position input; the asymptotic bound is not yet attained. |
| Theorem 2 | Exact `O(n^3)` convex-polygon algorithm | Type A and Type F remain relevant for convex inputs, but the specialized rotating-ray implementation is not present. |

## Public APIs by level

| Audience | Python API | Paper knowledge required |
|---|---|---|
| Normal user | `find_largest_rectangle()` | None |
| Geometry-only user | `largest_rectangle()` | None |
| Contact-class experiment | `find_largest_rectangle_of_type()`, `find_largest_rectangles_by_type()` | Types A--F |
| Candidate inspection | `inspect_extremal_rectangles()` | Contacts and determining sets |
| Shared algorithm profiling | `profile_combined_rectangle_search()` | Shared counters versus per-type result counts |
| Isolated type comparison | `profile_rectangle_search()` | Independent runs repeat shared work |
| Paper-structure study | `staircase()`, `double_staircase()`, `event_map()` | Sections 4.1--4.3 |

The Python adapters are in [`rectangles.py`](../src/projectmir/rectangles.py)
and [`staircases.py`](../src/projectmir/staircases.py); their pybind11 boundary
is [`python_bindings.cpp`](../cpp/src/python_bindings.cpp).

## Source map

| File | Responsibility |
|---|---|
| [`rectangles.hpp`](../cpp/include/projectmir/rectangles.hpp) | Public polygon, rectangle, contact, type, solution, and profiling models |
| [`paper_structures.hpp`](../cpp/include/projectmir/paper_structures.hpp) | Public ray, visibility, staircase, double-staircase, event, and queue models |
| [`geometry.cpp`](../cpp/src/geometry.cpp) | Normalization, exact topology validation, floating-point predicates for the paper structures, and canonical type matching |
| [`paper_structures.cpp`](../cpp/src/paper_structures.cpp) | Visualisation ray index, reduced visibility, fixed-angle staircase construction, and static event map |
| [`event_angle.hpp`](../cpp/src/event_angle.hpp), [`quadratic_value.hpp`](../cpp/src/quadratic_value.hpp) | Exact algebraic numbers, orientations and field arithmetic |
| [`autonomous_staircase_sweep.hpp`](../cpp/src/autonomous_staircase_sweep.hpp) | The exact maintained double staircase over a full rotation |
| [`maintained_families.hpp`](../cpp/src/maintained_families.hpp) | One sweep shared by the B1, B2 and C/D/E consumers |
| [`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp) | Exact C/D/E/F family algebra, admissibility filters and singular-angle closure |
| [`exact_b3.hpp`](../cpp/src/exact_b3.hpp), [`paper_f.hpp`](../cpp/src/paper_f.hpp) | The separate B3 and F procedures |
| [`algebraic_rectangle.hpp`](../cpp/src/algebraic_rectangle.hpp) | Exact containment, its interval filter and maximum-only branch and bound |
| [`maintained_solver.hpp`](../cpp/src/maintained_solver.hpp), [`maintained_solver.cpp`](../cpp/src/maintained_solver.cpp) | Type A, exact classification/ranking/deduplication, and conversion to doubles |
| [`largest_rectangle.cpp`](../cpp/src/largest_rectangle.cpp) | Public entry points, enabled-type selection, inspection, and shared/isolated profiles |
| [`rectangles.py`](../src/projectmir/rectangles.py) | High-level Shapely API and research result models |
| [`staircases.py`](../src/projectmir/staircases.py) | Paper-structure adapters and animated trace generation |
| [`visualization.py`](../src/projectmir/visualization.py) | Candidate contacts and staircase explanations |

## Verification trail

- [`cpp/tests/test_rectangles.cpp`](../cpp/tests/test_rectangles.cpp) compares
  visualisation ray shooting with brute force, checks visibility, staircases and
  event ordering, and the exact solver's public API, contacts and profiling.
- [`cpp/tests/test_maintained_solver.cpp`](../cpp/tests/test_maintained_solver.cpp)
  and the `maintained_*`, `exact_*` and `paper_generators` suites check the
  exact producers and their combination.
- [`tests/test_staircases.py`](../tests/test_staircases.py) tests the public
  staircase invariant, hole discontinuities, double staircases, all four event
  kinds, and the self-contained trace.
- [`cpp/tests/test_input_validation.cpp`](../cpp/tests/test_input_validation.cpp)
  checks strict native ring topology and valid sub-tolerance gaps.
- [`tests/test_correctness.py`](../tests/test_correctness.py) checks exact
  constructed optima, the independent oracle, candidate containment, contact
  witnesses, and geometric transformations.
- [`examples/concave_study.py`](../examples/concave_study.py) and
  [`examples/staircase_viewer.py`](../examples/staircase_viewer.py) turn the
  internal structures into report-ready visual evidence.

For exactness, complexity and benchmark methodology, continue with
[Algorithm and implementation notes](algorithm.md) and
[Verification and experimental methodology](verification.md).
