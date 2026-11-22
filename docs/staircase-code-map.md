# Moving double staircase: design-to-code map

This is the current component map, not a completeness claim by itself. Read
this before the chronological detail in [event-engine.md](event-engine.md).
Scoped staircase maintenance and the private maintained B1 consumer are
implemented. [B1 lifetimes and coverage](maintained-b1.md), [B2/B3](maintained-b2-b3.md)
and [the remaining paper-derived generators](paper-generators.md) record
old-state emission, exact evaluation, visibility histories, cross-source routing
and separate B3/F procedures. The [combined A–F backend](candidate-coverage.md)
shares topology between the consumers and is the library's only solver: every
public max/inspection/type/profile API uses it. Holes and collinear input are
rejected rather than answered approximately.

Subsequent implementation adds the [full-rotation coverage argument](staircase-completeness.md):
conservative active-step validity certificates, expansion to surviving range
anchors, and checked replacement proposals. Its scope is the hole-free,
general-position active-interval lifecycle. The slower `V/C/L` query-guard
review is now an optimization obligation rather than the sole coverage basis.

## Local sources and bounded journal reconciliation

Both supplied PDFs are now available locally:

- [2019 full manuscript](<1910.08686v1 (1).pdf>), 19 pages.
- [2021 journal article](Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf), 18 pages.

The initial audit checked Sections 4.1--4.4: manuscript pp. 5--10 and journal
pp. 6--10. The [generator implementation](paper-generators.md) subsequently
checked journal Sections 4.5--7, pp. 10--16. The maximum-perimeter extension
remains outside this maximum-area implementation. Existing code/document
lemma numbers remain manuscript numbers unless explicitly marked journal.

| Concept | Manuscript | Journal |
|---|---|---|
| Staircase, extremal vertices, tips, hinges and steps | Section 4.1; Figure 3 | Section 4.1; Figure 4 |
| Oblique-edge disappearance and event count | Lemmas 9--10 | Lemmas 6--7 |
| `V/C/L` event-map construction | Lemma 11 | Lemma 8 |
| Maintained single staircase and ray splices | Lemma 12 | Lemma 9 |
| All-source staircase bound | Lemma 13 | Lemma 10 |
| Paired chains and horizontal alignment events | Section 4.3 | Section 4.3 |
| `f(t)`, B1 lifetimes and evaluation | Section 4.4; Lemmas 14--15 | Section 4.4; Lemmas 11--12 |

The journal retains the same core maintenance procedure. In particular, its
Lemma 9 still distinguishes interior `C(a,b)` queries from endpoint `L(u,e)`
and `V(v)` queries, and describes the helper-chain splice for a left-ray event.
It does not add a general equal-time range-closure protocol that would resolve
G2/G3 below. The journal also makes two details clearer: hinges are in the
polygon's **interior**, and the diameter-circle/edge marks in Lemma 8 use
intersection (`cap`), where the manuscript's Lemma 11 displays a union sign.
The implementation's circle/edge incidence construction already uses
intersection. These observations do not certify our live guards or updates.

## Labels and scope

- **Necessary:** required by the current maintained design, or by an existing
  public API that must keep working. This is a role, not a correctness seal.
- **Duplicated:** overlapping responsibility in more than one execution path.
  It does not mean the implementations are interchangeable or safe to delete.
- **Experimental:** private integration, test/reference machinery, or a future
  consumer that is not the public solver. It can also be necessary.
- **Unsupported:** a missing behavior or unestablished guarantee. This labels
  an obligation, not a directory of code to remove.

The completed topology milestone covers two-chain maintenance over the source's
active intervals for a canonical hole-free polygon under the coverage argument's
general-position assumptions, including simultaneous events. Holes and the
broader rectangle-degeneracy contract remain separate gates.

## Two execution paths, not two competing implementations to finish

The former floating-point contact enumerator (`contact_enumeration.cpp`,
`staircase_sweep.cpp`, `staircase_contacts.cpp`) has been removed; the
maintained solver is the only solver.

```text
SOLVER (all public APIs)
source_active_intervals.hpp -> AutonomousStaircaseSweep
  -> discovery: source rays + fixed-step C/V + endpoint L/V + alignments
  -> equal-time planning: local handlers / compound patches
  -> MovingStaircaseState + LiveCertificateQueue
  -> replacement discoveries, exact-event traces, f(t) queries
  -> maintained_b1.hpp: step/tip/f lifetimes, closed contacts, interval evaluation
  -> maintained_b2.hpp: f/g and ray-foot histories, visibility BCs
  -> maintained_cde.hpp: C/D dependencies, E pairing and cross-source routes
  -> exact_b3.hpp / paper_f.hpp: separate paper procedures
     [composed by maintained_solver.hpp; installed opt-in public dispatch]

REFERENCE / AUDIT (retain for regression checks)
exact_event_catalogue.hpp -> exact_topology_sweep.hpp -> EventEngine
  -> exact_b1_contacts.hpp / event_b1_contacts.hpp
  -> exact_b1_optimization.hpp
     [snapshot-driven evidence, not autonomous discovery]
```

`maintained_families.hpp` composes all active intervals and consumers;
`maintained_solver.hpp/.cpp` adds exact A/B3/F, reduction and public conversion.
The reference path is not an
independent proof of correctness: several paths share geometry and arithmetic.

## Necessary components of the maintained design

All implementation paths below are relative to `cpp/src/`.

| Design responsibility | Existing component | Label and decision |
|---|---|---|
| Overall next-event selection and transaction | [`autonomous_staircase_sweep.hpp`](../cpp/src/autonomous_staircase_sweep.hpp), `AutonomousStaircaseSweep::{discover,advance}` | **Necessary, experimental.** Single maintained integration owner, with scoped topology coverage. The pre-commit callback lets B1 evaluate old families before mutation. |
| Ordered extremal vertices/steps and generation-aware certificates | [`moving_staircase_state.hpp`](../cpp/src/moving_staircase_state.hpp), `MovingStaircaseState`, `LiveCertificateQueue` | **Necessary.** Maintained AVL order and live queue, not a snapshot loop. Keep. |
| Source tangent intervals and activation/deactivation | [`source_active_intervals.hpp`](../cpp/src/source_active_intervals.hpp) | **Necessary.** Defines when both chains serve the source's top-contact role. Keep boundary handling distinct from ordinary events. |
| First-exit geometry and source-ray ownership/contact events | [`source_ray_geometry.hpp`](../cpp/src/source_ray_geometry.hpp), [`source_ray_events.hpp`](../cpp/src/source_ray_events.hpp) | **Necessary.** Before/at/after ray states; not rectangle enumeration. Preprocessing is intentionally slower than the paper. |
| Continuous visibility `V`, common-visibility/disk structure `C` | [`exact_visibility.hpp`](../cpp/src/exact_visibility.hpp), [`common_visibility.hpp`](../cpp/src/common_visibility.hpp) | **Necessary.** These are geometric query data, not substitutes for live-step guards. |
| Fixed-endpoint next-step candidates | [`fixed_step_event_index.hpp`](../cpp/src/fixed_step_event_index.hpp), `FixedStepEventIndex` | **Necessary.** Cached projection reused across generations; live admissibility remains in `discover`. |
| Complete active-step lifetime | `AutonomousStaircaseSweep::discover`; `ray_proposal_feasible` in `compound_step_events.hpp` | **Necessary for current completeness argument.** Unfiltered active-step incidence roots and exact after-validity checks supplement the faster proposals. No snapshot construction; the paper's query bound is not claimed. |
| Moving-foot nested-ray contacts `L` | [`endpoint_event_index.hpp`](../cpp/src/endpoint_event_index.hpp), `FixedSupportEndpointIndex` | **Necessary.** Closed nested-ray visibility, not whole anchored-rectangle feasibility. Empty `L` does not rule out `V`, hinge or ray events. |
| Fixed-vertex step merges/splits and oblique transitions | [`interior_step_events.hpp`](../cpp/src/interior_step_events.hpp) | **Necessary.** Local geometry planners, including merge/split runs; not event discovery. |
| One-foot and two-foot step changes | [`endpoint_geometry.hpp`](../cpp/src/endpoint_geometry.hpp), [`endpoint_step_events.hpp`](../cpp/src/endpoint_step_events.hpp), [`two_foot_step_events.hpp`](../cpp/src/two_foot_step_events.hpp) | **Necessary.** Different endpoint formulas, not three algorithms for the same input state. |
| Ray-event splices and associated shifts | [`ray_step_geometry.hpp`](../cpp/src/ray_step_geometry.hpp), [`ray_step_events.hpp`](../cpp/src/ray_step_events.hpp), [`ray_shift_helper.hpp`](../cpp/src/ray_shift_helper.hpp) | **Necessary.** Helper construction is for a ray splice; it is not whole-chain regeneration at every ordinary event. |
| Interacting equal-time changes and closed-event geometry | [`compound_step_events.hpp`](../cpp/src/compound_step_events.hpp), `close_changing_range`, `plan_compound_step_event`, `closed_staircase_patch` | **Necessary, experimental.** Expands to surviving extrema before grouping ranges; queries every boundary feature in the resulting box. Closed patches also supply requested interval-boundary geometry. |
| Cross-chain alignments and opposite-step lookup | [`double_staircase_events.hpp`](../cpp/src/double_staircase_events.hpp), `AutonomousStaircaseSweep::f` | **Necessary.** Distinct from single-chain topology changes. B1 tracks relation histories, including alignment-only changes. |
| Maintained B1 family lifetimes and evaluation | [`maintained_b1.hpp`](../cpp/src/maintained_b1.hpp) | **Necessary, experimental.** Private all-source full-turn B1 driver. Reuses exact algebra, processes symmetric owners and feasibility-boundary incidences conservatively; no paper complexity claim. |
| B2 visibility-edge histories and BCs | [`maintained_b2.hpp`](../cpp/src/maintained_b2.hpp), [`exact_b2_optimization.hpp`](../cpp/src/exact_b2_optimization.hpp) | **Necessary, experimental.** Merges live-tip first-exit changes with topology keys; three producer forms and reflection; exact visibility-boundary candidates. |
| C/D/E event-dependent families | [`maintained_cde.hpp`](../cpp/src/maintained_cde.hpp) | **Necessary, experimental.** Root/foot/step lifetimes, endpoint-adjacent D families, E incidence-selected oblique pairs and pre-discovered cross-source routes. |
| Separate B3 and F procedures | [`exact_b3.hpp`](../cpp/src/exact_b3.hpp), [`paper_f.hpp`](../cpp/src/paper_f.hpp) | **Necessary, experimental.** Prescribed B3 triplets; F pair/triplet loss events over all vertices, including convex ones. |
| Contact-set algebra and BC ownership | [`exact_paper_family.hpp`](../cpp/src/exact_paper_family.hpp), [`paper_rays.hpp`](../cpp/src/paper_rays.hpp) | **Necessary, experimental.** Exact supplied-family curves, finite endpoint/singular branches, closed ray prefixes and realized-contact classification for D/E/F shared BCs. |
| Frontier construction shared across number domains | [`staircase_frontier.hpp`](../cpp/src/staircase_frontier.hpp) | **Necessary.** Shared geometric construction, not an event scheduler. Keep one implementation. |
| Rational startup / exact snapshots | [`exact_staircase.hpp`](../cpp/src/exact_staircase.hpp) | **Necessary, also audit-used.** Removing it as “test code” would break regular initialization. |
| One-sided startup | [`germ_staircase.hpp`](../cpp/src/germ_staircase.hpp), `initial_staircase_after` | **Necessary.** Constructs the right-limit initial topology without a sampled angle; does not perform ordinary updates or closed-event patch construction. |
| Exact directions, equations, root ordering and side signs | [`event_angle.hpp`](../cpp/src/event_angle.hpp), [`event_equations.hpp`](../cpp/src/event_equations.hpp), [`exact_polynomial.hpp`](../cpp/src/exact_polynomial.hpp), [`quadratic_value.hpp`](../cpp/src/quadratic_value.hpp), [`event_germ.hpp`](../cpp/src/event_germ.hpp) | **Necessary.** Distinct numeric roles: event keys, values at keys, and one-sided signs. Do not merge them merely to reduce file count. |
| Exact geometric predicates and containment | [`event_geometry.hpp`](../cpp/src/event_geometry.hpp), [`algebraic_rectangle.hpp`](../cpp/src/algebraic_rectangle.hpp) | **Necessary/shared verification.** Rational primitives versus algebraic coordinates are intentional. Containment is a guard, not an event-completeness proof. |

## Duplication and experiments: retain or consolidate?

| Components | Classification | Bounded decision |
|---|---|---|
| `EventEngine` in [`event_engine.hpp`](../cpp/src/event_engine.hpp) versus `MovingStaircaseState` / `LiveCertificateQueue` | **Duplicated transaction responsibility; experimental reference versus maintained state.** | Keep the reference tests. `event_engine.hpp` also owns shared endpoint, step, rewrite and certificate types plus validation helpers used by the maintained path. Including that header does **not** mean the moving driver runs `EventEngine` or its closure protocol. A future shared-types extraction is reasonable, but is not needed to settle geometric closure. |
| Public [`paper_structures.cpp`](../cpp/src/paper_structures.cpp) versus exact maintenance | **Floating-point visualisation structures.** | Used only by the Python staircase/visualisation APIs, never by the solver. The public static `EventMap` is not the complete `V/C/L` query layer. |
| [`exact_event_catalogue.hpp`](../cpp/src/exact_event_catalogue.hpp), [`exact_topology_sweep.hpp`](../cpp/src/exact_topology_sweep.hpp) | **Experimental audit path; duplicated traversal by reconstruction.** | Freeze as evidence. The catalogue is not complete for general moving-foot cubic events. Never use its passing results as a completeness certificate or silently install it as a fallback. |
| [`algebraic_staircase.hpp`](../cpp/src/algebraic_staircase.hpp), [`exact_rectangle.hpp`](../cpp/src/exact_rectangle.hpp) | **Experimental verification / candidate support.** | Algebraic snapshots are the closed-event oracle in the autonomous test, not its moving update. Rational rectangle verification supports B1 audit work. Retain without treating these as active scheduler components. |
| [`exact_b1_contacts.hpp`](../cpp/src/exact_b1_contacts.hpp), [`event_b1_contacts.hpp`](../cpp/src/event_b1_contacts.hpp), [`exact_b1_optimization.hpp`](../cpp/src/exact_b1_optimization.hpp) | **Shared B1 types/algebra plus experimental audit discovery.** | The maintained consumer reuses interval evaluation and exact containment. Catalogue/snapshot discovery helpers remain reference tests; they are not invoked by the maintained driver. |
| [`geometry.cpp`](../cpp/src/geometry.cpp), [`internal.hpp`](../cpp/src/internal.hpp), [`largest_rectangle.cpp`](../cpp/src/largest_rectangle.cpp) | **Necessary.** | Normalization and exact topology validation, canonical type matching, and the public entry points over the exact solver. |
| [`python_bindings.cpp`](../cpp/src/python_bindings.cpp), public headers and Python adapters | **Necessary public and study APIs.** | Rectangle APIs call the exact solver. Python's study staircases use the floating-point `paper_structures` path; it is not the maintained scheduler. |

## Tracked obligations and their exact owners

“Open” below means not established, not a demonstrated counterexample on every
such input. Each exclusion in discovery must be justified as impossible,
owned by another handler (with its preconditions met), or still unsupported.

| Gap | Owning code | Required closure |
|---|---|---|
| G1: complete discovery | `AutonomousStaircaseSweep::discover`, fixed/endpoint indexes | The conservative validity certificate supplies the first-change argument for the scoped milestone. Complete logarithmic `V/C/L` guard/query behavior remains an efficiency obligation. |
| G2: complete changing range | `advance` request grouping and `close_changing_range` | Implemented expansion to surviving after-state extrema, followed by overlap merging and a complete boundary query. See the geometric argument and independent undersized-range tests. |
| G3: same-angle completion and event-only contacts | `advance`, `discover(..., false)`, closed patch construction | Complete after-germ patches resolve the connected batch before future discovery; incidence witnesses and closed patches retain singleton contacts. See the scoped coverage argument. |
| G4: mixed endpoint/source contact | `discover_candidates` branch for `witness.source_ray_tie` | Routed to a compound vertex contact, no longer an unresolved stop. Primary support changes remain owned by the source-ray stream. |
| G5: refresh dependencies | `advance`'s replacement/neighbor refresh set; `LiveCertificateQueue` | The coverage argument uses each remote survivor's unchanged endpoint formulas, support and anchored region. New/retired/adjacent steps are refreshed; generations invalidate old certificates. |
| G6: input/lifecycle integration | `maintained_families.hpp`, `maintained_solver.cpp` | Public opt-in all-source solver with mandatory hole-free/general-position validation. Holes and broader input degeneracies remain outside the accepted scope. |
| G7: rectangle-family consumers | `maintained_b1.hpp`, `maintained_b2.hpp`, `maintained_cde.hpp`, `exact_b3.hpp`, `paper_f.hpp`, `maintained_solver.hpp` | Shared histories, exact A–F reduction and dependency-aware output masks are connected. See the 27-panel BC inventory and exceptional branch closure in [candidate coverage](candidate-coverage.md). |

## Reading order and permitted next refactor

1. Read `AutonomousStaircaseSweep::advance` for the whole transaction.
2. Read `discover` for conservative validity certificates, then
   `discover_candidates` for the faster paper-derived proposals.
3. Read the compound range selection and `plan_compound_step_event` together.
4. Consult the ray/query or local-handler implementation only for the obligation
   being reviewed; consult arithmetic only if a predicate requires it.
5. Use [`test_autonomous_staircase_sweep.cpp`](../cpp/tests/test_autonomous_staircase_sweep.cpp)
   for full-interval evidence and local suites for transition evidence.

The full-rotation milestone now has its own [coverage argument](staircase-completeness.md).
Review that argument against the predicates before replacing any conservative
certificate with a faster query. Read the [B1 coverage argument](maintained-b1.md)
alongside the [remaining generators](paper-generators.md): `g(q)`, feasible
visibility domains, E routing and separate F events have their own contracts. Keep the reference sweeps and tests;
do not reorganize headers or delete public paths as part of this integration.
