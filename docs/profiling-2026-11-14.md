# Where the exact solver spends its time (14 November 2026)

Development record. Branch names and commit IDs below refer to the pre-release
history, which is not part of this repository.

Exploratory profiling on branch `exact-bc-mode` (solver code as of `35dc0f0`,
identical to `main` when the test mode is off). No solver code was changed.

## Method

- Tools in `benchmarks/profiling/`, compiled separately at `-O3 -DNDEBUG`
  against the library sources (MSYS2 GCC 16.2.0, Intel i7-1280P, Windows 11):
  - `stage_profile.cpp` reproduces `solve_maintained`, including the
    area-incumbent pruning, with wall-clock timers around each stage. It reaches
    private members of the sweep by `#define private public`, so it is a
    measurement tool only.
  - `f_profile.cpp` splits type F into discovery and per-family certification.
  - `f_detail.cpp` times the steps inside a generated copy of
    `certify_paper_family` (`make_certify_copy.py`, optional `--substeps`).
    Before F runs, it runs types A, the maintained families and B3 untimed, so
    that F sees the same incumbent as in the real solver.
- Corpus: the 23 solvable cases with at most 12 vertices from
  `benchmarks/data/corpus.json`, one run each.
- gprof was tried. With ASLR disabled it records samples, but almost all of
  them land in Boost `cpp_int` / `rational_adaptor` arithmetic, plus profiler
  overhead. That confirms the work is exact rational arithmetic but says
  nothing about which algorithmic step causes it, so manual timers were used.

**Caveat.** Power and thermal state were not controlled. The machine was on
battery for at least part of the session. Re-running G2-radial8 gave 137 s and
then 173 s, and some F-breakdown runs overlapped other jobs (marked in the
JSONL). Absolute times are therefore not comparable across runs. Shares
*within* one run are more robust, but throttling partway through a run could
still skew them.

## Results

### Stages (`stages_2026-11-14.jsonl`; totals agree with earlier full-solver timings, e.g. G1-12 236.6 s vs 235.3 s)

| Stage | Share of total time, all 23 cases (1048 s) |
|---|---|
| Type F (discovery + full-turn certification) | **86 %** |
| C/D/E family evaluation inside the sweep | 7 % |
| B3 | 5 % |
| Staircase construction, advance and certification | 2 % |
| B1, B2, type A, input checks, classification | < 1 % |

F is the largest stage in every case. Its share ranges from 72 % (random
pentagons) to 100 % (convex cases, where nothing else has work to do).

**Implication.** Replacing the certified local staircase maintenance with the
paper's event map could save at most about 2 % of total time on this corpus.
Restricting C/D/E boundary scans to the Figure 2 configurations saved about
5 % (`docs/breaking-configurations-test-mode.md`), which is consistent with
C/D/E taking 7 %.

### Inside type F (`f_detail_2026-11-14.jsonl`)

Discovery is cheap (0.05–0.6 s). The cost is certifying 84–2,203 distinct
families over a full turn. With the incumbent installed, F produced **no** candidate
above the incumbent in 4 of the 7 cases broken down (the six in the JSONL plus the pentagon, whose run was not saved; the
incumbent bound settles 52–86 % of regular branches). Most of F's work
therefore goes into proving that F does not improve on the answer.

Share of F certification time by step:

| Step | G1-12 | radial8 | G1-11 | G1-14 | G1-09 | pentagon |
|---|---|---|---|---|---|---|
| (j) evaluate candidate angles + checks | **52 %** | 9 % | 47 % | 5 % | 36 % | 5 % |
| (k) singular angles (`paper_family_at_event`) | 17 % | **66 %** | 18 % | **61 %** | 29 % | 39 % |
| (h) stationary + incidence roots | 17 % | 3 % | 17 % | 2 % | 10 % | 1 % |
| (a) support cells | 4 % | 6 % | 7 % | 15 % | 9 % | **40 %** |
| (b, f) linear solves | 7 % | 6 % | 8 % | 9 % | 12 % | 8 % |
| (g) incumbent bound | 2 % | 1 % | 2 % | 2 % | 2 % | 1 % |

Inside step (j) on G1-11 (`--substeps`, separate run):
`corner_supports_admit` took 52 % of (j) over 38,583 angles; evaluating the
curve at the algebraic angle took 24 %; `realizes` took 19 % (it rejected 87 %
of the angles it tested); the area-versus-incumbent check took 4 %; exact
polygon containment took **0.3 %**.

## Findings not anticipated

1. **Support cells are recomputed per endpoint branch.** `support_cells(polygon,
   contacts, quadrant)` depends only on the contacts and the quadrant, but it is
   called inside the endpoint loop: up to 7 times per quadrant per F1 family
   (26,788 calls for 2,203 families on G1-12). Hoisting it is a pure refactor.
   Expected saving: 4–40 % of F, depending on the case.
2. **Pruning does not cover singular angles.** Rank-certificate roots are
   collected into `singular` *before* the incumbent bound is tried, and singular
   angles are evaluated later by `paper_family_at_event` regardless (the code
   comment says the bound does not cover them). On radial8 and G1-14 this is
   the largest F cost. A bound valid at one fixed angle (for example, the
   polygon's extent in the rotated frame, or the rank-3 concave bound already
   used at line 487) might skip most of them. **This needs a correctness
   argument before it is implemented.**
3. **Exact containment is not the bottleneck.** In step (j), cheaper-looking
   steps dominate: the per-angle exact admissibility test and curve evaluation
   at algebraic angles. Two options: test angles against the already computed
   (superset) support cells before running the exact test, and move the
   area-versus-incumbent check ahead of `realizes`. Both only reorder filters
   that are already exact.
4. **F runs last and mostly confirms the incumbent.** A larger incumbent before
   F, or a family-level bound applied before per-quadrant work, would let more
   of F be skipped.

## Relation to the paper

The paper evaluates F only at its triggering events (journal Section 7). The
implementation certifies each discovered F family over a full turn
(`paper_f.hpp`). This full-turn choice, not staircase maintenance, is where the
running time goes. A trigger-event F would be a substantive algorithmic change
requiring a new completeness argument. Items 1 and 3 above are behavior-
preserving and could be tried first. Any change should be checked against the
existing tests and the corpus answers in
`benchmarks/results/breaking_configurations.jsonl`.

## Follow-up: speed-ups tried on branch `f-speedups`

Each change was A/B-timed against the build before it with
`benchmarks/compare_builds.py`, which alternates the two builds case by case in fresh
processes over the 27-case corpus (cases up to 12 vertices) plus the seven alignment cases (`benchmarks/data/alignment_cases.json`).
Answers were compared bit for bit: area, type, orientation and every corner.

| Change | Commit | Answers | Total time | Median per-case ratio |
|---|---|---|---|---|
| Hoist support cells; reorder per-angle filters (findings 1 and 3) | `2172580` | 30/30 identical | 877 s → 690 s (**1.27x**) | 1.23 |
| Range checks before collinearity in `realizes` | `e994699` | 30/30 identical | 725 s → 699 s (1.04x) | 1.03 |
| Double-precision filter in `AlgebraicRoot::enclosure_sign` | not kept | 30/30 identical | 646 s → 648 s (1.00x) | 1.00 |
| Fixed-orientation incumbent bound in `paper_family_at_event` (finding 2; branch `f-singular-bound`) | see below | 30/30 identical | 1284 s → 1009 s (**1.27x**) | 1.20 |
| Whole-family corner-triangle bound in `certify_paper_family` | see below | 30/30 identical | 685 s → 513 s (**1.33x**) | 1.15 |

All 37 native and 112 Python tests passed after each change. The filter was correct
but had no measurable effect, so polynomial sign certification at isolated roots is
not where the exact-arithmetic time goes. It was reverted rather than kept as unused
complexity. Absolute times differ between rows because the machine's power state
was not controlled; only the alternating pairs within a row are comparable. Raw
records: `benchmarks/results/compare_f_speedups_{1,2,3}.jsonl` (git-ignored).

### Finding 2: bounding singular angles (branch `f-singular-bound`)

`paper_family_at_event` (used for F's singular angles and for C/D/E at events) now
first computes a box that must contain every rectangle it could emit: each side is
bounded by the polygon's extent in the rotated frame, tightened by the contacts (a
contact corner lies within its edge's extent; a side-contact vertex fixes that side).
Both facts follow from the function's own output conditions (`candidate_contained`
and `realizes`). If the box has no positive width or height, or its area is strictly
below the incumbent, `candidate_contained` would reject every candidate anyway, so the
function returns early. The output, and therefore the answer, cannot change. This is
the same kind of incumbent pruning as `family_branch_below_incumbent`, applied at one
orientation; the paper's algorithm is unchanged.

The bound is computed in outward-rounded double intervals, which only widen the box.
A first version using exact algebraic comparisons was also correct (identical
answers) but costs about 4n exact sign evaluations per call at high-degree angles.

Validation: 37/37 native tests and 112/112 Python tests passed (the Python suite's
`test_benchmark_example_writes_one_row_per_algorithm` timed out once under memory
pressure with the exact version and passed when rerun alone). Answers were identical
on all 30 solved cases; on G1-12 the baseline hit the 600 s limit in this run, so its
answer was compared with the baseline record from the previous run.

Timing caveat: memory was short during this session and timings were unusually
noisy (G1-12 baseline 160 s, 190 s and >600 s in three runs; G1-11 ratio 2.47 in one
run and 0.68 in another). The total and median ratios above are the best available
summary, not precise per-case effects. Raw records:
`benchmarks/results/compare_f_singular_{1,2}.jsonl` (git-ignored).

### Why F dominates, and a whole-family bound

Measured with `f_feasible.cpp` (scratch tool, not committed) on seven cases with no
incumbent installed, so that every contained rectangle is counted: 76–90 % of the
discovered F families (139–1,069 of 186–1,248) yield no contained candidate at all,
and they take 29–41 % of F's certification time. The rest yield local maxima, but
these are usually below the final answer. F dominates because there are many F
families (any three or four mutually visible edges, up to O(n^3)), and each one is
analyzed exactly over a full turn (4 quadrants, up to 7 endpoint branches). C/D/E,
in contrast, are evaluated only over the maintained staircase intervals.

`certify_paper_family` now first bounds the area of every candidate of the family,
at every orientation. Any three corners P, Q, S of a rectangle span half of it, so
its area is |cross(Q−P, S−P)|. Every candidate realizes its corner contacts, so P,
Q and S lie on their closed edges. The cross product is affine in each point's
position along its edge, so its absolute value is largest at edge endpoints; the
maximum over the 8 endpoint choices (the minimum over choices of three corners for
F2) bounds the family. If it is strictly below the incumbent, `candidate_contained`
would reject every candidate, so the family is skipped. Exact rational arithmetic;
outputs unchanged. With the solver's incumbent this skips 25 % (pentagon) to 80 %
(G1-14) of F families.

Validation: 37/37 native, 112/112 Python tests; 30/30 identical answers. Raw records:
`benchmarks/results/compare_f_triangle_1.jsonl` (git-ignored).
