# Breaking-configuration test mode: first comparison

Development record. Branch names and commit IDs below refer to the pre-release
history, which is not part of this repository.

Branch `exact-bc-mode`, commit `1718b0c`. Option `paper_breaking_configurations`
(default `False`). With it on, B1, B3 and C/D/E families test only the journal's
Figure 2 extra contacts (with left-right mirrors) plus finite-edge endpoint BCs,
instead of every vertex/side and corner/edge incidence. F already used a reduced
scan; B2's mirrored Figure 2 set is the full set, so B2 is unchanged.

## Test suites (option off)

ctest 37/37, pytest 112/112 (including 11 new differential tests), Release build
with MSYS2 GCC, Boost 1.92.0, pybind11 3.1.0, Python 3.12.1, 13 November 2026.

## Corpus comparison

`benchmarks/compare_breaking_configurations.py` on the evaluation corpus
(`benchmarks/data/corpus.json`, cases up to 12 vertices) and the alignment cases
(`benchmarks/data/alignment_cases.json`): one fresh-process
run per case and mode, 300 s limit, same laptop; power state not controlled.

- **Answers:** all 30 solved cases returned the identical area (bit-for-bit
  double) and type in both modes; both collinear cases were rejected in both.
- **Time:** the Figure 2 mode was 0.95–1.19 times as fast (median about 1.05).
  Single runs on this machine vary far more than that, so the superset scan is
  **not** a material part of the solver's running time on these inputs.

| Case | n | Superset (s) | Figure 2 (s) | Ratio |
|---|---|---|---|---|
| G1-06 rebate | 8 | 25.0 | 23.4 | 1.07 |
| G1-11 composite | 10 | 90.5 | 84.9 | 1.07 |
| G1-12 composite | 12 | 235.3 | 234.6 | 1.00 |
| G1-14 set-backs rotated | 8 | 54.2 | 46.1 | 1.17 |
| G2 radial star | 8 | 136.6 | 123.0 | 1.11 |
| S4 random hexagon s204 | 6 | 26.0 | 22.5 | 1.16 |

Raw records: `benchmarks/results/breaking_configurations.jsonl` (git-ignored).

## Interpretation

1. No evidence on these 30 polygons that the superset was masking a generator
   bug or a gap in Figure 2. This is agreement on a small corpus, not a proof.
2. The cost lies elsewhere (staircase maintenance, exact root isolation,
   containment, the full-turn B3/F procedures). Stage-level profiling is the
   next step before any optimization work.
