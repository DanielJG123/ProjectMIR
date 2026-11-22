# Reproducible benchmarks

The benchmark suite measures three deterministic polygon families: convex
ellipse samples, radial concave polygons, and seeded random star-shaped
concave polygons. All are inside the exact solver's scope (simple, hole-free
polygons). It records the ordinary maximum-only runtime separately
from research-facing candidate inspection.

Two fixed corpora in `benchmarks/data/` are inputs for `compare_builds.py` and
`compare_breaking_configurations.py`: `corpus.json` (27 synthetic office-like,
test-fixture and random polygons, up to 20 vertices) and `alignment_cases.json`
(7 random and ellipse-inscribed polygons used to test edge-aligned orientations).
They are kept unchanged so that timings and answers can be compared across
versions.

From the repository root, regenerate the default dataset and plots with:

```console
python -m benchmarks.run_benchmarks --output benchmarks/results/benchmark.csv
python -m benchmarks.plot_benchmarks benchmarks/results/benchmark.csv
```

The runner can also be invoked directly, including from another working
directory:

```console
python /path/to/ProjectMIR/benchmarks/run_benchmarks.py
```

During a run, the terminal reports the current family, polygon size, repeat,
and search phase (maximum-only, combined profile, or isolated Type A--F), together with elapsed
time and a rough ETA. The ETA is extrapolated from completed searches and may
increase when later polygons are larger or more concave. Pass `--quiet` when
only the generated files are wanted.

For a quick smoke run:

```console
python -m benchmarks.run_benchmarks --families convex,random_concave --sizes 5,6 \
  --repeats 1 \
  --output benchmarks/results/smoke.csv
```

Defaults are 4, 6 and 8 vertices; the exact solver becomes expensive at larger
sizes. The obsolete `--relative-tolerance`, `--maximum-iterations` and
`--orientation-seeds` flags have been removed; omit them from old commands.
`--seed` remains supported because it controls reproducible polygon generation.

Each run writes tidy CSV plus a JSON sidecar containing schema version `5`,
the solver engine identifier, the platform, Python version, command and seed.
Each family/size/repeat produces eight rows:

- `maximum_only`: end-to-end normal API runtime;
- `combined_candidate_enumeration`: one shared A--F inspection, counting its
  staircase events, candidates and contact signatures once; and
- six `candidate_enumeration` rows: independent A--F runs for isolated type
  comparisons. These deliberately repeat shared work; every B--F run executes
  all B--F producers.

Schema 5 removes the `holes` and `relative_tolerance` columns and the
enumeration-only counters (`contact_systems`, `polynomial_roots`,
`orientation_count`, `center_seed_count`, `event_map_builds`).

Profile timers include exact classification, deduplication and contact
metadata. The maximum-only call may skip candidates that cannot beat a
rectangle already proven contained, so it is faster than inspection. In the
combined row, `matching_candidates` counts accepted geometry visits;
`unique_candidates` counts type-labelled results, including one entry per
matching type.

`search_work.svg` uses the **combined** row's event, candidate-test,
contact-signature and unique-candidate counts. `type_cost.svg` and
`candidate_tests.svg` explicitly show independent class runs. Counters are
more reproducible across machines than wall-clock timings.

Requested size is a target; `actual_vertices` is authoritative. Use multiple
repeats and report medians for timing claims. These experiments characterize
this implementation; they are not a substitute for the paper's asymptotic
proof.

Generated datasets and plots live under `benchmarks/results/`, which is
gitignored so report artifacts can be regenerated rather than committed.
