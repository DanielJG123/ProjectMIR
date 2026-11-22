# Contributing to ProjectMIR

ProjectMIR welcomes focused corrections, numerical regressions, explanatory
examples, and improvements that clarify the relationship between the paper and
the implementation. Keep additions within the computational-geometry scope;
new file formats, user interfaces, services, and hardware-specific backends
need a direct research or usability justification.

## Development setup

Use Python 3.11 or newer, CMake 3.20 or newer, a C++17 compiler, Ninja, and
Boost 1.70 or newer. From a source checkout:

```console
python -m venv .venv
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
python -m pytest
```

For the native tests independently of Python:

```console
cmake -S cpp -B cpp/build-dev -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DPROJECTMIR_BUILD_PYTHON=OFF \
  -DPROJECTMIR_BUILD_TESTS=ON
cmake --build cpp/build-dev
ctest --test-dir cpp/build-dev --output-on-failure
```

On Windows PowerShell, replace the shell line continuations with backticks or
put the CMake options on one line. Make sure CMake can discover the Boost
installation used by the selected compiler.

## Change expectations

- Preserve the simple `find_largest_rectangle()` workflow.
- Do not redesign working core geometry solely for style.
- Add a small constructed oracle or invariant for every correctness fix, and
  keep the independent oracle (`tests/_oracle.py`) free of solver code.
- Never trade exactness for speed: a filter may only skip work whose outcome
  it has proved, with an exact fallback when it is inconclusive.
- Keep random examples and benchmarks deterministic by recording their seed
  and solver settings.
- Distinguish claims proved by the paper from properties measured or tested in
  this implementation.
- Keep public Python functions typed and documented. Add new public names to
  the module and package `__all__` lists.
- Update the paper-to-code guide when moving or replacing algorithm stages.

## Before submitting a change

Run the Python and native commands above. If the change affects examples or
benchmark tooling, also run the focused smoke tests:

```console
python -m pytest tests/test_examples.py tests/test_benchmarks.py
```

Generated figures, benchmark results, native build trees, and compiled
extensions do not belong in a change. The repository `.gitignore` already
covers their normal locations.

## Correctness reports

A useful geometry bug report includes the smallest polygon that reproduces the
problem, its winding and holes, solver options, the returned rectangle, and a
containment check. WKT is convenient in an issue description, but the project
does not need a new file reader to reproduce it: construct the Shapely polygon
directly in a regression test.
