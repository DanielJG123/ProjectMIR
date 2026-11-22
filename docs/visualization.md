# Visualisation guide

ProjectMIR's plots are intended to reveal why a rectangle is a candidate, not
just display its outline. Matplotlib is optional:

```console
python -m pip install ".[plot]"
```

All plotting functions return `(figure, axes)` and accept an existing axis
where a single panel is produced.

## Final solution

```python
result = find_largest_rectangle(polygon)
figure, axes = plot_solution(polygon, result)
```

The label reports the contact class, area, and longer-side orientation. If an
`ExtremalRectangleResult` is supplied, its contacts can also be drawn and
annotated.

## Candidate landscape

```python
candidates = inspect_extremal_rectangles(polygon)

# Overlay with an A--F legend.
figure, axes = plot_extremal_candidates(polygon, candidates)

# Small multiples, one panel for each represented type.
figure, axes = plot_extremal_candidates(
    polygon,
    candidates,
    separate_by_type=True,
    max_candidates_per_type=30,
)
```

Colours identify contact types consistently across plots. Within a type,
larger area gives greater opacity and the maximum has a heavier outline.
Labels have the form `C1 / 12.4`: type C, candidate rank 1, area 12.4.
`max_candidates_per_type` limits rendering only; it does not alter the supplied
candidate collection.

For dense searches, `labels="none"` and `show_contacts="none"` reveal the
candidate envelope. Use `labels="all"` only for small collections.

## Contact diagrams

```python
candidate = find_largest_rectangle_of_type(polygon, "C")
figure, axes = plot_candidate_contacts(polygon, candidate)
```

The notation is topological:

- `C2 ↔ E5 (R0)` means rectangle corner 2 touches edge 5 of the outer ring;
- `C0 ↔ V3 (R1)` means rectangle corner 0 coincides with vertex 3 of hole 0;
- `S1 ↔ V4 (R0)` means rectangle side 1 is supported by outer reflex vertex
  4.

Gold highlights a supporting polygon edge. Purple highlights a rectangle side
supported by a reflex vertex. Stars denote convex-vertex corner contacts,
circles denote boundary-edge corner contacts, and diamonds denote side/reflex
contacts.

## Staircase process

A static frame shows both members of the double staircase:

```python
figure, axes = plot_double_staircase(
    polygon,
    source_vertex=(0, 4),
    orientation=math.radians(15),
)
```

The dashed coordinate axes are the rotated `x_theta` and `y_theta` directions.
Blue is `S_theta(u)` and orange is `S_(theta + pi/2)(u)`. Dashed chain pieces
are oblique polygon-boundary segments; triangles are reflex tips, circles are
hinges, squares are ray feet, and diamonds are polygon vertices.

For motion and event timing, generate the self-contained viewer:

```console
python examples/staircase_viewer.py
```

Its slider covers the canonical quarter-turn. Tick marks locate the selected
source vertex's step, ray, shift, and double-staircase events; the readout gives
the nearest event and angular distance. Playback shows how the two staircase
chains change as the coordinate frame rotates.
