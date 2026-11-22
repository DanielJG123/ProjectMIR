# Maintained B1 lifetimes and candidate evaluation

`cpp/src/maintained_b1.hpp` connects B1 to `AutonomousStaircaseSweep`.
It is a private native solver for B1 determining sets and their closed boundary
configurations, not the public A--F rectangle solver. It uses the same canonical,
hole-free input and general-position coverage assumptions as
[staircase maintenance](staircase-completeness.md). Additional degeneracies
have targeted tests, not an unrestricted guarantee.

The source is journal Section 4.4 (Lemmas 11--12), corresponding to manuscript
Section 4.4 (Lemmas 14--15). The journal describes the history intersection
`J` on page 10. The implementation keeps those histories, with explicit
conservative additions described below.

## The obligation this closes

Correct chains do not by themselves enumerate B1 rectangles. Every determining
set must be associated with its complete connected lifetime, evaluated before
its defining relation disappears, and represented at isolated event angles.
The all-source search must preserve the role changes used by the paper's
re-rooting argument, including intervals crossing the chosen full-turn cut.

For a top source `u`, a left step `(p,q)` and opposite upper tip `v=f(q)`,
the rectangle is `L=p.x, R=v.x, B=q.y, T=u.y`. A live family records:

- the generation and birth of `(p,q)`;
- the birth of opposite tip `v`, preserved when adjacent steps change;
- the birth of `f(q)=v`, preserved when the opposite support step changes
  without changing that tip;
- `begin = max(activation/caller cut, step birth, tip birth, relation birth)`.

The consumer also retains the reflected bottom-on-right case: a right-chain
step from bottom `q` to right tip `v`, paired with the upper tip `p` on the
left chain at height `q.y`. This uses the same histories with the chain roles
exchanged. It deliberately processes cases that the paper delegates to another
source to save work.

`advance(before_commit)` first plans the complete geometric batch. The B1
consumer reads the proposed step splices and after-germ opposite-tip queries
to determine which old families will disappear. It evaluates their entire
closed interval while the old steps are still live. Consumer histories and
results are published after the geometry commit. A failed evaluation leaves
the old histories and pending geometric event available; allocation failure
during commit has the same limitations as the underlying containers.

An unchanged determining set is not closed merely because an unrelated event
occurs or its opposite step gets a new generation. A retired defining step or
changed opposite-tip relation closes it. Reappearance starts a new connected
lifetime. Terminal cuts flush every surviving family.

## Why structural lifetimes need feasibility boundaries

A step can contain an oblique segment. Its endpoints and `f(q)` can persist
while the rectangle defined by their supporting lines is obstructed. Therefore
the consumer does not treat structural membership as a containment certificate.

For each supplied family it evaluates:

1. Area-stationary orientations inside `J` and both endpoints of `J`.
2. Vertex/rectangle-side alignments and rectangle-corner/polygon-edge
   incidences inside `J`, using exact linear/quadratic equations.
3. Chart cuts, contact-role inequalities, positive dimensions and exact
   whole-rectangle containment at every retained possibility.

The extra incidences are a conservative family-specific calculation, not a
catalogue of arbitrary polygon contact tuples. A finite segment first entering
the open rectangle must cross at its endpoint, a rectangle corner, or an
aligned side; these equations cover those cases. Contact-role and size changes
are included because the four defining vertices also participate. Persistent
equalities have no isolated root, but their finite endpoint boundaries remain.
Thus feasible orientations have no unexamined boundary between consecutive
roots. On each feasible open component, the rational area function has its
maximum at a stationary point or a boundary; a constant-area component has
the same area at its feasible closure. Closed containment includes tangencies.

This covers B1 families whose unconstrained stationary rectangle is infeasible,
without waiting for another type's BC producer. A retained boundary rectangle
may have additional contacts and need not be a strictly Type-B1 rectangle.
The private output preserves its originating B1 contacts, not a public A--F
classification claim.

Unrelated topology events can have cubic keys, so an interval endpoint's area
can lie in a cubic field. `QuadraticValue::as_root()` now obtains its value
polynomial from a multiplication-matrix determinant, removes denominator
factors belonging to other roots, and selects the real value with exact signs.
Candidate ranking therefore compares exact algebraic values across keys.

## Ownership, event-only contacts and the seam

At a regular angle a feasible B1 rectangle has four reflex side contacts.
If its bottom contact lies left of the source, its left and bottom contacts
must be consecutive extrema on the left chain: an intervening extremum would
lie inside the rectangle. Its right contact is the opposite upper tip at the
bottom's height for the same reason. If the bottom lies right of the source,
the reflected construction applies. The maintained lifetime records therefore
cover both open-angle cases. Their defining steps/tips and opposite relation
can change only at the maintained topology or cross-chain alignment events.

At an exact event, several aligned vertices can realize one side and there
may be no open lifetime. The consumer obtains tips from the old maintained
chains and the sweep's exact closed patches. These include newly exposed and
event-only tips. It checks the possible directed left/bottom/right choices
from those sets, retaining only positive, contained rectangles with the
required closed contacts. Old tips may overgenerate; exact validation rejects
invalid choices. This does not call a static staircase constructor.

The paper's quarter-turn role mapping is explicit:

```text
theta -> theta + pi/2
(top, left, bottom, right) -> (left, bottom, right, top)
```

`rotate_b1_contacts()` records it and tests verify the identical physical
rectangle under all four directed owners. `maintained_b1_candidates()` visits
every reflex source. It evaluates right-chain changes and symmetric bottom
owners directly, rather than suppressing them and depending on delegated
emission; duplicate geometries retain their provenance.

The full-turn cut can be at any exact supported angle. A source-active interval
crossing it is processed as two closed pieces. Their union is the original
angular lifetime modulo a turn: extrema lie in one piece, and the seam itself
is evaluated on both sides. No cyclic family is discarded or joined across a
real inactive gap. Births at an artificial cut are clipped histories, not a
claim that the geometric step was born there.

Together these arguments supply B1 coverage conditional on the maintained
topology contract and exact primitives. Tests challenge this composition;
they do not prove the global A--F optimum.

## Verification and cost

Run the native integration suite after building:

```console
cmake --build cpp/build-release --target projectmir_test_maintained_b1
ctest --test-dir cpp/build-release -R "^projectmir_maintained_b1$" --output-on-failure
```

For native research code inside this repository, include `maintained_b1.hpp`
from `cpp/src` and call:

```cpp
const auto search = projectmir::detail::events::maintained_b1_candidates(polygon);
if (const auto best = search.largest()) {
    const auto& candidate = search.candidates[*best];
    const auto exact_area = candidate.rectangle.area();
    // candidate.contacts and rectangle.angle retain directed provenance.
}
```

`search.lifetimes` exposes component births and closure reasons. Candidate
duplicates from different lifetimes/owners are intentional. This is a private
header interface, not an installed C++ or Python API.

The fixtures check an analytic irrational optimum `7 + 5 sqrt(2)`, a blocked
stationary point whose finite-edge boundary optimum is exactly `14`,
alignment-only relation loss, before-commit failure/retry, static checks of
live relations, all directed re-rootings, a shifted full-turn seam, isolated
plateau contacts, and exact ranking across cubic fields.

The Release build on 25 October 2026 passed all 30 focused native
geometry/event/staircase/B1 suites in 118.66 seconds. The maintained B1 suite
took 16.52 seconds; its full-turn analytic fixture reported four reflex
sources, five active intervals, 98 batches and eight family lifetimes. The
full native suite and Python suite were not rerun for this private change.

The B1 consumer scans ordered step specifications to stage histories. It does
not reconstruct the geometric chains. Closed-event support combinations can
take cubic work in the number of retained tips; feasibility-boundary searches
scan polygon features per emitted family. These conservative costs and the
underlying staircase checks do **not** achieve the paper's B1 time bound.
Replacing them requires equivalent coverage arguments, not dropping checks.

The solver connects B1, [B2/B3](maintained-b2-b3.md), and the
[C/D/E/F generators](paper-generators.md) through one exact A--F reduction;
see the [integration and coverage ledger](candidate-coverage.md). B1, B2 and
C/D/E share a topology owner; standalone drivers remain regression paths.
Autonomous holes support and paper-optimal complexity remain outside this scope.
