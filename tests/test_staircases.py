import math

import pytest
from shapely import Polygon


native = pytest.importorskip("projectmir._rectangles")
from projectmir.staircases import double_staircase, event_map, staircase, write_staircase_viewer


def points(value):
    return [(vertex.point.x, vertex.point.y) for vertex in value.vertices]


def anchored_rectangle(source, diagonal, angle):
    c, s = math.cos(angle), math.sin(angle)
    local = lambda p: (c * p[0] + s * p[1], -s * p[0] + c * p[1])
    world = lambda p: (c * p[0] - s * p[1], s * p[0] + c * p[1])
    u, q = local(source), local(diagonal)
    return Polygon([world(q), world((u[0], q[1])), world(u), world((q[0], u[1]))])


def test_staircase_contains_oblique_polygon_edge():
    polygon = Polygon([(2, 0), (6, 0), (6, 4), (0, 4)])
    result = staircase(polygon, 2)
    assert points(result) == pytest.approx([(0, 4), (2, 0), (6, 0)])
    assert result.segments[0].kind == native.StaircaseSegmentKind.OBLIQUE
    assert result.segments[0].boundary_edge is not None
    for segment in result.segments:
        a = result.vertices[segment.from_index].point
        b = result.vertices[segment.to_index].point
        for fraction in (0.25, 0.5, 0.75):
            q = (a.x + fraction * (b.x - a.x), a.y + fraction * (b.y - a.y))
            assert polygon.covers(anchored_rectangle((6, 4), q, 0.0))


def test_staircase_accounts_for_a_hole():
    polygon = Polygon(
        [(0, 0), (6, 0), (6, 6), (0, 6)],
        [[(2, 2), (2, 4), (4, 4), (4, 2)]],
    )
    result = staircase(polygon, 2)
    assert points(result) == pytest.approx(
        [(0, 6), (0, 4), (4, 4), (4, 2), (4, 0), (6, 0)]
    )
    assert native.StaircaseVertexKind.TIP in {vertex.kind for vertex in result.vertices}


def test_double_staircase_and_event_queue_are_exposed():
    polygon = Polygon([(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)])
    pair = double_staircase(polygon, 4, math.radians(5))
    assert pair.lower_left.vertices
    assert pair.lower_right.vertices
    mapping = event_map(polygon)
    assert len(mapping.reflex_vertices) == 2
    source = mapping.reflex_vertices[0]
    queue = mapping.events_for(source.ring, source.vertex)
    assert queue
    assert [event.orientation for event in queue] == sorted(event.orientation for event in queue)
    assert {event.kind for event in queue} == {
        native.EventKind.STEP,
        native.EventKind.RAY,
        native.EventKind.SHIFT,
        native.EventKind.DOUBLE_STAIRCASE,
    }


def test_html_viewer_is_self_contained(tmp_path):
    polygon = Polygon([(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)])
    output = write_staircase_viewer(polygon, tmp_path / "viewer.html", frames=5)
    html = output.read_text(encoding="utf-8")
    assert "Rotating double staircase" in html
    assert "Why only 90&deg;?" in html
    assert 'id="eventTicks"' in html
    assert "nearest ${nearest.kind" in html
    assert "stroke-dasharray" in html
    assert "__PROJECTMIR_DATA__" not in html
    assert '"snapshots"' in html
