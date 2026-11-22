"""Paper staircase, double-staircase, and event-map interfaces.

The C++ construction is deliberately independent of this module.  This file
only adapts Shapely input and, optionally, serialises sampled snapshots into a
self-contained HTML explanation/viewer.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Sequence

from shapely.geometry import Polygon as ShapelyPolygon
from shapely.geometry.polygon import orient

from . import _rectangles as _native
from .rectangles import PolygonInput, _polygon


def _normal_polygon(value: PolygonInput) -> tuple[_native.Polygon, list[list[list[float]]]]:
    """Convert supported input to the orientation expected by the C++ layer.

    Outer rings become counter-clockwise and hole rings clockwise.  The second
    return value is a JSON-ready copy used only by the HTML viewer.
    """
    if isinstance(value, ShapelyPolygon):
        value = orient(value, sign=1.0)  # CCW shell, CW holes
        rings = [value.exterior.coords, *(ring.coords for ring in value.interiors)]
    else:
        coordinates = [(float(p[0]), float(p[1])) for p in value]
        area2 = sum(
            coordinates[i][0] * coordinates[(i + 1) % len(coordinates)][1]
            - coordinates[(i + 1) % len(coordinates)][0] * coordinates[i][1]
            for i in range(len(coordinates))
        )
        if area2 < 0:
            coordinates.reverse()
        value = coordinates
        rings = [coordinates]
    native = _polygon(value)
    serialised = [
        [[float(point[0]), float(point[1])] for point in list(ring)[:-1]]
        if len(ring) > 1 and tuple(ring[0]) == tuple(ring[-1])
        else [[float(point[0]), float(point[1])] for point in ring]
        for ring in rings
    ]
    return native, serialised


def _vertex(native: _native.Polygon, source_vertex: int | tuple[int, int]):
    """Resolve an outer index or ``(ring, index)`` topology reference."""
    ring, vertex = (0, source_vertex) if isinstance(source_vertex, int) else source_vertex
    vertices = native.outer if ring == 0 else native.holes[ring - 1]
    if not 0 <= vertex < len(vertices):
        raise IndexError(f"vertex {vertex} is outside ring {ring}")
    return vertices[vertex]


def staircase(
    polygon: PolygonInput,
    source_vertex: int | tuple[int, int],
    orientation: float = 0.0,
    *,
    tolerance: float = 1e-9,
):
    """Construct the paper staircase ``S_orientation(u)``.

    ``source_vertex`` is either an outer-ring index or ``(ring, index)``, where
    ring zero is the shell and positive rings address holes. ``orientation``
    is theta in radians. The returned native object contains the complete
    chain, classified vertices and segments, extremal-to-extremal steps, and
    both ray feet.
    """
    native, _ = _normal_polygon(polygon)
    return _native.staircase(
        native, _vertex(native, source_vertex), float(orientation), float(tolerance)
    )


def double_staircase(
    polygon: PolygonInput,
    source_vertex: int | tuple[int, int],
    orientation: float = 0.0,
    *,
    tolerance: float = 1e-9,
):
    """Construct ``(S_theta(u), S_(theta + pi/2)(u))``.

    This is the double staircase maintained for type-B contacts in Section
    4.3. Vertex references and angles follow :func:`staircase`.
    """
    native, _ = _normal_polygon(polygon)
    return _native.double_staircase(
        native, _vertex(native, source_vertex), float(orientation), float(tolerance)
    )


def event_map(polygon: PolygonInput, *, tolerance: float = 1e-9):
    """Build the paper event map and source-filterable event queues.

    ``orientations`` contains unique event angles modulo pi/2. Call
    ``events_for(ring, vertex)`` on the returned object to obtain one reflex
    source's step, ray, shift, and double-staircase events in rotation order.
    """
    native, _ = _normal_polygon(polygon)
    return _native.EventMap(native, float(tolerance))


def _staircase_json(value) -> dict[str, Any]:
    """Reduce a native staircase to the fields needed by the SVG viewer."""
    return {
        "points": [[v.point.x, v.point.y] for v in value.vertices],
        "kinds": [str(v.kind).rsplit(".", 1)[-1].lower() for v in value.vertices],
        "tips": [v.is_tip for v in value.vertices],
        "segments": [
            {
                "from": s.from_index,
                "to": s.to_index,
                "kind": str(s.kind).rsplit(".", 1)[-1].lower(),
            }
            for s in value.segments
        ],
    }


def write_staircase_viewer(
    polygon: PolygonInput,
    path: str | Path,
    *,
    frames: int = 181,
    source_vertices: Sequence[int | tuple[int, int]] | None = None,
    tolerance: float = 1e-9,
) -> Path:
    """Write a self-contained interactive HTML double-staircase viewer.

    The browser has no native-extension dependency: C++ snapshots are sampled
    over one quarter-turn and embedded in the page.  The polygon and staircase
    are rotated into the paper's coordinate system as the slider/playback moves.
    A quarter-turn covers every distinct *rectangle-axis* orientation because
    the paper relabels rectangle sides. A directed staircase itself returns to
    the same quadrant only after a full turn; ``S_(theta + pi/2)`` is included
    explicitly as the second member of the displayed pair.
    """
    if frames < 2:
        raise ValueError("frames must be at least 2")
    native, rings = _normal_polygon(polygon)
    events = _native.EventMap(native, float(tolerance))
    if source_vertices is None:
        source_vertices = [(v.ring, v.vertex) for v in events.reflex_vertices]
        if not source_vertices:
            source_vertices = list(range(len(native.outer)))

    sources = []
    for reference in source_vertices:
        ring, vertex = (0, reference) if isinstance(reference, int) else reference
        point = _vertex(native, (ring, vertex))
        snapshots = []
        for index in range(frames):
            angle = (math.pi / 2) * index / (frames - 1)
            pair = _native.double_staircase(native, point, angle, float(tolerance))
            snapshots.append(
                {
                    "angle": angle,
                    "first": _staircase_json(pair.lower_left),
                    "second": _staircase_json(pair.lower_right),
                }
            )
        queue = events.events_for(ring, vertex)
        sources.append(
            {
                "ring": ring,
                "vertex": vertex,
                "point": [point.x, point.y],
                "events": [
                    {
                        "angle": event.orientation,
                        "kind": str(event.kind).rsplit(".", 1)[-1].lower(),
                    }
                    for event in queue
                ],
                "snapshots": snapshots,
            }
        )

    payload = json.dumps({"rings": rings, "sources": sources}, separators=(",", ":"))
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    html = _VIEWER_HTML.replace("__PROJECTMIR_DATA__", payload)
    output.write_text(html, encoding="utf-8")
    return output


_VIEWER_HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>ProjectMIR rotating staircases</title><style>
:root{color-scheme:dark;--paper:#111827;--ink:#e5e7eb;--muted:#94a3b8;--a:#38bdf8;--b:#fb7185}
*{box-sizing:border-box}body{margin:0;background:#070b14;color:var(--ink);font:14px system-ui,sans-serif}
main{height:100vh;display:grid;grid-template-columns:minmax(260px,340px) 1fr}.panel{padding:28px;border-right:1px solid #263244;background:var(--paper)}
h1{font-size:20px;margin:0 0 8px}.lede{color:var(--muted);line-height:1.5;margin-bottom:24px}.control{display:block;margin:18px 0}.control span{display:block;margin-bottom:7px;color:#cbd5e1}
select,input[type=range]{width:100%}button,select{background:#1e293b;color:var(--ink);border:1px solid #475569;border-radius:7px;padding:8px 10px}
.checks{display:flex;gap:16px;margin:16px 0}.readout{font-variant-numeric:tabular-nums;font-size:18px}.period{color:var(--muted);font-size:12px;line-height:1.45}.legend{margin-top:24px;color:var(--muted);line-height:1.8}.swatch{display:inline-block;width:18px;height:3px;vertical-align:middle;margin-right:7px}
.stage{min-width:0;position:relative}svg{display:block;width:100%;height:100%;background:radial-gradient(circle at center,#172033,#070b14 72%)}
.polygon{fill:#33415588;stroke:#cbd5e1;stroke-width:1.5;fill-rule:evenodd}.axis{stroke:#64748b;stroke-width:.7;stroke-dasharray:4 5}.stair{fill:none;stroke-width:3;stroke-linejoin:round;stroke-linecap:round}.point{stroke:#07101d;stroke-width:1.2}.event{color:#fbbf24;margin-top:10px;min-height:20px}
@media(max-width:760px){main{grid-template-columns:1fr;grid-template-rows:auto 1fr}.panel{padding:16px;border-right:0;border-bottom:1px solid #263244}.legend,.lede{display:none}}
</style></head><body><main><section class="panel"><h1>Rotating double staircase</h1>
<p class="lede">Axes stay fixed while the polygon rotates by &minus;&theta;, matching C<sub>&theta;</sub> in Choi&ndash;Lee&ndash;Ahn. Frames are constructed in C++.</p>
<label class="control"><span>Source vertex</span><select id="source"></select></label>
<label class="control"><span>Orientation: 0&deg;&ndash;90&deg;</span><input id="angle" type="range" min="0" value="0" list="eventTicks"><datalist id="eventTicks"></datalist></label>
<p class="period">Why only 90&deg;? Unoriented rectangle axes repeat after a quarter-turn when side names are relabelled. A directed staircase itself is not 90&deg;-periodic; S<sub>&theta;+&pi;/2</sub> is shown separately in pink.</p>
<div class="readout"><span id="degrees">0.0&deg;</span> <button id="play">Play</button></div><div class="event" id="event"></div>
<div class="checks"><label><input id="first" type="checkbox" checked> S&theta;</label><label><input id="second" type="checkbox" checked> S&theta;+&pi;/2</label></div>
<div class="legend"><div><i class="swatch" style="background:var(--a)"></i>S<sub>&theta;</sub>(u)</div><div><i class="swatch" style="background:var(--b)"></i>S<sub>&theta;+&pi;/2</sub>(u)</div><div>&#9650; reflex tip &nbsp; &#9675; hinge/foot</div><div>&ndash; &ndash; oblique boundary segment</div></div>
</section><section class="stage"><svg id="view" viewBox="0 0 900 760" aria-label="staircase diagram"></svg></section></main>
<script>const DATA=__PROJECTMIR_DATA__;const svg=document.querySelector('#view'),slider=document.querySelector('#angle'),select=document.querySelector('#source');
DATA.sources.forEach((s,i)=>select.add(new Option(`ring ${s.ring}, vertex ${s.vertex}`,i)));slider.max=DATA.sources[0].snapshots.length-1;const ticks=document.querySelector('#eventTicks');
const all=DATA.rings.flat(),xs=all.map(p=>p[0]),ys=all.map(p=>p[1]),cx=(Math.min(...xs)+Math.max(...xs))/2,cy=(Math.min(...ys)+Math.max(...ys))/2,span=Math.max(Math.max(...xs)-Math.min(...xs),Math.max(...ys)-Math.min(...ys))||1,scale=620/span;
function rot(p,a){const x=p[0]-cx,y=p[1]-cy,c=Math.cos(a),s=Math.sin(a);return[450+(c*x-s*y)*scale,380-(s*x+c*y)*scale]}
function path(points,a,close=false){return points.map((p,i)=>`${i?'L':'M'}${rot(p,a).join(' ')}`).join(' ')+(close?'Z':'')}
function drawStair(stair,a,color){if(stair.points.length<2)return '';let out='';stair.segments.forEach(s=>{const p=rot(stair.points[s.from],a),q=rot(stair.points[s.to],a),dash=s.kind==='oblique'?' stroke-dasharray="7 5"':'';out+=`<line class="stair" stroke="${color}" x1="${p[0]}" y1="${p[1]}" x2="${q[0]}" y2="${q[1]}"${dash}/>`});stair.points.forEach((p,i)=>{const q=rot(p,a),r=stair.tips[i]?5:3.2,shape=stair.tips[i]?`<path class="point" d="M${q[0]} ${q[1]-6}L${q[0]-5} ${q[1]+4}L${q[0]+5} ${q[1]+4}Z" fill="${color}"/>`:`<circle class="point" cx="${q[0]}" cy="${q[1]}" r="${r}" fill="${color}"/>`;out+=shape});return out}
function updateTicks(){const source=DATA.sources[+select.value];ticks.innerHTML='';source.events.forEach(e=>{const option=document.createElement('option');option.value=Math.round(e.angle/(Math.PI/2)*(source.snapshots.length-1));option.label=e.kind.replaceAll('_',' ');ticks.appendChild(option)})}
function render(){const source=DATA.sources[+select.value],frame=source.snapshots[+slider.value],a=-frame.angle;let d=DATA.rings.map(r=>path(r,a,true)).join('');let out=`<line class="axis" x1="0" y1="380" x2="900" y2="380"/><line class="axis" x1="450" y1="0" x2="450" y2="760"/><path class="polygon" d="${d}"/>`;if(document.querySelector('#first').checked)out+=drawStair(frame.first,a,'#38bdf8');if(document.querySelector('#second').checked)out+=drawStair(frame.second,a,'#fb7185');const u=rot(source.point,a);out+=`<circle cx="${u[0]}" cy="${u[1]}" r="6" fill="#f8fafc" stroke="#111827" stroke-width="2"/>`;svg.innerHTML=out;document.querySelector('#degrees').textContent=(frame.angle*180/Math.PI).toFixed(1)+'°';if(source.events.length){const nearest=source.events.reduce((best,e)=>Math.abs(e.angle-frame.angle)<Math.abs(best.angle-frame.angle)?e:best),delta=Math.abs(nearest.angle-frame.angle)*180/Math.PI;document.querySelector('#event').textContent=`nearest ${nearest.kind.replaceAll('_',' ')} event: ${(nearest.angle*180/Math.PI).toFixed(1)}° (Δ ${delta.toFixed(1)}°)`}else document.querySelector('#event').textContent='no critical events for this source'}
[slider,select,document.querySelector('#first'),document.querySelector('#second')].forEach(e=>e.addEventListener('input',render));select.addEventListener('input',()=>{slider.max=DATA.sources[+select.value].snapshots.length-1;updateTicks();render()});let timer=null;const play=document.querySelector('#play');play.onclick=()=>{if(timer){clearInterval(timer);timer=null;play.textContent='Play'}else{play.textContent='Pause';timer=setInterval(()=>{slider.value=(+slider.value+1)%(+slider.max+1);render()},45)}};updateTicks();render();</script></body></html>'''


__all__ = ["staircase", "double_staircase", "event_map", "write_staircase_viewer"]
