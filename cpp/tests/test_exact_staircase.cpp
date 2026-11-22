#include "../src/exact_staircase.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
namespace eg = projectmir::detail::event_geometry;
using ev::ExactRational;
using projectmir::Polygon;
using projectmir::paper::StaircaseSegmentKind;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void require_chain(const ev::ExactStaircase& chain) {
    require(!chain.nodes.empty(),"staircase has no ray foot");
    require(chain.nodes.front().point == chain.left_foot,"wrong left endpoint");
    require(chain.nodes.back().point == chain.down_foot,"wrong down endpoint");
    for (std::size_t i=1; i<chain.nodes.size(); ++i) {
        const auto& a=chain.nodes[i-1].point;
        const auto& b=chain.nodes[i].point;
        require(a.x <= b.x && a.y >= b.y && !(a == b),"chain is not strictly monotone");
        if (chain.nodes[i].incoming == StaircaseSegmentKind::horizontal)
            require(a.y == b.y,"horizontal segment changed height");
        else if (chain.nodes[i].incoming == StaircaseSegmentKind::vertical)
            require(a.x == b.x,"vertical segment changed abscissa");
        else
            require(chain.nodes[i].boundary_edge.has_value(),"oblique segment lost supporting edge");
    }
}

void l_shape_at_axis_and_open_cell() {
    const Polygon polygon{{{0,0},{8,0},{8,2},{3,2},{3,6},{0,6}}, {}};
    const auto axis=ev::exact_staircase(polygon,{0,3},0,0);
    require_chain(axis);
    require(axis.left_foot == eg::ExactPoint{0,2},"wrong L-shape left foot");
    require(axis.down_foot == eg::ExactPoint{3,0},"wrong L-shape down foot");
    require(axis.nodes.size() == 3,"axis-aligned L staircase should have one hinge");
    require(axis.nodes[1].point == eg::ExactPoint{0,0},"wrong staircase hinge");
    require(!axis.nodes.front().polygon_vertex,
            "interior edge foot was misidentified as a polygon vertex");

    const auto tilted=ev::exact_staircase(polygon,{0,3},0,ExactRational(1)/3);
    require_chain(tilted);
    require(tilted.chart == ExactRational(1)/3,"rational chart changed");
    // Distinct rational chart directions must not be rounded into the axis cut.
    require(tilted.left_foot != axis.left_foot,"tilted left foot collapsed to axis foot");
}

void oblique_boundary_and_hole() {
    const Polygon oblique{{{-5,-3},{0,-5},{5,-3},{6,4},{1,4},
                            {0,3},{-1,4},{-6,4}}, {}};
    const auto chain=ev::exact_staircase(oblique,{0,5},0,0);
    require_chain(chain);
    bool oblique_link=false;
    for (const auto& node : chain.nodes)
        oblique_link |= node.incoming == StaircaseSegmentKind::oblique;
    require(oblique_link,"sloped boundary did not produce an oblique staircase link");

    // Hole winding is clockwise. From its lower-left corner, the left ray
    // reaches the shell; the down ray is in the polygon and reaches the shell.
    const Polygon with_hole{{{0,0},{10,0},{10,10},{0,10}},
                            {{{3,3},{3,6},{6,6},{6,3}}}};
    const auto hole=ev::exact_staircase(with_hole,{1,0},0,0);
    require_chain(hole);
    require(hole.left_foot == eg::ExactPoint{0,3},"hole left ray exited incorrectly");
    require(hole.down_foot == eg::ExactPoint{3,0},"hole down ray exited incorrectly");
    require(!hole.nodes.front().polygon_vertex,"interior shell-edge foot was classified as a vertex");
}

void exact_binary_gap_survives_snapshot() {
    const double next=std::nextafter(4.0,5.0);
    const Polygon p{{{0,0},{10,0},{10,10},{0,10}},
                    {{{2,4},{2,6},{4,6},{4,4}},
                     {{next,4},{next,6},{6,6},{6,4}}}};
    const ExactRational t=ExactRational(1)/3;
    const auto chain=ev::exact_staircase(p,{2,1},0,t);
    require_chain(chain);
    const ExactRational gap=eg::exact(next)-4;
    require(chain.left_foot == ev::local_coordinates({4,6-gap/3},0,t),
            "one-ULP gap ray foot was rounded or skipped");
    require(chain.down_foot == ev::local_coordinates({eg::exact(next),6},0,t),
            "ray entering hole interior should exit immediately");
}
} // namespace

int main() {
    l_shape_at_axis_and_open_cell();
    oblique_boundary_and_hole();
    exact_binary_gap_survives_snapshot();
    std::cout << "exact static staircase tests passed\n";
}
