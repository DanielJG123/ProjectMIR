#include "../src/exact_b1_optimization.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
void require(bool value,const char* message) { if (!value) throw std::runtime_error(message); }

projectmir::Polygon aligned_notches() {
    return {{{-10,-10},{0,0},{0.5,-10},{1,0},{10,-10},{3,2},
             {10,10},{2,4},{-10,10},{-3,3},{-10,2},{-3,1}}, {}};
}
void isolated_contact_set_at_alignment() {
    const auto polygon=aligned_notches();
    const projectmir::paper::VertexRef source{0,7};
    const ExactB1Contacts target{source,{0,9},{0,3},{0,5}};
    const auto zero=EventAngle::begin();
    const auto left=algebraic_staircase(polygon,source,zero);
    bool left_high=false,left_low=false,bottom_left=false,bottom_right=false;
    for (const auto& node:left.nodes) if (node.polygon_vertex) {
        left_high |= *node.polygon_vertex==projectmir::paper::VertexRef{0,9};
        left_low |= *node.polygon_vertex==projectmir::paper::VertexRef{0,11};
        bottom_left |= *node.polygon_vertex==projectmir::paper::VertexRef{0,1};
        bottom_right |= *node.polygon_vertex==projectmir::paper::VertexRef{0,3};
    }
    require(left_high && left_low && bottom_left && bottom_right,
            "aligned extremal incidences disappeared from exact event staircase");
    const auto candidates=certify_b1_event_candidates(polygon,source,zero);
    bool found=false;
    for (const auto& candidate:candidates)
        if (b1_key(candidate.contacts)==b1_key(target)) {
            found=true; require(candidate.rectangle.area()==24,"isolated B1 area is not 24");
        }
    require(found,"nonconsecutive aligned support choices lost event-only B1 set");
    // The lower left tip blocks negative rotation; the left bottom tip blocks
    // positive rotation. The selected four contacts are feasible only at zero.
    const auto positive=EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(1)/1024));
    const auto negative=EventAngle::at(-1,3,AlgebraicRoot::rational(1024));
    for (const auto& angle:{positive,negative}) {
        const auto rectangle=b1_rectangle_at_event(polygon,target,angle);
        require(rectangle && !algebraic_rectangle_contained(polygon,*rectangle),
                "fixture does not block the isolated family on both sides");
    }
    const ExactEventCatalogue catalogue(polygon);
    const auto intervals=exact_b1_structural_intervals(polygon,source,catalogue);
    require(std::none_of(intervals.begin(),intervals.end(),[&](const auto& interval) {
        return b1_key(interval.contacts)==b1_key(target);
    }),"isolated contact family unexpectedly has an open-cell lifetime");
    const auto all=certify_b1_source_candidates(polygon,source,catalogue);
    found=false;
    for (const auto& candidate:all)
        if (candidate.rectangle.angle==zero && b1_key(candidate.contacts)==b1_key(target)) {
            found=true; require(candidate.event_only,"isolated candidate lacks event-only provenance");
        }
    require(found,"source search omitted the event-only candidate");
}

void irrational_snapshot_and_rational_agreement() {
    const projectmir::Polygon polygon{{{-5,-3},{0,-5},{5,-3},{6,4},{1,4},{0,3},{-1,4},{-6,4}}, {}};
    const projectmir::paper::VertexRef source{0,5};
    for (unsigned quadrant=0;quadrant<4;++quadrant) {
        const ExactRational t=ExactRational(2)/3;
        const auto rational=exact_staircase(polygon,source,quadrant,t);
        const auto algebraic=algebraic_staircase(polygon,source,
            EventAngle::at(0,quadrant,AlgebraicRoot::rational(t)));
        require(rational.nodes.size()==algebraic.nodes.size(),"rational/algebraic node counts differ");
        for (std::size_t i=0;i<rational.nodes.size();++i)
            require(QuadraticValue(rational.nodes[i].point.x)==algebraic.nodes[i].point.x &&
                    QuadraticValue(rational.nodes[i].point.y)==algebraic.nodes[i].point.y &&
                    rational.nodes[i].polygon_vertex==algebraic.nodes[i].polygon_vertex,
                    "rational/algebraic snapshot mismatch");
        const auto angle=EventAngle::at(0,quadrant,
            AlgebraicRoot::quadratic(1,2,-1,RootBranch::upper));
        const auto chain=algebraic_staircase(polygon,source,angle);
        require(!chain.nodes.empty(),"irrational snapshot is empty");
        const AlgebraicStaircaseDomain domain(polygon,angle);
        for (const auto& node:chain.nodes) require(domain.contains(node.point),"irrational chain leaves polygon");
    }
}
}
int main() {
    try {
        irrational_snapshot_and_rational_agreement(); isolated_contact_set_at_alignment();
        std::cout<<"algebraic event-only B1 discovery tests passed\n";
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
