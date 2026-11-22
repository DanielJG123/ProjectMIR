#include "../src/exact_b3.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
void require(bool condition,const char* message) {if (!condition) throw std::runtime_error(message);}
void midpoint_and_clamped_branches() {
    const Polygon polygon{{{-6,4},{4,-6},{8,-6},{8,0},{5,1},{8,2},
        {8,9},{2,9},{1,5},{0,9},{-6,9}}, {}};
    const ExactB3Contacts contacts{{0,8},{0,4},{0,0}};
    const auto zero=EventAngle::begin();
    const auto midpoint=b3_rectangle_at_event(polygon,contacts,zero,B3Branch::midpoint);
    require(midpoint && midpoint->left==-1 && midpoint->bottom==-1 && midpoint->area()==36,
            "B3 midpoint rule did not solve the fixed-angle area quadratic");
    require(algebraic_rectangle_contained(polygon,*midpoint),"analytic midpoint rectangle is not contained");

    // Shorten the BL edge; the unconstrained midpoint lies beyond its endpoint.
    const Polygon clipped{{{-6,4},{-2,0},{8,-5},{8,0},{5,1},{8,2},
        {8,9},{2,9},{1,5},{0,9},{-6,9}}, {}};
    require(!b3_rectangle_at_event(clipped,contacts,zero,B3Branch::midpoint),
            "B3 accepted a midpoint on an edge extension");
    const auto endpoint=b3_rectangle_at_event(clipped,contacts,zero,B3Branch::last_endpoint);
    require(endpoint && endpoint->area()==35 && algebraic_rectangle_contained(clipped,*endpoint),
            "B3 finite-edge endpoint maximum was lost");
    const auto candidates=certify_b3_candidates(clipped,contacts);
    require(std::any_of(candidates.begin(),candidates.end(),[&](const auto& c) {
        return c.branch==B3Branch::last_endpoint && c.rectangle.angle==zero && c.rectangle.area()==35;
    }),"B3 orientation procedure did not evaluate its clamped branch");
    for (const auto& c:candidates)
        require(algebraic_rectangle_contained(clipped,c.rectangle),"B3 emitted an uncontained candidate");
    bool found=false;
    visit_exact_b3_candidates(clipped,[&](const CertifiedB3Candidate& c) {
        if (c.contacts.top==contacts.top && c.contacts.right==contacts.right &&
            c.contacts.bottom_left==contacts.bottom_left && c.rectangle.angle==zero && c.rectangle.area()==35)
            found=true;
    });
    require(found,"independent B3 edge/vertex-pair generator did not reach the clamped family");
    std::cout<<"B3 finite-edge family: "<<candidates.size()<<" candidates\n";
}
void convex_does_not_use_reflex_pairs() {
    std::size_t count=0;
    visit_exact_b3_candidates(Polygon{{{0,0},{5,0},{6,4},{0,3}},{}},[&](const auto&){++count;});
    require(count==0,"B3 invented reflex sources for a convex polygon (F is separate)");
}
}
int main() {
    midpoint_and_clamped_branches();
    convex_does_not_use_reflex_pairs();
    std::cout<<"exact B3 tests passed\n";
}
