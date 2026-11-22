#include "../src/fixed_step_event_index.hpp"

#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
namespace eg=projectmir::detail::event_geometry;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
void require(bool value,const char* message) { if (!value) throw std::runtime_error(message); }
bool visible(const eg::ExactDomain& domain,const eg::ExactPoint& source,const eg::ExactPoint& p) {
    return p==source || domain.first_exit(source,eg::difference(p,source)).parameter>=1;
}
bool in_disk(const eg::ExactPoint& p,const eg::ExactPoint& a,const eg::ExactPoint& b) {
    return (p.x-a.x)*(p.x-b.x)+(p.y-a.y)*(p.y-b.y)<=0;
}

void disk_is_not_its_circumference() {
    for (int height:{3,4,5}) {
        const Polygon polygon{{{0,0},{8,0},{8,double(height)},{0,double(height)}},{}};
        const ExactVisibilityRegion a(polygon,{0,0}),b(polygon,{0,1});
        const ExactCommonVisibility c(a,b);
        require(c.contains(eg::ExactPoint{4,0}),"diameter interior was discarded");
        require(!c.contains(eg::ExactPoint{4,1}),"interior of common visibility was mistaken for its boundary");
        require(c.contains(eg::ExactPoint{0,0}) && c.contains(eg::ExactPoint{8,0}),"closed diameter endpoints lost");
        require(c.contains(eg::ExactPoint{4,height})==(height<=4),"disk clipping lost tangent or exterior classification");
        require(!c.contains(eg::ExactPoint{0,height}),"point outside diameter disk retained");
        if (height==3) {
            const auto radical=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-7,RootBranch::upper));
            require(c.contains(AlgebraicPoint{QuadraticValue(4)-radical,3}) &&
                    c.contains(AlgebraicPoint{QuadraticValue(4)+radical,3}),"irrational disk/edge endpoints lost");
            require(c.contains(eg::ExactPoint{2,3}) && !c.contains(eg::ExactPoint{1,3}),"closed clipped segment has wrong extent");
        }
        if (height==4) {
            require(!c.contains(eg::ExactPoint{ExactRational(3999)/1000,4}) &&
                    !c.contains(eg::ExactPoint{ExactRational(4001)/1000,4}),"disk tangency was thickened into a segment");
        }
        for (bool second:{false,true}) {
            const auto& directions=c.directions(second);
            require(!directions.empty() && std::is_sorted(directions.begin(),directions.end(),
                [](const auto& x,const auto& y) { return x.angle<y.angle; }),"C endpoints lack exact angular order");
        }
    }
}

void windows_and_needles() {
    const Polygon elbow{{{0,0},{6,0},{6,2},{2,2},{2,6},{0,6}},{}};
    const ExactVisibilityRegion a(elbow,{0,1}),b(elbow,{0,5});
    const ExactCommonVisibility c(a,b);
    require(c.contains(eg::ExactPoint{1,ExactRational(5)/2}) &&
            c.contains(eg::ExactPoint{ExactRational(5)/2,1}),"common boundary lost an interior visibility window");
    require(c.contains(eg::ExactPoint{2,2}) && !c.contains(eg::ExactPoint{1,1}),"common boundary confused window intersection and interior");
    const Polygon holes{{{0,0},{12,0},{12,4},{12,12},{0,12}},
        {{{8,4},{7,6},{9,6}},{{4,4},{5,2},{3,2}}}};
    const ExactVisibilityRegion p(holes,{0,2}),q(holes,{0,4});
    const ExactCommonVisibility needles(p,q);
    require(needles.contains(eg::ExactPoint{1,4}) && needles.contains(eg::ExactPoint{0,4}),
            "C lost closed visibility extending beyond both one-sided limits");
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<150);
    require(!needles.contains(eg::ExactPoint{1,4+tiny}) && !needles.contains(eg::ExactPoint{1,4-tiny}),
            "a common visibility needle acquired artificial thickness");
    require(std::any_of(needles.pieces().begin(),needles.pieces().end(),[](const auto& piece) {
        return piece.needle && piece.contains(AlgebraicPoint{1,4});
    }),"needle provenance lost");
}

void coverage(const Polygon& polygon,VertexRef p,VertexRef q) {
    const ExactVisibilityRegion a(polygon,p),b(polygon,q);
    const ExactCommonVisibility c(a,b),reverse(b,a);
    const eg::ExactDomain domain(polygon);
    // Probe every input boundary segment, including windows and needles.
    // First-exit containment is independent of the common-region overlay.
    for (const auto* region:{&a,&b}) {
        auto check=[&](const eg::ExactPoint& first,const eg::ExactPoint& last) {
            for (int i=0;i<=16;++i) {
                const auto point=eg::along(first,eg::difference(last,first),ExactRational(i)/16);
                const bool expected=in_disk(point,a.origin(),b.origin()) &&
                    visible(domain,a.origin(),point) && visible(domain,b.origin(),point);
                require(c.contains(point)==expected,"C disagrees with exact segment visibility and disk membership");
                require(reverse.contains(point)==expected,"common boundary depends on operand order");
            }
        };
        for (const auto& piece:region->boundary()) check(piece.first,piece.last);
        for (const auto& piece:region->needles()) check(piece.first,piece.last);
    }
    // Every algebraic endpoint must remain visible from BOTH sources. These
    // tests exercise irrational circle intersections without rounding them.
    for (const auto& piece:c.pieces()) for (const auto& parameter:{piece.begin,piece.end}) {
        const auto point=piece.point(parameter);
        require(a.contains(point) && b.contains(point),"clipped endpoint is hidden from a source");
        const auto dot=(point.x-QuadraticValue(a.origin().x))*(point.x-QuadraticValue(b.origin().x))+
                       (point.y-QuadraticValue(a.origin().y))*(point.y-QuadraticValue(b.origin().y));
        require(dot<=0 && reverse.contains(point),"clipped endpoint outside disk or reverse overlay");
    }
}

void fixed_step_index() {
    const Polygon polygon{{{0,0},{8,0},{8,3},{0,3}},{}};
    const ExactVisibilityRegion a(polygon,{0,0}),b(polygon,{0,1});
    const FixedStepEventIndex index(polygon,a,b);
    const auto& moments=index.moments();
    require(!moments.empty() && index.equations()>0 && index.roots()>0,"fixed-step event map empty");
    for (std::size_t i=0;i<moments.size();++i) {
        require(index.lower_bound(moments[i].angle,true)==i && index.lower_bound(moments[i].angle,false)==i+1,
                "event lookup mishandles inclusive or strict boundary");
        require(index.lower_bound(moments[i].angle.shifted_quarters(8),true)==i,"event lookup lost directed-lap invariance");
        if (i) require(moments[i-1].angle<moments[i].angle,"equal event witnesses were not grouped");
    }
    // For a=(0,0), b=(8,0), H on the top edge y=3 requires
    // 3t^2+8t+3=0 in q0 (negative roots), hence positive roots in q1.
    // The two exact circle intersections must both survive common visibility.
    std::size_t top=0;
    for (const auto& moment:moments) for (const auto& witness:moment.witnesses)
        if (witness.kind==FixedStepIncidence::hinge && witness.edge==projectmir::paper::EdgeRef{0,2}) ++top;
    require(top==4,"fixed-step index lost one of the two top-edge circle contacts or its half-turn counterpart");
}
}

int main() {
    try {
        disk_is_not_its_circumference(); windows_and_needles(); fixed_step_index();
        coverage({{{0,0},{8,0},{8,3},{0,3}},{}},{0,0},{0,1});
        coverage({{{0,0},{6,0},{6,2},{2,2},{2,6},{0,6}},{}},{0,1},{0,5});
        coverage({{{0,0},{10,0},{10,10},{0,10}},{{{4,4},{4,6},{6,6},{6,4}}}},{0,0},{0,2});
        coverage({{{0,0},{12,0},{12,4},{12,12},{0,12}},
            {{{8,4},{7,6},{9,6}},{{4,4},{5,2},{3,2}}}},{0,2},{0,4});
    } catch (const std::exception& e) { std::cerr<<"common visibility: "<<e.what()<<'\n'; return 1; }
    std::cout<<"common visibility and fixed-step event map tests passed\n";
}
