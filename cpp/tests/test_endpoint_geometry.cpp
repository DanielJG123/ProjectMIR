#include "../src/endpoint_geometry.hpp"
#include "../src/endpoint_step_events.hpp" // Independent direct line intersection.

#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
using projectmir::paper::EdgeRef;
using projectmir::paper::VertexRef;
namespace geometry=endpoint_detail;
namespace event_geometry=projectmir::detail::event_geometry;

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
EventAngle at(ExactRational t,unsigned quadrant=0) {
    return EventAngle::at(0,quadrant,AlgebraicRoot::rational(std::move(t)));
}
void signs(const geometry::CubicPolynomial& polynomial,const EventAngle& angle,
           int before,int after) {
    require(geometry::polynomial_side_sign(polynomial,angle,false)==before &&
            geometry::polynomial_side_sign(polynomial,angle,true)==after,
            "incorrect exact one-sided cubic sign");
}

void exact_cubic_signs() {
    signs({-1,1,0,0},at(1),-1,1);
    signs({2,-3,0,1},at(1),1,1); // (t-1)^2(t+2).
    signs({-1,3,-3,1},at(1),-1,1); // (t-1)^3.
    signs({1,-3,3,-1},at(1),1,-1);
    signs({-1,9,-27,27},at(ExactRational(1)/3),-1,1);
    const auto irrational=EventAngle::at(0,0,
        AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    signs({-2,0,1,0},irrational,-1,1);
    signs({2,-2,-1,1},irrational,-1,1); // (t^2-2)(t-1).
    signs({-2,2,1,-1},irrational,1,-1);
    for (unsigned quadrant=0;quadrant<4;++quadrant) {
        // The analytic chart extends to negative t on the left of the cut.
        signs({0,1,0,0},at(0,quadrant),-1,1);
        signs({0,0,1,0},at(0,quadrant),1,1);
        signs({0,0,0,1},at(0,quadrant),-1,1);
        signs({0,0,0,0},at(0,quadrant),0,0);
    }
    signs({0,0,0,0},irrational,0,0);

    ExactRational tiny=1;
    for (unsigned i=0;i<512;++i) tiny/=2;
    signs({-1-tiny,1,0,0},at(1),-1,-1);
    signs({-2-tiny,0,1,0},irrational,-1,-1);
    signs({-2+tiny,0,1,0},irrational,1,1);
}

void homogeneous_foot_intersections() {
    const Polygon original{{{0,0},{5,2},{10,0},{10,10},{8,8},{0,10}}, {}};
    for (unsigned quadrant=0;quadrant<4;++quadrant) {
        auto polygon=original;
        for (auto& point:polygon.outer) for (unsigned turn=0;turn<quadrant;++turn)
            point={-point.y,point.x};
        const std::array<EventAngle,3> angles{
            at(0,quadrant),at(ExactRational(1)/10,quadrant),
            EventAngle::at(0,quadrant,AlgebraicRoot::quadratic(32,0,-1,RootBranch::upper))};
        for (const auto& angle:angles) for (bool left:{false,true}) {
            const EdgeRef support{0,left ? 5u : 1u};
            const auto homogeneous=geometry::foot_point(polygon,{0,4},support,angle,left);
            const auto denominator=geometry::polynomial_value(homogeneous.w,angle);
            require(left ? denominator<0 : denominator>0,
                    "foot fixture lost its intended denominator sign");
            const auto direct=fixed_edge_ray_foot(polygon,{0,4},support,angle,
                left ? RayFootKind::left : RayFootKind::down);
            const auto x=geometry::polynomial_value(homogeneous.x,angle)/denominator;
            const auto y=geometry::polynomial_value(homogeneous.y,angle)/denominator;
            require(x==direct.x && y==direct.y,
                    "homogeneous moving foot differs from direct exact intersection");
            if (left) {
                const auto t=QuadraticValue::generator(angle.coordinate());
                require(x==8*t-8*t*t && y==8-8*t,
                        "left foot differs from its explicitly derived coordinates");
            }
        }
    }
}

void vertex_support_matches_interior_predicate() {
    Polygon polygon{{{2,-2},{20,-20},{20,20},{3,8},{-10,20},{-2,2},{-4,-1},{0,-3}}, {}};
    const VertexRef source{0,3},a{0,5},b{0,0};
    std::vector<EdgeRef> candidates;
    for (std::size_t i=0;i<polygon.outer.size();++i) candidates.push_back({0,i});
    const std::array<EventAngle,4> angles{at(0),at(ExactRational(1)/6),at(ExactRational(1)/3),
        EventAngle::at(0,0,AlgebraicRoot::quadratic(32,0,-1,RootBranch::upper))};
    for (bool raised:{false,true}) {
        if (raised) polygon.outer[6].y=0;
        for (const auto& angle:angles) for (bool after:{false,true}) {
            const auto expected=interior_detail::local_support_on_side(
                polygon,a,b,candidates,angle,after);
            const auto actual=geometry::support_on_side(polygon,source,Endpoint::at_vertex(a),
                Endpoint::at_vertex(b),{0,0},candidates,angle,after);
            require(actual==expected,"vertex-only cubic support disagrees with interior predicate");
        }
    }
    polygon.outer[6].y=-1;
    require(!geometry::support_on_side(polygon,source,Endpoint::at_vertex(a),Endpoint::at_vertex(b),
                {0,0},candidates,at(0),false) &&
            geometry::support_on_side(polygon,source,Endpoint::at_vertex(a),Endpoint::at_vertex(b),
                {0,0},candidates,at(0),true)==EdgeRef{0,6},
            "support creation fixture did not exercise both hinge and oblique");
    candidates.push_back({0,6});
    require(geometry::support_on_side(polygon,source,Endpoint::at_vertex(a),Endpoint::at_vertex(b),
                {0,0},candidates,at(0),true)==EdgeRef{0,6},
            "duplicate local support was incorrectly treated as an ambiguity");
}

void invalid_geometry_is_explicit() {
    const Polygon box{{{0,0},{10,0},{10,10},{0,10}}, {}};
    auto unresolved=[](auto operation) {
        bool rejected=false;
        try { operation(); } catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported endpoint geometry was accepted");
    };
    unresolved([&] { (void)geometry::foot_point(box,{0,2},{0,0},at(0),true); });
    unresolved([&] { (void)geometry::foot_point(box,{0,2},{0,1},at(0),false); });
    unresolved([&] { (void)geometry::support_on_side(box,{0,2},Endpoint::left(),Endpoint::down(),
                                                   {0,3},{},at(0),true); });
    unresolved([&] { (void)geometry::support_on_side(box,{0,2},Endpoint::down(),Endpoint::at_vertex({0,0}),
                                                   {0,3},{},at(0),true); });
    unresolved([&] { (void)geometry::support_on_side(box,{0,2},Endpoint::at_vertex({0,0}),Endpoint::at_vertex({0,0}),
                                                   {0,3},{},at(0),true); });
    bool overflow=false;
    try { (void)geometry::multiply({0,0,0,1},{0,1,0,0}); }
    catch (const std::logic_error&) { overflow=true; }
    require(overflow,"endpoint polynomial multiplication silently truncated a higher-degree term");
}

void moving_hinge_cannot_persist_on_a_line() {
    // N(i) is a product of the complex encodings of the support edge,
    // contact edge and (v-u). Its squared modulus is their three squared
    // lengths. This checks the exact polynomial used for discovery against
    // an independent invariant, including both feet and all charts.
    const Polygon polygon{{{2,-2},{20,-20},{20,20},{3,8},{-10,20},{-2,2},{-4,-1},{0,-3}}, {}};
    const VertexRef u{0,3},v{0,5};
    auto norm=[](projectmir::Point a,projectmir::Point b) {
        const auto d=event_geometry::difference(event_geometry::exact(a),event_geometry::exact(b));
        return ExactRational(d.x*d.x+d.y*d.y);
    };
    for (bool left:{false,true}) for (unsigned quadrant=0;quadrant<4;++quadrant)
        for (std::size_t support=0;support<polygon.outer.size();++support)
            for (std::size_t contact=0;contact<polygon.outer.size();++contact) {
                using namespace geometry;
                const auto foot=foot_chart_point(polygon,u,{0,support},quadrant,left);
                const auto tip=chart_point(polygon.outer[v.vertex],quadrant);
                const auto a=left ? foot : tip,b=left ? tip : foot;
                const auto p=chart_point(polygon.outer[contact],quadrant);
                const auto q=chart_point(polygon.outer[(contact+1)%polygon.outer.size()],quadrant);
                const auto dx=subtract(q.x,p.x),dy=subtract(q.y,p.y);
                const auto hx=subtract(a.x,multiply(p.x,a.w)),hy=subtract(b.y,multiply(p.y,b.w));
                const auto n=subtract(multiply(multiply(dx,hy),a.w),multiply(multiply(dy,hx),b.w));
                const ExactRational real=n[0]-n[2],imaginary=n[1]-n[3];
                const ExactRational expected=norm(polygon.outer[support],polygon.outer[(support+1)%polygon.outer.size()])*
                    norm(polygon.outer[contact],polygon.outer[(contact+1)%polygon.outer.size()])*
                    norm(polygon.outer[u.vertex],polygon.outer[v.vertex]);
                require(expected>0 && real*real+imaginary*imaginary==expected,
                        "moving hinge polynomial violates its non-persistence identity");
            }
}
} // namespace

int main() {
    try {
        exact_cubic_signs();
        homogeneous_foot_intersections();
        vertex_support_matches_interior_predicate();
        invalid_geometry_is_explicit();
        moving_hinge_cannot_persist_on_a_line();
    } catch (const std::exception& error) {
        std::cerr<<"endpoint geometry: "<<error.what()<<'\n';
        return 1;
    }
    return 0;
}
