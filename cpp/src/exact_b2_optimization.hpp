#pragma once

// Journal Section 4.5. Algebra for a GIVEN B2 determining set, not discovery
// by polygon-wide contact tuples. Kept separate from maintained histories.
#include "event_germ.hpp"
#include "algebraic_rectangle.hpp"
#include "common_visibility.hpp"
#include "ray_step_geometry.hpp"
#include <set>

namespace projectmir::detail::events {

enum class B2Corner { bottom_left, top_right, bottom_right, top_left };
inline bool b2_bottom(B2Corner corner) {return corner==B2Corner::bottom_left || corner==B2Corner::bottom_right;}
inline bool b2_left(B2Corner corner) {return corner==B2Corner::bottom_left || corner==B2Corner::top_left;}
struct ExactB2Contacts {
    paper::VertexRef top,bottom,lateral; // lateral = right for BL/TL, left for BR/TR
    paper::EdgeRef edge;
    B2Corner corner{B2Corner::bottom_left};
};
using B2ContactKey=std::array<std::size_t,9>;
inline B2ContactKey b2_key(const ExactB2Contacts& c) {
    return {c.top.ring,c.top.vertex,c.bottom.ring,c.bottom.vertex,
        c.lateral.ring,c.lateral.vertex,c.edge.ring,c.edge.edge,static_cast<std::size_t>(c.corner)};
}
struct CertifiedB2Candidate {
    ExactB2Contacts contacts;
    AlgebraicRectangle rectangle;
    bool stationary{},lifetime_endpoint{},feasibility_boundary{},visibility_boundary{};
};

namespace b2_detail {
using polynomial_detail::Polynomial;
// Coordinates are scaled by sqrt(1+t^2), as in the B1 evaluator.
inline std::array<EventGerm,4> coordinates(const Polygon& polygon,const ExactB2Contacts& c,unsigned quadrant) {
    const auto angle=EventAngle::cut(0,quadrant);
    auto point=[&](paper::VertexRef v) {
        return ray_shift_detail::local_point(interior_detail::vertex(polygon,v),angle,true);
    };
    const auto u=point(c.top),q=point(c.bottom),v=point(c.lateral);
    const auto endpoints=interior_detail::edge(polygon,c.edge);
    const auto a=ray_shift_detail::local_point(endpoints.first,angle,true);
    const auto b=ray_shift_detail::local_point(endpoints.second,angle,true);
    const auto level=b2_bottom(c.corner) ? q.y : u.y;
    const auto x=a.x+(level-a.y)*(b.x-a.x)/(b.y-a.y);
    return b2_left(c.corner) ? std::array<EventGerm,4>{x,v.x,q.y,u.y} :
                                                        std::array<EventGerm,4>{v.x,x,q.y,u.y};
}
inline QuadraticValue evaluate(const Polynomial& p,const AlgebraicRoot& root) {
    const auto t=QuadraticValue::generator(root);
    QuadraticValue result;
    for (auto it=p.rbegin();it!=p.rend();++it) result=result*t+QuadraticValue(*it);
    return result;
}
// A closed window [lo,hi] of the chart coordinate t>=0 (hi empty: unbounded).
struct ChartWindow {
    ExactRational lo=0;
    std::optional<ExactRational> hi;
};
inline void roots(const Polynomial& p,unsigned quadrant,const EventAngle& begin,const EventAngle& end,
                  std::set<EventAngle>& out,const ChartWindow& window={}) {
    auto polynomial=p;polynomial_detail::trim(polynomial);
    if (polynomial.size()<2) return; // zero = persistent equality, not an isolated event
    for (const auto& root:AlgebraicRoot::real_roots_in(std::move(polynomial),std::max(window.lo,ExactRational(0)),window.hi)) {
        auto angle=EventAngle::at(begin.lap(),quadrant,root);
        if (angle<begin) angle=angle.shifted_quarters(4);
        if (angle<=end) out.insert(angle);
    }
}
inline AlgebraicPoint world_point(const AlgebraicPoint& p,const EventAngle& angle) {
    const auto t=QuadraticValue::generator(angle.coordinate()),unit=1+t*t;
    const AlgebraicPoint fixed{(p.x-t*p.y)/unit,(t*p.x+p.y)/unit};
    switch (angle.quadrant()) {
        case 0:return fixed;
        case 1:return {-fixed.y,fixed.x};
        case 2:return {-fixed.x,-fixed.y};
        default:return {fixed.y,-fixed.x};
    }
}
} // namespace b2_detail

// All closed realizations needed at a regular key, or at a horizontal support.
// At a horizontal support the free side is extremized at a boundary-feature
// incidence. This avoids discarding the limiting BC by dividing by zero.
inline std::vector<AlgebraicRectangle> b2_rectangles_at_event(
    const Polygon& polygon,const ExactB2Contacts& c,const EventAngle& angle) {
    auto point=[&](paper::VertexRef v) {return algebraic_local_point(interior_detail::vertex(polygon,v),angle);};
    const auto u=point(c.top),q=point(c.bottom),v=point(c.lateral);
    if (!(q.y<u.y)) return {};
    const auto endpoints=interior_detail::edge(polygon,c.edge);
    const auto a=algebraic_local_point(endpoints.first,angle),b=algebraic_local_point(endpoints.second,angle);
    const auto level=b2_bottom(c.corner) ? q.y : u.y;
    std::vector<QuadraticValue> xs;
    if (a.y!=b.y) {
        const auto s=(level-a.y)/(b.y-a.y);
        if (s<0 || s>1) return {};
        xs.push_back(a.x+s*(b.x-a.x));
    } else {
        if (level!=a.y) return {};
        xs={a.x,b.x,u.x,q.x,v.x};
        auto scan=[&](const Ring& ring) {
            for (std::size_t i=0;i<ring.size();++i) {
                const auto p=algebraic_local_point(ring[i],angle);
                const auto r=algebraic_local_point(ring[(i+1)%ring.size()],angle);
                xs.push_back(p.x);
                if (p.y!=r.y) for (const auto& y:{q.y,u.y}) {
                    const auto s=(y-p.y)/(r.y-p.y);
                    if (0<=s && s<=1) xs.push_back(p.x+s*(r.x-p.x));
                }
            }
        };
        scan(polygon.outer); for (const auto& hole:polygon.holes) scan(hole);
    }
    std::vector<AlgebraicRectangle> out;
    for (const auto& x:xs) {
        if (x<std::min(a.x,b.x) || std::max(a.x,b.x)<x) continue;
        const auto L=b2_left(c.corner) ? x : v.x;
        const auto R=b2_left(c.corner) ? v.x : x;
        if (!(L<R) || u.x<L || R<u.x || q.x<L || R<q.x || v.y<q.y || u.y<v.y) continue;
        out.push_back({angle,L,R,q.y,u.y});
    }
    return out;
}

// Section 4.5's C(q,v) boundary candidates. Enumerate its pieces instead of
// binary searching for the nearest feasible orientation on either side of an
// MC. This is slower, but includes both neighbors and isolated/tangent pieces.
// TR is the theta+pi relabelling: C(old top, old left), corner (left_x,top_y).
inline std::set<EventAngle> b2_visibility_boundaries(const Polygon& polygon,const ExactB2Contacts& c,
                                                    const EventAngle& begin,const EventAngle& end) {
    const auto yref=b2_bottom(c.corner) ? c.bottom : c.top;
    const auto xref=c.lateral;
    const ExactVisibilityRegion a(polygon,yref),b(polygon,xref);
    const ExactCommonVisibility common(a,b);
    const auto xp=event_geometry::exact(interior_detail::vertex(polygon,xref));
    const auto yp=event_geometry::exact(interior_detail::vertex(polygon,yref));
    std::set<EventAngle> proposed,result;
    for (unsigned quadrant=0;quadrant<4;++quadrant) for (const auto& piece:common.pieces()) {
        const auto eq=hinge_edge_equation(xp,yp,piece.first,piece.last,quadrant);
        b2_detail::roots({eq.constant,eq.linear,eq.quadratic},quadrant,begin,end,proposed);
    }
    for (const auto& angle:proposed) {
        const auto x=algebraic_local_point(interior_detail::vertex(polygon,xref),angle);
        const auto y=algebraic_local_point(interior_detail::vertex(polygon,yref),angle);
        if (common.contains(b2_detail::world_point({x.x,y.y},angle))) result.insert(angle);
    }
    return result;
}

// Shared exact rational-curve evaluation for B2 and the independent B3
// procedure. It does not discover contacts or assign staircase lifetimes.
inline void rectangle_curve_critical_angles(const Polygon& polygon,const std::array<EventGerm,4>& z,
    unsigned quadrant,const EventAngle& begin,const EventAngle& end,
    std::set<EventAngle>& stationary,std::set<EventAngle>& boundary,
    bool scan_feasibility=true,const b2_detail::ChartWindow& window={},
    IncidenceMask features=all_incidences) {
        const auto t=EventGerm::variable(EventAngle::cut(0,quadrant));
        const auto area=(z[1]-z[0])*(z[3]-z[2])/(1+t*t);
        using namespace polynomial_detail;
        const auto derivative_numerator=add(multiply(derivative(area.numerator()),area.denominator()),
            multiply(area.numerator(),derivative(area.denominator())),true);
        b2_detail::roots(derivative_numerator,quadrant,begin,end,stationary,window);
        for (const auto& coordinate:z) b2_detail::roots(coordinate.denominator(),quadrant,begin,end,boundary,window);
        // Structural lifetime is not the same as feasible rectangle lifetime.
        // First loss of containment/finite contacts/positive dimensions is a
        // vertex-side or corner-edge incidence. These family-local scans also
        // cover visibility windows and contact-role changes; no new DS is made.
        auto scan=[&](const Ring& ring) {
            for (std::size_t i=0;i<ring.size();++i) {
                const auto a=ray_shift_detail::local_point(ring[i],EventAngle::cut(0,quadrant));
                const auto b=ray_shift_detail::local_point(ring[(i+1)%ring.size()],EventAngle::cut(0,quadrant));
                // z = (L,R,B,T): side features L=7, R=5, B=4, T=6.
                constexpr unsigned side_feature[4]={7,5,4,6};
                for (int j=0;j<4;++j) if (features&incidence_bit(side_feature[j]))
                    b2_detail::roots(((j<2 ? a.x : a.y)-z[j]).numerator(),quadrant,begin,end,boundary,window);
                for (int x:{0,1}) for (int y:{2,3}) {
                    const unsigned corner=y==2 ? x : 3-x; // BL,BR,TR,TL
                    if (!(features&incidence_bit(corner))) continue;
                    const auto incidence=(b.x-a.x)*(z[y]-a.y)-(b.y-a.y)*(z[x]-a.x);
                    b2_detail::roots(incidence.numerator(),quadrant,begin,end,boundary,window);
                }
            }
        };
        if (scan_feasibility) {
            scan(polygon.outer); for (const auto& hole:polygon.holes) scan(hole);
        }
        auto cut=EventAngle::cut(begin.lap(),quadrant);
        if (cut<begin) cut=cut.shifted_quarters(4);
        if (cut<=end) boundary.insert(cut);
}

inline std::vector<CertifiedB2Candidate> certify_b2_interval_candidates(
    const Polygon& polygon,const ExactB2Contacts& c,const EventAngle& begin,const EventAngle& end) {
    if (end<begin || begin.shifted_quarters(4)<end)
        throw std::invalid_argument("B2 lifetime must be ordered and at most one turn");
    std::set<EventAngle> stationary,boundary;
    for (unsigned quadrant=0;quadrant<4;++quadrant)
        rectangle_curve_critical_angles(polygon,b2_detail::coordinates(polygon,c,quadrant),
            quadrant,begin,end,stationary,boundary);
    const auto visibility=b2_visibility_boundaries(polygon,c,begin,end);
    auto angles=stationary; angles.insert(boundary.begin(),boundary.end());
    angles.insert(visibility.begin(),visibility.end()); angles.insert(begin); angles.insert(end);
    std::vector<CertifiedB2Candidate> result;
    for (const auto& angle:angles) for (const auto& r:b2_rectangles_at_event(polygon,c,angle))
        if (candidate_contained(polygon,r)) result.push_back({c,r,stationary.count(angle)!=0,
            angle==begin || angle==end,boundary.count(angle)!=0,visibility.count(angle)!=0});
    return result;
}
} // namespace projectmir::detail::events
