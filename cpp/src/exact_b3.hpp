#pragma once

// Journal Section 4.6 is a separate edge/reflex-pair procedure, not a
// double-staircase event consumer. Reuse only rational-family evaluation.
#include "exact_b2_optimization.hpp"

namespace projectmir::detail::events {
struct ExactB3Contacts {paper::VertexRef top,right; paper::EdgeRef bottom_left;};
enum class B3Branch { midpoint, first_endpoint, last_endpoint };
struct CertifiedB3Candidate {
    ExactB3Contacts contacts;
    AlgebraicRectangle rectangle;
    B3Branch branch{};
    bool stationary{},boundary{},visibility_boundary{};
};

inline std::array<EventGerm,4> b3_coordinates(const Polygon& polygon,const ExactB3Contacts& c,
                                            unsigned quadrant,B3Branch branch) {
    const auto angle=EventAngle::cut(0,quadrant);
    const auto u=ray_shift_detail::local_point(interior_detail::vertex(polygon,c.top),angle);
    const auto v=ray_shift_detail::local_point(interior_detail::vertex(polygon,c.right),angle);
    const auto edge=interior_detail::edge(polygon,c.bottom_left);
    const auto a=ray_shift_detail::local_point(edge.first,angle),b=ray_shift_detail::local_point(edge.second,angle);
    if (branch==B3Branch::first_endpoint) return {a.x,v.x,a.y,u.y};
    if (branch==B3Branch::last_endpoint) return {b.x,v.x,b.y,u.y};
    const auto dx=b.x-a.x,dy=b.y-a.y;
    const auto L=(v.x+a.x+(u.y-a.y)*dx/dy)/2;
    return {L,v.x,a.y+(L-a.x)*dy/dx,u.y};
}

inline std::optional<AlgebraicRectangle> b3_rectangle_at_event(const Polygon& polygon,
    const ExactB3Contacts& c,const EventAngle& angle,B3Branch branch) {
    const auto u=algebraic_local_point(interior_detail::vertex(polygon,c.top),angle);
    const auto v=algebraic_local_point(interior_detail::vertex(polygon,c.right),angle);
    const auto edge=interior_detail::edge(polygon,c.bottom_left);
    const auto a=algebraic_local_point(edge.first,angle),b=algebraic_local_point(edge.second,angle);
    AlgebraicPoint corner=branch==B3Branch::last_endpoint ? b : a;
    if (branch==B3Branch::midpoint) {
        const auto dx=b.x-a.x,dy=b.y-a.y;
        // A''=2*dy/dx<0 is the maximum branch (the article says
        // "convex", but its midpoint maximum requires concavity).
        if (dx==0 || dy==0 || dx*dy>=0) return std::nullopt;
        corner.x=(v.x+a.x+(u.y-a.y)*dx/dy)/2;
        const auto s=(corner.x-a.x)/dx;
        if (s<0 || s>1) return std::nullopt;
        corner.y=a.y+s*dy;
    }
    if (!(corner.x<v.x && corner.y<u.y) || u.x<corner.x || v.x<u.x || v.y<corner.y || u.y<v.y)
        return std::nullopt;
    return AlgebraicRectangle{angle,corner.x,v.x,corner.y,u.y};
}

inline std::vector<CertifiedB3Candidate> certify_b3_candidates(const Polygon& polygon,const ExactB3Contacts& c,
    const EventAngle& begin=EventAngle::begin()) {
    const auto end=begin.shifted_quarters(4);
    // C(u,v), with the hinge (v_x,u_y). The TR form of the B2 visibility
    // query has precisely these coordinate roles; its bottom is not used.
    const auto visibility=b2_visibility_boundaries(polygon,
        {c.top,c.right,c.right,c.bottom_left,B2Corner::top_right},begin,end);
    std::vector<CertifiedB3Candidate> result;
    for (const auto branch:{B3Branch::midpoint,B3Branch::first_endpoint,B3Branch::last_endpoint}) {
        std::set<EventAngle> stationary,boundary;
        // Test mode: Figure 2 panels B3-1..3 (second T, second R, TR corner).
        const IncidenceMask features=paper_breaking_configurations()
            ? figure2_incidences(incidence_bit(6)|incidence_bit(5)|incidence_bit(2)) : all_incidences;
        for (unsigned quadrant=0;quadrant<4;++quadrant)
            rectangle_curve_critical_angles(polygon,b3_coordinates(polygon,c,quadrant,branch),
                quadrant,begin,end,stationary,boundary,true,{},features);
        // The two endpoint curves implement the finite-edge clamped branches.
        // Their stationary points must be solved too, not just the transitions
        // at which the unconstrained midpoint first reaches an endpoint.
        auto angles=stationary; angles.insert(boundary.begin(),boundary.end());
        angles.insert(visibility.begin(),visibility.end()); angles.insert(begin); angles.insert(end);
        for (const auto& angle:angles) if (const auto r=b3_rectangle_at_event(polygon,c,angle,branch))
            if (candidate_contained(polygon,*r)) result.push_back({c,*r,branch,
                stationary.count(angle)!=0,boundary.count(angle)!=0 || angle==begin || angle==end,
                visibility.count(angle)!=0});
    }
    return result;
}

// Exactly the triplets prescribed by Section 4.6, not arbitrary corner/side
// bases. All four directed charts are solved by the evaluator above. The
// visitor can stream results without retaining a polygon-size candidate list.
template<class Visitor>
void visit_exact_b3_candidates(const Polygon& polygon,Visitor&& visitor,
                               const EventAngle& begin=EventAngle::begin()) {
    std::vector<paper::VertexRef> reflex;
    std::vector<paper::EdgeRef> edges;
    auto ring=[&](const Ring& r,std::size_t id) {
        for (std::size_t i=0;i<r.size();++i) {
            const auto a=event_geometry::exact(r[(i+r.size()-1)%r.size()]);
            const auto b=event_geometry::exact(r[i]),c=event_geometry::exact(r[(i+1)%r.size()]);
            if (event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0)
                reflex.push_back({id,i});
            edges.push_back({id,i});
        }
    };
    ring(polygon.outer,0); for (std::size_t i=0;i<polygon.holes.size();++i) ring(polygon.holes[i],i+1);
    for (const auto u:reflex) for (const auto v:reflex) if (u!=v) for (const auto e:edges)
        for (const auto& candidate:certify_b3_candidates(polygon,{u,v,e},begin)) visitor(candidate);
}
} // namespace projectmir::detail::events
