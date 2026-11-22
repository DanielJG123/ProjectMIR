#pragma once

// Exact geometric prerequisite for the source-ray events of Section 4.2.
// This is a correctness-first O(n) support query, not a staircase rebuild or
// the paper's preprocessed logarithmic ray-shooting structure.
#include "interior_step_events.hpp"

namespace projectmir::detail::events {

struct SourceRaySide {
    // The ray has a positive initial segment in the domain in the requested
    // open one-sided angular neighborhood. This is NOT the activation test
    // for a whole double staircase or for a particular rectangle family.
    bool active{};
    std::optional<paper::EdgeRef> edge;
    friend bool operator==(const SourceRaySide& a,const SourceRaySide& b) {
        return a.active==b.active && a.edge==b.edge;
    }
    friend bool operator!=(const SourceRaySide& a,const SourceRaySide& b) {
        return !(a==b);
    }
};

struct SourceRayWork {
    std::size_t edges_tested{};
    std::size_t parameter_comparisons{};
};

namespace source_ray_detail {

// Coordinates are in the FIXED rational quarter-turn frame. The rotating
// left/down directions are (-1,-t) and (t,-1); multiplication by a positive
// normalization has no effect on any orientation or intersection parameter
// comparison. In particular, these are not the rotating local X/Y values.
inline EventEquation cross_with_direction(const event_geometry::ExactPoint& v,
                                         RayFootKind foot) {
    return foot==RayFootKind::left ? EventEquation{v.y,-v.x,0} :
                                    EventEquation{-v.x,-v.y,0};
}

inline bool source_is_active(const event_geometry::ExactPoint& incoming,
    const event_geometry::ExactPoint& outgoing,const EventAngle& angle,
    RayFootKind foot,bool after) {
    using namespace event_geometry;
    if ((incoming.x==0 && incoming.y==0) || (outgoing.x==0 && outgoing.y==0))
        throw std::invalid_argument("source-ray source has a zero-length incident edge");
    const auto turn=cross(incoming,outgoing);
    const auto dot=incoming.x*outgoing.x+incoming.y*outgoing.y;
    if (turn==0 && dot<=0)
        throw std::invalid_argument("source-ray source has a backtracking boundary");
    const int a=interior_detail::side_sign(cross_with_direction(incoming,foot),angle,after);
    const int b=interior_detail::side_sign(cross_with_direction(outgoing,foot),angle,after);
    // A nonzero edge cannot remain parallel to a rotating ray on an open
    // angular interval. Equality at the root is resolved by its derivative.
    if (!a || !b) throw std::logic_error("persistent source-ray incident-edge alignment");
    // Canonical winding puts the domain on the LEFT of every directed edge,
    // including hole edges. A convex domain corner is the intersection of
    // these halfplanes; a reflex corner is their union. A flat continuation
    // has a single interior halfplane.
    if (turn>0) return a>0 && b>0;
    if (turn<0) return a>0 || b>0;
    return a>0;
}

} // namespace source_ray_detail

// Return the first-exit EDGE immediately before/after a LOCAL directed angle.
// The right staircase's caller must first shift its global angle by pi/2.
// Exact rational/quadratic evaluation and one-sided Taylor signs handle ray
// contacts, collinear vertices, and quarter-turn cuts without selecting any
// epsilon or perturbed numeric angle. A source-incident edge has ray parameter
// identically zero and is excluded from positive exits.
//
// Preconditions: a valid bounded polygon, outer CCW and holes CW, disjoint
// simple rings, no repeated vertices or touching boundaries. Ring sizes,
// finite coordinates, zero-length edges, and source backtracking are checked;
// polygon simplicity and canonical winding are NOT revalidated here.
//
// This is deliberately a one-sided result. At the event itself a closed ray
// can overlap a boundary or pass through a tangent vertex, so its exact foot
// need not be either one-sided limiting foot. Use a closed-domain query for
// that event-only geometry; do not reinterpret this result as an at-root hit.
// O(n) arithmetic/sign operations, O(1) auxiliary storage, separate bit cost.
inline SourceRaySide source_ray_side(const Polygon& polygon,paper::VertexRef source,
    const EventAngle& angle,RayFootKind foot,bool after,SourceRayWork* work=nullptr) {
    if (foot!=RayFootKind::left && foot!=RayFootKind::down)
        throw std::invalid_argument("unknown source-ray foot kind");
    if (source.ring>polygon.holes.size())
        throw std::invalid_argument("source-ray source ring is out of range");
    const auto& source_ring=interior_detail::ring(polygon,source.ring);
    if (source_ring.size()<3 || source.vertex>=source_ring.size())
        throw std::invalid_argument("source-ray source vertex is out of range");
    auto fixed=[&](Point point) {
        return quarter_coordinates(event_geometry::exact(point),angle.quadrant());
    };
    const auto u=fixed(source_ring[source.vertex]);
    const auto prev=fixed(source_ring[(source.vertex+source_ring.size()-1)%source_ring.size()]);
    const auto next=fixed(source_ring[(source.vertex+1)%source_ring.size()]);
    const bool active=source_ray_detail::source_is_active(
        event_geometry::difference(u,prev),event_geometry::difference(next,u),angle,foot,after);

    std::optional<paper::EdgeRef> best;
    ExactRational best_numerator{};
    EventEquation best_denominator;
    auto visit_ring=[&](const Ring& ring,std::size_t ring_id) {
        if (ring.size()<3) throw std::invalid_argument("source-ray query needs nonempty polygon rings");
        for (std::size_t i=0;i<ring.size();++i) {
            if (work) ++work->edges_tested;
            const auto p=fixed(ring[i]),q=fixed(ring[(i+1)%ring.size()]);
            const auto edge=event_geometry::difference(q,p);
            if (edge.x==0 && edge.y==0)
                throw std::invalid_argument("source-ray query has a zero-length edge");
            // Validate all input edges even for an immediately outward ray.
            // A later exterior->interior->exterior crossing must not become
            // a positive "first exit" when the ray starts outside the domain.
            if (!active) continue;
            const auto offset=event_geometry::difference(p,u);
            const auto edge_cross_direction=source_ray_detail::cross_with_direction(edge,foot);
            const EventEquation denominator{-edge_cross_direction.constant,
                                             -edge_cross_direction.linear,0};
            // s=cross(p-u,e)/cross(d,e), r=cross(p-u,d)/cross(d,e).
            // Domain-to-exterior crossings have cross(e,d)<0, hence D>0.
            // Keeping only those makes positive s and finite 0<r<1 explicit.
            if (interior_detail::side_sign(denominator,angle,after)<=0) continue;
            const ExactRational numerator=event_geometry::cross(offset,edge);
            if (numerator<=0) continue;
            const auto edge_parameter=source_ray_detail::cross_with_direction(offset,foot);
            if (interior_detail::side_sign(edge_parameter,angle,after)<=0) continue;
            const EventEquation remainder{denominator.constant-edge_parameter.constant,
                                           denominator.linear-edge_parameter.linear,0};
            if (interior_detail::side_sign(remainder,angle,after)<=0) continue;
            bool nearer=!best;
            if (best) {
                if (work) ++work->parameter_comparisons;
                // Both denominators are strictly positive on the requested
                // side. The sign of s-new minus s-best is this LINEAR sign;
                // equality only at the root is resolved by its derivative.
                const EventEquation difference{
                    numerator*best_denominator.constant-best_numerator*denominator.constant,
                    numerator*best_denominator.linear-best_numerator*denominator.linear,0};
                const int order=interior_detail::side_sign(difference,angle,after);
                if (!order)
                    throw std::invalid_argument("distinct source-ray exit edges overlap persistently");
                nearer=order<0;
            }
            if (nearer) {
                best=paper::EdgeRef{ring_id,i};
                best_numerator=numerator;
                best_denominator=denominator;
            }
        }
    };
    visit_ring(polygon.outer,0);
    for (std::size_t r=0;r<polygon.holes.size();++r) visit_ring(polygon.holes[r],r+1);
    if (!active) return {};
    if (!best) throw std::logic_error("active source ray has no exit in a bounded canonical domain");
    return {true,best};
}

} // namespace projectmir::detail::events
