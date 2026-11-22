#pragma once

// One-sided geometry for ray-shift ranges, including a step with BOTH moving
// ray feet. The latter is outside endpoint_geometry.hpp's cubic degree bound.
#include "event_germ.hpp"
#include "interior_step_events.hpp"

namespace projectmir::detail::events::ray_shift_detail {

struct GermPoint { EventGerm x,y; };

inline GermPoint local_point(Point point,const EventAngle& angle,bool after=true) {
    const auto p=quarter_coordinates(event_geometry::exact(point),angle.quadrant());
    const auto t=EventGerm::variable(angle,after);
    return {EventGerm(p.x)+t*EventGerm(p.y),EventGerm(p.y)-t*EventGerm(p.x)};
}

// First-exit ownership must be certified by the caller. This only validates
// the finite, positive intersection in the requested open neighborhood.
inline GermPoint moving_foot(const Polygon& polygon,paper::VertexRef source,
    paper::EdgeRef support,const EventAngle& angle,bool left,bool after) {
    using namespace interior_detail;
    const auto u=local_point(vertex(polygon,source),angle,after);
    const auto endpoints=edge(polygon,support);
    const auto p=local_point(endpoints.first,angle,after),q=local_point(endpoints.second,angle,after);
    const auto denominator=left ? q.y-p.y : q.x-p.x;
    supported(denominator!=0,"ray-step foot has a parallel support");
    const auto s=(left ? u.y-p.y : u.x-p.x)/denominator;
    supported(s>0 && s<1,"ray-step foot is not inside its finite support");
    const GermPoint foot{p.x+s*(q.x-p.x),p.y+s*(q.y-p.y)};
    supported(left ? foot.x<u.x : foot.y<u.y,"ray-step foot has nonpositive length");
    return foot;
}

// Same finite-support predicate as the one-foot endpoint kernel, but without
// imposing a cubic numerator bound. Its constant-sized candidate set must
// come from geometrically certified old steps/helper links. It is NOT a
// visibility query: coincident or hidden compatible supports are not guessed.
inline std::optional<paper::EdgeRef> step_support(const Polygon& polygon,paper::VertexRef source,
    Endpoint first,Endpoint last,paper::EdgeRef left_edge,paper::EdgeRef down_edge,
    const std::vector<paper::EdgeRef>& candidates,const EventAngle& angle,bool after) {
    using namespace interior_detail;
    supported((first.kind==EndpointKind::vertex || first.kind==EndpointKind::left_foot) &&
              (last.kind==EndpointKind::vertex || last.kind==EndpointKind::down_foot),
              "ray-step support has invalid endpoint roles");
    const auto a=first.kind==EndpointKind::vertex ? local_point(vertex(polygon,first.vertex),angle,after) :
        moving_foot(polygon,source,left_edge,angle,true,after);
    const auto b=last.kind==EndpointKind::vertex ? local_point(vertex(polygon,last.vertex),angle,after) :
        moving_foot(polygon,source,down_edge,angle,false,after);
    supported(a.x<b.x && b.y<a.y,"ray-step support has collapsed dimensions");
    std::optional<paper::EdgeRef> result;
    for (const auto& ref:candidates) {
        const auto endpoints=edge(polygon,ref);
        const auto p=local_point(endpoints.first,angle,after),q=local_point(endpoints.second,angle,after);
        if (!(p.x<q.x && q.y<p.y && p.x<=a.x && a.x<=q.x && q.y<=b.y && b.y<=p.y)) continue;
        auto side=[&](const GermPoint& point) {
            return (q.x-p.x)*(point.y-p.y)-(q.y-p.y)*(point.x-p.x);
        };
        if (side(a)<0 || side(b)<0 || side({a.x,b.y})>=0) continue;
        supported(!result || *result==ref,"multiple ray-step supports need a compound visibility planner");
        result=ref;
    }
    return result;
}

} // namespace projectmir::detail::events::ray_shift_detail
