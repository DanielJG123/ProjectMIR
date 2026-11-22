#pragma once

#include "source_ray_events.hpp"

namespace projectmir::detail::events {
struct SourceActiveInterval {
    EventAngle begin,end;
    bool starts_at_activation{},ends_at_deactivation{};
};

// Section 4.3's interval I: the source is a reflex vertex and the WHOLE
// local lower half-plane lies inside the polygon near it. Positive axis rays
// alone are insufficient: the excluded wedge can lie between two axes.
inline bool source_locally_supports_rectangle(const Polygon& polygon,paper::VertexRef source,
    const EventAngle& angle,bool after) {
    const auto& ring=source.ring==0 ? polygon.outer : polygon.holes.at(source.ring-1);
    const auto n=ring.size();
    const auto u=event_geometry::exact(ring.at(source.vertex));
    const auto p=event_geometry::exact(ring.at((source.vertex+n-1)%n));
    const auto q=event_geometry::exact(ring.at((source.vertex+1)%n));
    if (event_geometry::cross(event_geometry::difference(u,p),event_geometry::difference(q,u))>=0) return false;
    return interior_detail::side_sign(vertex_alignment_equation(u,p,angle.quadrant(),true),angle,after)>0 &&
           interior_detail::side_sign(vertex_alignment_equation(u,q,angle.quadrant(),true),angle,after)>0;
}

// In the source's tangent interval the three physical rays (left, down,
// right) must be positive; the down ray occurs in both local frames. Contact changes
// inside an active interval do not split it. Endpoint flags distinguish real
// lifecycle boundaries from cuts imposed by the caller.
inline std::vector<SourceActiveInterval> source_active_intervals(const Polygon& polygon,
    paper::VertexRef source,const EventAngle& begin,const EventAngle& end) {
    if (!(begin<end) || begin.shifted_quarters(4)<end)
        throw std::invalid_argument("source interval search requires an increasing interval of at most one turn");
    const SourceRayIndex left(polygon,source,RayFootKind::left),down(polygon,source,RayFootKind::down);
    auto active=[&](const EventAngle& angle,bool after) {
        if (!source_locally_supports_rectangle(polygon,source,angle,after)) return false;
        for (bool right:{false,true}) for (const auto* rays:{&left,&down})
            if (!rays->side_at(angle,after,right).active) return false;
        return true;
    };
    std::vector<EventAngle> cuts{begin,end};
    for (bool right:{false,true}) for (const auto* rays:{&left,&down}) {
        const auto origin=right ? begin.shifted_quarters(1) : begin;
        for (const auto& moment:rays->moments()) {
            auto angle=EventAngle::at(origin.lap(),moment.angle.quadrant(),moment.angle.coordinate());
            if (right) angle=angle.shifted_quarters(-1);
            if (angle<begin) angle=angle.shifted_quarters(4);
            if (begin<angle && angle<end) cuts.push_back(std::move(angle));
        }
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    std::vector<SourceActiveInterval> result;
    for (std::size_t i=0;i+1<cuts.size();++i) {
        if (!active(cuts[i],true)) continue;
        if (!result.empty() && result.back().end==cuts[i]) result.back().end=cuts[i+1];
        else result.push_back({cuts[i],cuts[i+1],!active(cuts[i],false),false});
        result.back().ends_at_deactivation=!active(cuts[i+1],true);
    }
    return result;
}
} // namespace projectmir::detail::events
