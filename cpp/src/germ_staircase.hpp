#pragma once

#include "exact_staircase.hpp"
#include "ray_step_geometry.hpp"

namespace projectmir::detail::events {
// One-time right-limit initialization at an activation/request boundary.
// Uses the exact ordered field of rational functions, with no sampled angle.
// Ordinary event updates never call this constructor.
inline std::vector<StepTopology> initial_staircase_after(const Polygon& polygon,paper::VertexRef source,
    paper::EdgeRef left_edge,paper::EdgeRef down_edge,const EventAngle& angle) {
    using namespace ray_shift_detail;
    std::vector<FrontierVertex<GermPoint>> vertices;
    std::vector<FrontierEdge<GermPoint>> edges;
    auto append=[&](const Ring& ring,std::size_t r) {
        for (std::size_t i=0;i<ring.size();++i) {
            const auto a=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
            const auto b=event_geometry::exact(ring[i]);
            const auto c=event_geometry::exact(ring[(i+1)%ring.size()]);
            const bool tip=event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0;
            vertices.push_back({local_point(ring[i],angle),{r,i},tip});
            edges.push_back({local_point(ring[i],angle),local_point(ring[(i+1)%ring.size()],angle),{r,i}});
        }
    };
    append(polygon.outer,0);
    for (std::size_t r=0;r<polygon.holes.size();++r) append(polygon.holes[r],r+1);
    struct Snapshot { std::vector<FrontierNode<GermPoint>> nodes; };
    const Snapshot snapshot{staircase_frontier(local_point(interior_detail::vertex(polygon,source),angle),
        moving_foot(polygon,source,left_edge,angle,true,true),moving_foot(polygon,source,down_edge,angle,false,true),
        vertices,edges)};
    return step_topology(snapshot);
}
} // namespace projectmir::detail::events
