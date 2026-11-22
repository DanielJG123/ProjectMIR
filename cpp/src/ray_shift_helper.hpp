#pragma once

// One-sided version of the helper construction in Section 4.2, Lemma 12.
// This is built ONLY for a left-ray jump, not for ordinary local step events.
#include "ray_step_geometry.hpp"
#include "staircase_frontier.hpp"

namespace projectmir::detail::events::ray_shift_detail {

struct LeftRayHelper {
    GermPoint origin,left,down;
    std::vector<FrontierNode<GermPoint>> nodes;
    std::size_t polygon_vertices{};
};

// At the event q.Y=u.Y. On the AFTER side q moves above the main top edge.
// Using S(q) literally on that side can hide a vertex in the narrow strip
// between its left foot and the main left foot. Use w=(q.X,u.Y) instead:
// w equals q at the event and its top/left boundary matches the main chain.
// Its right boundary stops at q.X, strictly BEFORE the retained main endpoint.
// Thus this helper cannot reconstruct the unchanged main suffix.
//
// The certified main left-ray segment contains w, establishing that w is
// inside the domain. Its first downward exit is found by an exact O(n) scan.
// A persistent downward vertex hit is impossible: w.X is q.X, and distinct
// fixed polygon vertices cannot have identical rotating X coordinates.
// Construction below is O(n^2) ordered-field operations, NOT the paper's
// linear-time prepared helper. No numeric perturbation or angular tolerance.
inline LeftRayHelper left_ray_helper(const Polygon& polygon,paper::VertexRef source,
    paper::VertexRef released,paper::EdgeRef left_support,const EventAngle& angle) {
    using namespace interior_detail;
    const auto u=local_point(vertex(polygon,source),angle);
    const auto q=local_point(vertex(polygon,released),angle);
    const GermPoint w{q.x,u.y};
    const auto support=edge(polygon,left_support);
    const auto p=local_point(support.first,angle),r=local_point(support.second,angle);
    supported(p.y!=r.y,"left-ray helper has a parallel left support");
    const auto fraction=(u.y-p.y)/(r.y-p.y);
    supported(fraction>0 && fraction<1,"left-ray helper has a noninterior left foot");
    const GermPoint left{p.x+fraction*(r.x-p.x),u.y};
    supported(left.x<w.x && w.x<u.x && w.y<q.y,
              "left-ray helper origin is not inside the released horizontal segment");

    std::vector<FrontierVertex<GermPoint>> vertices;
    std::vector<FrontierEdge<GermPoint>> edges;
    auto append=[&](const Ring& ring,std::size_t id) {
        engine_detail::require(ring.size()>=3,"left-ray helper needs nonempty rings");
        std::vector<GermPoint> points;
        points.reserve(ring.size());
        for (auto point:ring) points.push_back(local_point(point,angle));
        for (std::size_t i=0;i<ring.size();++i) {
            const auto a=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
            const auto b=event_geometry::exact(ring[i]);
            const auto c=event_geometry::exact(ring[(i+1)%ring.size()]);
            const bool tip=event_geometry::cross(event_geometry::difference(b,a),
                                                 event_geometry::difference(c,b))<0;
            vertices.push_back({points[i],{id,i},tip});
            edges.push_back({points[i],points[(i+1)%ring.size()],{id,i}});
        }
    };
    append(polygon.outer,0);
    for (std::size_t i=0;i<polygon.holes.size();++i) append(polygon.holes[i],i+1);

    std::optional<EventGerm> down_y;
    for (const auto& edge:edges) {
        // Canonical rings keep the domain on the directed edge's left.
        if (edge.b.x<=edge.a.x) continue;
        const auto s=(w.x-edge.a.x)/(edge.b.x-edge.a.x);
        if (s<=0 || s>=1) continue;
        const auto y=edge.a.y+s*(edge.b.y-edge.a.y);
        if (y>=w.y) continue;
        supported(!down_y || y!=*down_y,"left-ray helper has coincident first-exit supports");
        if (!down_y || *down_y<y) down_y=y;
    }
    supported(down_y.has_value(),"left-ray helper has no positive downward exit");
    const GermPoint down{w.x,*down_y};
    auto nodes=staircase_frontier(w,left,down,vertices,edges);
    return {w,left,down,std::move(nodes),vertices.size()};
}

} // namespace projectmir::detail::events::ray_shift_detail
