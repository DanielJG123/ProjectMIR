#pragma once

#include "exact_b1_contacts.hpp"
#include "algebraic_staircase.hpp"

namespace projectmir::detail::events {
inline bool algebraic_top_contact_active(const Polygon& polygon,paper::VertexRef source,
                                         const EventAngle& angle) {
    const auto& ring=source.ring==0 ? polygon.outer : polygon.holes.at(source.ring-1);
    const auto i=source.vertex;
    const auto a=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
    const auto b=event_geometry::exact(ring.at(i));
    const auto c=event_geometry::exact(ring[(i+1)%ring.size()]);
    if (event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))>=0)
        return false;
    const auto u=algebraic_local_point(ring[i],angle);
    return algebraic_local_point(ring[(i+ring.size()-1)%ring.size()],angle).y>=u.y &&
           algebraic_local_point(ring[(i+1)%ring.size()],angle).y>=u.y;
}

inline bool on_algebraic_chain(const AlgebraicStaircase& chain,const AlgebraicPoint& point) {
    for (std::size_t i=1;i<chain.nodes.size();++i) {
        const auto& a=chain.nodes[i-1].point; const auto& b=chain.nodes[i].point;
        if (a.x<=point.x && point.x<=b.x && b.y<=point.y && point.y<=a.y &&
            (point.x-a.x)*(b.y-a.y)==(point.y-a.y)*(b.x-a.x)) return true;
    }
    return false;
}

// At an event, a step may be split by additional aligned tips. Discover
// side-support alternatives from actual frontier incidences: the left hinge
// and the opposite bottom corner must both lie on their respective chains.
// This includes plateaus while excluding corners cut off by oblique links.
inline std::vector<ExactB1Contacts> event_b1_contact_possibilities(
    const Polygon& polygon,const AlgebraicStaircase& left,const AlgebraicStaircase& right) {
    if (left.source!=right.source || right.angle!=left.angle.shifted_quarters(1))
        throw std::invalid_argument("event B1 query requires directed double staircases");
    if (!algebraic_top_contact_active(polygon,left.source,left.angle)) return {};
    const auto& ring=left.source.ring==0 ? polygon.outer : polygon.holes.at(left.source.ring-1);
    const auto u=algebraic_local_point(ring.at(left.source.vertex),left.angle);
    std::vector<ExactB1Contacts> result;
    std::set<B1ContactKey> seen;
    for (std::size_t i=0;i<left.nodes.size();++i) {
        const auto& p=left.nodes[i];
        if (!p.is_tip || !p.polygon_vertex || *p.polygon_vertex==left.source) continue;
        for (std::size_t j=i+1;j<left.nodes.size();++j) {
            const auto& q=left.nodes[j];
            if (!q.is_tip || !q.polygon_vertex || *q.polygon_vertex==left.source ||
                !on_algebraic_chain(left,{p.point.x,q.point.y})) continue;
            for (const auto& v:right.nodes) {
                if (!v.is_tip || !v.polygon_vertex || *v.polygon_vertex==left.source ||
                    *v.polygon_vertex==*p.polygon_vertex || *v.polygon_vertex==*q.polygon_vertex)
                    continue;
                const auto right_x=-v.point.y,right_y=v.point.x;
                if (!(p.point.x<right_x && q.point.y<u.y &&
                      p.point.x<=u.x && u.x<=right_x &&
                      q.point.y<=p.point.y && p.point.y<=u.y &&
                      p.point.x<=q.point.x && q.point.x<=right_x &&
                      q.point.y<=right_y && right_y<=u.y)) continue;
                if (!on_algebraic_chain(right,{q.point.y,v.point.y})) continue;
                const ExactB1Contacts contacts{left.source,*p.polygon_vertex,*q.polygon_vertex,*v.polygon_vertex};
                if (seen.insert(b1_key(contacts)).second) result.push_back(contacts);
            }
        }
    }
    return result;
}
} // namespace projectmir::detail::events
