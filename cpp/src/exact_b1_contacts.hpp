#pragma once

// Paper Section 4.4's top/left/bottom/right tip relation at one exact
// rational orientation. This discovers determining-set *possibilities* from
// the double staircase; it does not optimize over their lifetimes or claim
// rectangle containment. It is private until MC/BC evaluation is complete.
#include "exact_topology_sweep.hpp"

#include <array>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace projectmir::detail::events {

struct ExactB1Contacts {
    paper::VertexRef top,left,bottom,right;
};

using B1ContactKey = std::array<std::size_t,8>;
inline B1ContactKey b1_key(const ExactB1Contacts& contacts) {
    return {contacts.top.ring,contacts.top.vertex,
            contacts.left.ring,contacts.left.vertex,
            contacts.bottom.ring,contacts.bottom.vertex,
            contacts.right.ring,contacts.right.vertex};
}

inline std::vector<std::size_t> extremal_indices(const ExactStaircase& chain) {
    std::vector<std::size_t> indices{0};
    for (std::size_t i=1; i+1<chain.nodes.size(); ++i)
        if (chain.nodes[i].polygon_vertex) indices.push_back(i);
    if (chain.nodes.size()>1) indices.push_back(chain.nodes.size()-1);
    return indices;
}

inline bool exact_top_contact_active(const Polygon& polygon, paper::VertexRef source,
                                     unsigned quadrant, const ExactRational& t) {
    const Ring& ring=source.ring==0 ? polygon.outer : polygon.holes.at(source.ring-1);
    const std::size_t i=source.vertex;
    const auto before=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
    const auto vertex=event_geometry::exact(ring.at(i));
    const auto after=event_geometry::exact(ring[(i+1)%ring.size()]);
    if (event_geometry::cross(event_geometry::difference(vertex,before),
                              event_geometry::difference(after,vertex))>=0) return false;
    const auto u=local_coordinates(vertex,quadrant,t);
    const auto a=local_coordinates(before,quadrant,t);
    const auto b=local_coordinates(after,quadrant,t);
    return a.y>=u.y && b.y>=u.y;
}

inline std::vector<ExactB1Contacts> exact_b1_contact_possibilities(
    const Polygon& polygon, const ExactStaircase& left,
    const ExactStaircase& right) {
    if (left.source!=right.source || left.chart!=right.chart ||
        right.quadrant!=(left.quadrant+1)%4)
        throw std::invalid_argument("B1 extraction needs one directed double-staircase snapshot");
    if (!exact_top_contact_active(polygon,left.source,left.quadrant,left.chart)) return {};
    const auto left_ext=extremal_indices(left);
    const auto right_ext=extremal_indices(right);
    const Ring& source_ring=left.source.ring==0 ? polygon.outer :
                            polygon.holes.at(left.source.ring-1);
    const auto u=local_coordinates(event_geometry::exact(source_ring.at(left.source.vertex)),
                                    left.quadrant,left.chart);
    std::set<B1ContactKey> seen;
    std::vector<ExactB1Contacts> result;
    for (std::size_t i=0; i+1<left_ext.size(); ++i) {
        const auto& p=left.nodes[left_ext[i]];
        const auto& q=left.nodes[left_ext[i+1]];
        if (!p.is_tip || !q.is_tip || !p.polygon_vertex || !q.polygon_vertex) continue;
        const ExactRational left_x=p.point.x,bottom_y=q.point.y;
        for (std::size_t j=0; j+1<right_ext.size(); ++j) {
            const auto& a=right.nodes[right_ext[j]];
            const auto& v=right.nodes[right_ext[j+1]];
            if (!v.is_tip || !v.polygon_vertex ||
                q.point.y<a.point.x || q.point.y>v.point.x) continue;
            // Quarter-turn identity: right.X == left.Y and right.Y == -left.X.
            const ExactRational right_x=-v.point.y;
            const ExactRational right_y=v.point.x;
            if (!(left_x<u.x && u.x<right_x && bottom_y<u.y &&
                  bottom_y<p.point.y && p.point.y<u.y &&
                  left_x<q.point.x && q.point.x<right_x &&
                  bottom_y<right_y && right_y<u.y)) continue;
            const ExactB1Contacts contacts{left.source,*p.polygon_vertex,
                                            *q.polygon_vertex,*v.polygon_vertex};
            if (seen.insert(b1_key(contacts)).second) result.push_back(contacts);
        }
    }
    return result;
}

struct ExactB1StructuralInterval {
    ExactB1Contacts contacts;
    EventAngle begin,end;
};

// Maximal unions of adjacent open cells in which the SAME directed B1 contact
// relation is present. Boundaries are exact event keys, not rounded angles.
// Event-only relations, contact-family feasibility and MC/BC optimization are
// not included; these intervals are not a list of LMRs.
inline std::vector<ExactB1StructuralInterval> exact_b1_structural_intervals(
    const Polygon& polygon, paper::VertexRef source,
    const ExactEventCatalogue& catalogue) {
    const auto& moments=catalogue.moments();
    std::map<B1ContactKey,std::pair<ExactB1Contacts,EventAngle>> active;
    std::vector<ExactB1StructuralInterval> closed;
    for (std::size_t i=0; i+1<moments.size(); ++i) {
        const auto& begin=moments[i];
        const auto& end=moments[i+1];
        const auto t=rational_chart_between(begin.angle,end.angle);
        const unsigned q=begin.angle.quadrant();
        const auto left=exact_staircase(polygon,source,q,t);
        const auto right=exact_staircase(polygon,source,(q+1)%4,t);
        std::map<B1ContactKey,ExactB1Contacts> present;
        for (const auto& contacts : exact_b1_contact_possibilities(polygon,left,right))
            present.emplace(b1_key(contacts),contacts);
        for (auto it=active.begin(); it!=active.end();) {
            if (present.count(it->first)) { ++it; continue; }
            closed.push_back({it->second.first,it->second.second,begin.angle});
            it=active.erase(it);
        }
        for (const auto& item : present)
            active.emplace(item.first,std::make_pair(item.second,begin.angle));
    }
    if (!moments.empty())
        for (const auto& item : active)
            closed.push_back({item.second.first,item.second.second,moments.back().angle});
    return closed;
}

} // namespace projectmir::detail::events
