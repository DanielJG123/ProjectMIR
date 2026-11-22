#pragma once

#include "event_equations.hpp"
#include "event_engine.hpp"
#include "staircase_frontier.hpp"

namespace projectmir::detail::events {
using ExactStaircaseNode=FrontierNode<event_geometry::ExactPoint>;
struct ExactStaircase {
    paper::VertexRef source;
    unsigned quadrant{};
    ExactRational chart{};
    event_geometry::ExactPoint left_foot,down_foot;
    std::vector<ExactStaircaseNode> nodes;
};
inline event_geometry::ExactPoint inverse_quarter_coordinates(
    const event_geometry::ExactPoint& p,unsigned quadrant) {
    switch (quadrant) {
        case 0: return p;
        case 1: return {-p.y,p.x};
        case 2: return {-p.x,-p.y};
        case 3: return {p.y,-p.x};
        default: throw std::invalid_argument("staircase quadrant out of range");
    }
}
inline event_geometry::ExactPoint local_coordinates(
    const event_geometry::ExactPoint& p,unsigned quadrant,const ExactRational& t) {
    const auto q=quarter_coordinates(p,quadrant);
    return {q.x+t*q.y,q.y-t*q.x};
}
// Valid canonical rings (outer CCW, holes CW) are a caller precondition.
inline ExactStaircase exact_staircase(const Polygon& polygon,paper::VertexRef source,
                                    unsigned quadrant,const ExactRational& t) {
    using Point=event_geometry::ExactPoint;
    if (quadrant>3 || t<0) throw std::invalid_argument("invalid exact staircase chart");
    const auto& ring=source.ring==0 ? polygon.outer : polygon.holes.at(source.ring-1);
    const auto origin=event_geometry::exact(ring.at(source.vertex));
    const event_geometry::ExactDomain domain(polygon);
    const auto left=domain.first_exit(origin,inverse_quarter_coordinates({-1,-t},quadrant));
    const auto down=domain.first_exit(origin,inverse_quarter_coordinates({t,-1},quadrant));
    ExactStaircase result{source,quadrant,t,local_coordinates(left.point,quadrant,t),
                          local_coordinates(down.point,quadrant,t),{}};
    std::vector<FrontierVertex<Point>> vertices;
    std::vector<FrontierEdge<Point>> edges;
    auto append=[&](const Ring& ring,std::size_t r) {
        for (std::size_t i=0;i<ring.size();++i) {
            const auto a=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
            const auto b=event_geometry::exact(ring[i]);
            const auto c=event_geometry::exact(ring[(i+1)%ring.size()]);
            const bool tip=event_geometry::cross(event_geometry::difference(b,a),
                                                 event_geometry::difference(c,b))<0;
            const auto local=local_coordinates(b,quadrant,t);
            vertices.push_back({local,{r,i},tip});
            edges.push_back({local,local_coordinates(c,quadrant,t),{r,i}});
        }
    };
    append(polygon.outer,0);
    for (std::size_t r=0;r<polygon.holes.size();++r) append(polygon.holes[r],r+1);
    result.nodes=staircase_frontier(local_coordinates(origin,quadrant,t),result.left_foot,
                                    result.down_foot,vertices,edges);
    return result;
}

// Shared conversion used by one-time maintained-state initialization and by
// the test-only snapshot audit. It does not discover or update any events.
struct StepTopology {
    Endpoint first,last;
    std::optional<paper::EdgeRef> oblique;
    friend bool operator==(const StepTopology& a,const StepTopology& b) {
        return a.first==b.first && a.last==b.last && a.oblique==b.oblique;
    }
};
template<class Snapshot>
inline std::vector<StepTopology> step_topology(const Snapshot& snapshot) {
    if (snapshot.nodes.empty()) throw std::invalid_argument("empty exact staircase snapshot");
    std::vector<std::size_t> extremal{0};
    for (std::size_t i=1;i+1<snapshot.nodes.size();++i)
        if (snapshot.nodes[i].polygon_vertex) extremal.push_back(i);
    if (snapshot.nodes.size()>1) extremal.push_back(snapshot.nodes.size()-1);
    std::vector<StepTopology> result;
    for (std::size_t i=0;i+1<extremal.size();++i) {
        const auto first=extremal[i],last=extremal[i+1];
        const auto a=i==0 ? Endpoint::left() : Endpoint::at_vertex(*snapshot.nodes[first].polygon_vertex);
        const auto b=i+2==extremal.size() ? Endpoint::down() : Endpoint::at_vertex(*snapshot.nodes[last].polygon_vertex);
        std::optional<paper::EdgeRef> oblique;
        for (std::size_t j=first+1;j<=last;++j)
            if (snapshot.nodes[j].incoming==paper::StaircaseSegmentKind::oblique) {
                if (oblique && *oblique!=*snapshot.nodes[j].boundary_edge)
                    throw std::logic_error("one staircase step has multiple oblique supports");
                oblique=snapshot.nodes[j].boundary_edge;
            }
        result.push_back({a,b,oblique});
    }
    if (result.empty()) result.push_back({Endpoint::left(),Endpoint::down(),std::nullopt});
    return result;
}
inline std::vector<StepSpec> instantiate_steps(const std::vector<StepTopology>& topology,InstanceId& next_id) {
    std::vector<StepSpec> steps;
    for (const auto& step:topology) steps.push_back({next_id++,step.first,step.last,step.oblique});
    engine_detail::validate_chain(steps);
    return steps;
}
} // namespace projectmir::detail::events
