#pragma once

// Global, exact event *possibilities* for the private staircase workstream.
// This intentionally overgenerates: finite-edge/visibility/activity guards
// and a completeness proof for the paper's C/L events are still outstanding.
#include "exact_staircase.hpp"

#include <map>
#include <optional>
#include <stdexcept>
#include <vector>

namespace projectmir::detail::events {

enum class PossibilityKind { horizontal_alignment, vertical_alignment, hinge_edge };
struct EventPossibility {
    PossibilityKind kind;
    paper::VertexRef first, second;
    std::optional<paper::EdgeRef> edge;
};
struct PersistentPossibility {
    unsigned quadrant;
    EventPossibility feature;
};
struct CatalogueMoment {
    EventAngle angle;
    std::vector<EventPossibility> possibilities; // all coincident witnesses
};

// Every polygon vertex and boundary edge, including holes, participates.
// These records are not EventCertificates: a support-line incidence alone
// cannot authorize a change to a currently active staircase step.
class ExactEventCatalogue {
public:
    explicit ExactEventCatalogue(const Polygon& polygon) {
        struct Vertex { paper::VertexRef ref; event_geometry::ExactPoint point; };
        struct Edge { paper::EdgeRef ref; event_geometry::ExactPoint a,b; };
        std::vector<Vertex> vertices;
        std::vector<Edge> edges;
        auto append_ring = [&](const Ring& ring, std::size_t ring_id) {
            if (ring.size() < 3)
                throw std::invalid_argument("event catalogue requires rings with at least three vertices");
            for (std::size_t i=0; i<ring.size(); ++i) {
                vertices.push_back({{ring_id,i},event_geometry::exact(ring[i])});
                edges.push_back({{ring_id,i},event_geometry::exact(ring[i]),
                                 event_geometry::exact(ring[(i+1)%ring.size()])});
            }
        };
        append_ring(polygon.outer,0);
        for (std::size_t i=0; i<polygon.holes.size(); ++i)
            append_ring(polygon.holes[i],i+1);

        std::map<EventAngle,std::vector<EventPossibility>> by_time;
        for (unsigned quadrant=0; quadrant<4; ++quadrant)
            by_time.emplace(EventAngle::cut(0,quadrant),std::vector<EventPossibility>{});
        by_time.emplace(EventAngle::cut(1,0),std::vector<EventPossibility>{});
        auto add = [&](const EventEquation& equation, unsigned quadrant,
                       EventPossibility possibility) {
            const auto roots=nonnegative_roots(equation);
            if (roots.persistent_equality)
                persistent_.push_back({quadrant,possibility});
            for (const auto& root : roots.isolated)
                by_time[EventAngle::at(0,quadrant,root)].push_back(possibility);
        };
        for (unsigned quadrant=0; quadrant<4; ++quadrant) {
            for (std::size_t i=0; i<vertices.size(); ++i)
                for (std::size_t j=i+1; j<vertices.size(); ++j) {
                    const auto& a=vertices[i];
                    const auto& b=vertices[j];
                    add(vertex_alignment_equation(a.point,b.point,quadrant,true),quadrant,
                        {PossibilityKind::horizontal_alignment,a.ref,b.ref,std::nullopt});
                    add(vertex_alignment_equation(a.point,b.point,quadrant,false),quadrant,
                        {PossibilityKind::vertical_alignment,a.ref,b.ref,std::nullopt});
                }
            for (const auto& a : vertices)
                for (const auto& b : vertices) {
                    if (a.ref == b.ref) continue;
                    for (const auto& edge : edges)
                        add(hinge_edge_equation(a.point,b.point,edge.a,edge.b,quadrant),
                            quadrant,{PossibilityKind::hinge_edge,a.ref,b.ref,edge.ref});
                }
        }
        moments_.reserve(by_time.size());
        for (auto& item : by_time)
            moments_.push_back({item.first,std::move(item.second)});
    }

    const std::vector<CatalogueMoment>& moments() const noexcept { return moments_; }
    const std::vector<PersistentPossibility>& persistent() const noexcept { return persistent_; }

private:
    std::vector<CatalogueMoment> moments_;
    std::vector<PersistentPossibility> persistent_;
};

// A rational orientation strictly inside one open directed-angle cell.
// The density of Q ensures termination even for two irrational event roots
// whose floating-point angles coincide. The last cell of each quadrant is
// unbounded in t; any exact rational greater than its lower event suffices.
inline ExactRational rational_chart_between(const EventAngle& begin,
                                            const EventAngle& end) {
    if (!(begin < end))
        throw std::invalid_argument("event cell endpoints must increase");
    auto above = [](const AlgebraicRoot& root) {
        ExactRational candidate=1;
        while (!(AlgebraicRoot::rational(candidate) > root)) candidate *= 2;
        return candidate;
    };
    if (begin.lap() != end.lap() || begin.quadrant() != end.quadrant())
        return above(begin.coordinate());
    ExactRational low=0;
    ExactRational high=above(end.coordinate());
    for (;;) {
        const ExactRational middle=(low+high)/2;
        const auto rational=AlgebraicRoot::rational(middle);
        if (rational > begin.coordinate() && rational < end.coordinate())
            return middle;
        if (rational <= begin.coordinate()) low=middle;
        else high=middle;
    }
}

inline ExactStaircase exact_staircase_in_cell(const Polygon& polygon,
                                             paper::VertexRef source,
                                             const CatalogueMoment& begin,
                                             const CatalogueMoment& end) {
    return exact_staircase(polygon,source,begin.angle.quadrant(),
                           rational_chart_between(begin.angle,end.angle));
}

} // namespace projectmir::detail::events
