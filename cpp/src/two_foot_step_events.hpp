#pragma once

#include "endpoint_step_events.hpp"
#include "ray_step_geometry.hpp"

namespace projectmir::detail::events {

enum class TwoFootEventKind { vertex_entry, oblique_appears, oblique_disappears };
struct TwoFootStepEvent {
    ChainKey chain;
    InstanceId step;
    EventAngle angle;
    TwoFootEventKind kind;
    paper::EdgeRef left_edge,down_edge;
    std::optional<paper::VertexRef> vertex;
    std::optional<paper::EdgeRef> oblique;
};

// Isolated step change between two fixed first-exit supports. The caller
// certifies visibility and stable ownership on BOTH sides. Source-ray changes,
// hinge/vertex ties and multiple incoming features belong to a compound batch.
// One old step is replaced; no frontier reconstruction or polygon scan.
inline ChainRewrite plan_two_foot_step_event(const Polygon& polygon,
    const MovingStaircaseState& state,const TwoFootStepEvent& event,InstanceId generation) {
    using namespace interior_detail;
    engine_detail::require(state.live(event.step),"two-foot event has no live owner");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"two-foot event has wrong chain");
    engine_detail::require(!(event.angle<state.position()) && generation>=state.next_generation(),
                           "two-foot event has a stale angle or generation");
    const auto& step=state.step(event.step);
    supported(step.first==Endpoint::left() && step.last==Endpoint::down(),"two-foot event needs both feet");
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto l=fixed_edge_ray_foot(polygon,event.chain.source,event.left_edge,angle,RayFootKind::left);
    const auto d=fixed_edge_ray_foot(polygon,event.chain.source,event.down_edge,angle,RayFootKind::down);
    std::vector<paper::EdgeRef> supports{event.left_edge,event.down_edge};
    add_support(supports,step.oblique); add_support(supports,event.oblique);
    if (event.vertex) add_incident_supports(polygon,*event.vertex,supports);
    auto classify=[&](Endpoint a,Endpoint b,bool after) {
        return ray_shift_detail::step_support(polygon,event.chain.source,a,b,event.left_edge,event.down_edge,
                                             supports,angle,after);
    };
    supported(classify(step.first,step.last,false)==step.oblique,
              "two-foot event disagrees with its before support");
    if (event.kind==TwoFootEventKind::vertex_entry) {
        supported(event.vertex.has_value() && !event.oblique,"two-foot entry needs one vertex witness");
        const auto v=algebraic_local_point(vertex(polygon,*event.vertex),angle);
        const bool left=v.x==l.x && d.y<v.y && v.y<l.y;
        const bool down=v.y==d.y && l.x<v.x && v.x<d.x;
        supported(left!=down,"two-foot entry is not strictly inside a secondary ray");
        const auto edge_points=edge(polygon,left ? event.left_edge : event.down_edge);
        const auto eq=foot_vertex_equation(event_geometry::exact(vertex(polygon,event.chain.source)),
            event_geometry::exact(vertex(polygon,*event.vertex)),event_geometry::exact(edge_points.first),
            event_geometry::exact(edge_points.second),angle.quadrant(),left ? RayFootKind::left : RayFootKind::down);
        supported(side_sign(eq.numerator,angle,false)*side_sign(eq.denominator,angle,false)>0 &&
                  side_sign(eq.numerator,angle,true)*side_sign(eq.denominator,angle,true)<0,
                  "two-foot vertex does not enter on the after side");
        engine_detail::require(generation<std::numeric_limits<InstanceId>::max()-1,"two-foot generation overflow");
        const auto middle=Endpoint::at_vertex(*event.vertex);
        return {event.chain,TransitionKind::split,{step.id},
                {{generation,step.first,middle,classify(step.first,middle,true)},
                 {generation+1,middle,step.last,classify(middle,step.last,true)}}};
    }
    engine_detail::require(event.kind==TwoFootEventKind::oblique_appears ||
                           event.kind==TwoFootEventKind::oblique_disappears,"unknown two-foot event kind");
    supported(event.oblique.has_value() && !event.vertex,"two-foot support event needs one edge");
    const auto endpoints=edge(polygon,*event.oblique);
    const auto p=algebraic_local_point(endpoints.first,angle),q=algebraic_local_point(endpoints.second,angle);
    const AlgebraicPoint h{l.x,d.y};
    supported((q.x-p.x)*(h.y-p.y)==(q.y-p.y)*(h.x-p.x) &&
              (p.x!=q.x ? p.x<h.x && h.x<q.x && q.y<=h.y && h.y<=p.y :
                          h.x==p.x && q.y<h.y && h.y<p.y),
              "two-foot hinge lacks finite edge-interior incidence");
    const bool appears=event.kind==TwoFootEventKind::oblique_appears;
    const auto expected=appears ? event.oblique : std::nullopt;
    supported((appears ? !step.oblique : step.oblique==event.oblique) &&
              classify(step.first,step.last,true)==expected,"two-foot event has wrong support change");
    engine_detail::require(generation<std::numeric_limits<InstanceId>::max(),"two-foot generation overflow");
    return {event.chain,TransitionKind::oblique,{step.id},{{generation,step.first,step.last,expected}}};
}
} // namespace projectmir::detail::events
