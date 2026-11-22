#pragma once

// Initial endpoint-step kernels for Section 4.2. A fixed, visibility-certified
// first-exit edge is supplied by the caller. This is not a ray-shooting query,
// an L(u,e) event map, or a handler for source-ray jumps/shift chains.
#include "endpoint_geometry.hpp"
#include "ray_step_geometry.hpp"

namespace projectmir::detail::events {

enum class EndpointEventKind {
    left_oblique_disappears, down_oblique_appears,
    left_oblique_appears, down_oblique_disappears
};
struct EndpointStepEvent {
    ChainKey chain;
    InstanceId step{};
    EventAngle angle; // Global directed angle; right chain uses angle + pi/2.
    EndpointEventKind kind{};
    paper::EdgeRef foot_edge;
    // The oblique need not lie on the source-foot edge. Omission preserves
    // the original foot-edge event shorthand.
    std::optional<paper::EdgeRef> oblique_edge{};
};

enum class EndpointVertexKind { entry, loss };
struct EndpointVertexEvent {
    ChainKey chain;
    InstanceId step{}; // The before-state step adjacent to the specified foot.
    EventAngle angle; // Global directed angle; right chain uses angle + pi/2.
    RayFootKind foot{};
    EndpointVertexKind kind{};
    paper::EdgeRef foot_edge;
    paper::VertexRef vertex; // Entering or disappearing extremal vertex.
    // Required when a loss joins the two endpoint steps. The discovery layer
    // certifies this opposite first-exit edge on both sides of the event.
    std::optional<paper::EdgeRef> opposite_edge{};
};

// A fixed-edge foot intersection with local finite-incidence guards. Strict
// interior incidence excludes a source ray reaching a polygon vertex. The
// caller must still certify that this is the FIRST exit on both event sides;
// a hidden edge can satisfy all these local equations.
inline AlgebraicPoint fixed_edge_ray_foot(const Polygon& polygon,paper::VertexRef source,
    paper::EdgeRef support,const EventAngle& angle,RayFootKind foot) {
    using namespace interior_detail;
    const auto u=algebraic_local_point(vertex(polygon,source),angle);
    const auto endpoints=edge(polygon,support);
    const auto p=algebraic_local_point(endpoints.first,angle);
    const auto q=algebraic_local_point(endpoints.second,angle);
    if (foot==RayFootKind::left) {
        supported(q.y<p.y,"left foot edge is parallel or has the wrong domain-side direction");
        const auto s=(u.y-p.y)/(q.y-p.y);
        supported(0<s && s<1,"left foot is not strictly inside its finite edge");
        const auto x=p.x+s*(q.x-p.x);
        supported(x<u.x,"left foot is not strictly left of the source");
        return {x,u.y};
    }
    if (foot==RayFootKind::down) {
        supported(p.x<q.x,"down foot edge is parallel or has the wrong domain-side direction");
        const auto s=(u.x-p.x)/(q.x-p.x);
        supported(0<s && s<1,"down foot is not strictly inside its finite edge");
        const auto y=p.y+s*(q.y-p.y);
        supported(y<u.y,"down foot is not strictly below the source");
        return {u.x,y};
    }
    throw std::invalid_argument("unknown ray-foot kind");
}

// Supported subset: the source foot remains on the strict interior of one
// edge, and the opposite extremal endpoint is a polygon vertex. An oblique
// changes at an alignment or a strict finite moving-hinge/edge incidence.
// The latter may involve a third edge and have an exact cubic event key. The
// foot and hinge are strictly inside their respective edges, excluding
// simultaneous source-ray and hinge/vertex contacts. This is the endpoint
// counterpart of Section 4.2's ordinary step type change, not a ray event.
//
// Preconditions: valid canonical polygon, valid one-sided before-frontier,
// supplied e is the fixed first-exit support, no interacting event. Ordinary
// step discovery, source activation and mixed-event closure remain external.
// Exactly one step is replaced. No ray scan or frontier rebuild is performed.
inline ChainRewrite plan_endpoint_step_event(const Polygon& polygon,
    const MovingStaircaseState& state,const EndpointStepEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    switch (event.kind) {
        case EndpointEventKind::left_oblique_disappears: case EndpointEventKind::down_oblique_appears:
        case EndpointEventKind::left_oblique_appears: case EndpointEventKind::down_oblique_disappears: break;
        default: throw std::invalid_argument("unknown endpoint event kind");
    }
    engine_detail::require(!(event.angle<state.position()),"endpoint event is in the past");
    engine_detail::require(state.live(event.step),"endpoint event references retired step");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"endpoint event has wrong chain");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    const bool left=event.kind==EndpointEventKind::left_oblique_disappears ||
                    event.kind==EndpointEventKind::left_oblique_appears;
    const bool appears=event.kind==EndpointEventKind::left_oblique_appears ||
                       event.kind==EndpointEventKind::down_oblique_appears;
    const auto& step=state.step(event.step);
    supported(left ? step.first.kind==EndpointKind::left_foot && step.last.kind==EndpointKind::vertex :
                     step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::down_foot,
              "endpoint support event requires exactly one ray foot and one polygon vertex");
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto u=algebraic_local_point(vertex(polygon,event.chain.source),angle);
    const auto foot=fixed_edge_ray_foot(polygon,event.chain.source,event.foot_edge,angle,
                                        left ? RayFootKind::left : RayFootKind::down);
    const auto v=algebraic_local_point(vertex(polygon,left ? step.last.vertex : step.first.vertex),angle);
    const auto oblique=event.oblique_edge.value_or(event.foot_edge);
    const auto tip=left ? step.last.vertex : step.first.vertex;
    const auto n=ring(polygon,tip.ring).size();
    const auto endpoints=edge(polygon,oblique);
    const auto p=algebraic_local_point(endpoints.first,angle);
    const auto q=algebraic_local_point(endpoints.second,angle);
    supported(v.x<u.x && v.y<u.y && (left ? foot.x<v.x : foot.y<v.y),
              "endpoint support event has a source/neighbor collapse");
    const AlgebraicPoint hinge=left ? AlgebraicPoint{foot.x,v.y} : AlgebraicPoint{v.x,foot.y};
    const bool strict=p.x<hinge.x && hinge.x<q.x && q.y<hinge.y && hinge.y<p.y &&
        (q.x-p.x)*(hinge.y-p.y)==(q.y-p.y)*(hinge.x-p.x);
    if (!strict) {
        supported(appears ? p.y==q.y && p.y==hinge.y && p.x<hinge.x && hinge.x<q.x :
                            p.x==q.x && p.x==hinge.x && q.y<hinge.y && hinge.y<p.y,
                  "endpoint event lacks strict finite edge/hinge incidence");
        supported(oblique==event.foot_edge || (oblique.ring==tip.ring &&
                      (oblique.edge==tip.vertex || (oblique.edge+1)%n==tip.vertex)),
                  "nonincident aligned endpoint oblique requires a compound vertex planner");
    }
    supported(appears ? !step.oblique : step.oblique==oblique,
              "endpoint oblique event has wrong before support");
    std::vector<paper::EdgeRef> supports;
    add_support(supports,event.foot_edge); add_support(supports,oblique);
    add_incident_supports(polygon,left ? step.last.vertex : step.first.vertex,supports);
    const auto expected=appears ? std::optional<paper::EdgeRef>(oblique) : std::nullopt;
    // The moving foot contributes a rational function: a fixed-vertex
    // crossing test alone is insufficient. Classify finite supports in both
    // one-sided germs, including the other incident edge, before committing.
    supported(endpoint_detail::support_on_side(polygon,event.chain.source,step.first,step.last,
                  event.foot_edge,supports,angle,false)==step.oblique &&
              endpoint_detail::support_on_side(polygon,event.chain.source,step.first,step.last,
                  event.foot_edge,supports,angle,true)==expected,
              "endpoint oblique event disagrees with one-sided finite supports");
    return {event.chain,TransitionKind::oblique,{step.id},
            {{first_generation,step.first,step.last,expected}}};
}

// A secondary ray through a fixed-support foot meets a visible polygon
// vertex (Section 4.2): replace (L,b) <-> (L,v),(v,b), or its down-foot dual.
// This is NOT a source-ray event: the foot stays strictly inside its edge.
//
// Preconditions: canonical polygon, geometrically valid one-sided before
// frontier, visibility-certified first-exit support on both sides, and a
// visible secondary-ray witness supplied by L(u,e)/the discovery layer.
// Incidence equations alone do not establish those visibility certificates.
// A last-tip loss can join the two feet using a supplied opposite-ray support.
// This isolated kernel excludes multiple vertex changes,
// source-ray jumps and independent simultaneous support changes. Planning
// is pure; unsupported witnesses leave state and queued certificates intact.
// Only a constant-size neighborhood is inspected, without ray scans or
// staircase regeneration. Exact arithmetic bit costs are separate.
inline ChainRewrite plan_endpoint_vertex_event(const Polygon& polygon,
    const MovingStaircaseState& state,const EndpointVertexEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(event.kind==EndpointVertexKind::entry || event.kind==EndpointVertexKind::loss,
                           "unknown endpoint vertex event kind");
    engine_detail::require(event.foot==RayFootKind::left || event.foot==RayFootKind::down,
                           "unknown endpoint vertex foot kind");
    engine_detail::require(!(event.angle<state.position()),"endpoint vertex event is in the past");
    engine_detail::require(state.live(event.step),"endpoint vertex event references retired step");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"endpoint vertex event has wrong chain");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    const bool left=event.foot==RayFootKind::left;
    const bool entry=event.kind==EndpointVertexKind::entry;
    if (entry) engine_detail::require(first_generation<std::numeric_limits<InstanceId>::max(),
                                      "endpoint entry replacement generations exhausted");
    const auto& step=state.step(event.step);
    supported(left ? step.first.kind==EndpointKind::left_foot && step.last.kind==EndpointKind::vertex :
                     step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::down_foot,
              "endpoint vertex event requires exactly one ray foot and one polygon vertex");
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto u=algebraic_local_point(vertex(polygon,event.chain.source),angle);
    const auto v=algebraic_local_point(vertex(polygon,event.vertex),angle);
    const auto foot=fixed_edge_ray_foot(polygon,event.chain.source,event.foot_edge,angle,event.foot);
    supported(v.x<u.x && v.y<u.y,"endpoint vertex meets a source ray or lies outside its strict quadrant");
    supported(left ? foot.x==v.x : foot.y==v.y,"endpoint vertex does not meet the secondary ray");
    const auto endpoints=edge(polygon,event.foot_edge);
    const auto p=algebraic_local_point(endpoints.first,angle);
    const auto q=algebraic_local_point(endpoints.second,angle);
    // At a vertical left support its lower endpoint can disappear with the
    // vanishing endpoint oblique. Dually, the left endpoint of a horizontal
    // down support can enter with a new oblique. These are one guarded local
    // vertex change, not two independent rewrites of the same endpoint step.
    const bool aligned=left ? p.x==q.x : p.y==q.y;
    if (aligned) {
        const auto n=ring(polygon,event.foot_edge.ring).size();
        const paper::VertexRef tip{event.foot_edge.ring,left ? (event.foot_edge.edge+1)%n : event.foot_edge.edge};
        supported(event.vertex==tip && (left ? !entry : entry),
                  "secondary ray has an unsupported endpoint support alignment");
    } else supported(left ? q.x<p.x : p.y<q.y,"secondary ray leaves the domain");
    const auto incidence=foot_vertex_equation(event_geometry::exact(vertex(polygon,event.chain.source)),
        event_geometry::exact(vertex(polygon,event.vertex)),event_geometry::exact(endpoints.first),
        event_geometry::exact(endpoints.second),angle.quadrant(),event.foot);
    const int before=side_sign(incidence.numerator,angle,false)*side_sign(incidence.denominator,angle,false);
    const int after=side_sign(incidence.numerator,angle,true)*side_sign(incidence.denominator,angle,true);
    // Presence requires X_L<X_v (left), or Y_D<Y_v (down). Repeated
    // roots and persistent equality do not change extremal membership.
    supported(entry ? before>0 && after<0 : before<0 && after>0,
              "endpoint vertex has wrong directed crossing or is tangent");

    ChainRewrite rewrite{event.chain,TransitionKind::endpoint,{step.id},{}};
    Endpoint first=step.first,last=step.last;
    if (!entry) {
        supported((left ? step.last : step.first)==Endpoint::at_vertex(event.vertex),
                  "endpoint loss does not match the disappearing vertex");
        const auto neighbor=left ? state.successor(step.id) : state.predecessor(step.id);
        supported(neighbor.has_value(),"endpoint loss has no adjacent interior step");
        const auto& adjacent=state.step(*neighbor);
        supported(left ? adjacent.first.kind==EndpointKind::vertex &&
                         (adjacent.last.kind==EndpointKind::vertex || adjacent.last==Endpoint::down()) :
                         adjacent.last.kind==EndpointKind::vertex &&
                         (adjacent.first.kind==EndpointKind::vertex || adjacent.first==Endpoint::left()),
                  "endpoint loss has an invalid adjacent step");
        if (left) { last=adjacent.last; rewrite.outgoing.push_back(adjacent.id); }
        else { first=adjacent.first; rewrite.outgoing.insert(rewrite.outgoing.begin(),adjacent.id); }
    }
    const bool two_feet=first==Endpoint::left() && last==Endpoint::down();
    supported(!two_feet || event.opposite_edge.has_value(),"endpoint loss requires a certified opposite ray");
    const auto retained=two_feet ? fixed_edge_ray_foot(polygon,event.chain.source,*event.opposite_edge,angle,
                                       left ? RayFootKind::down : RayFootKind::left) :
        algebraic_local_point(vertex(polygon,left ? last.vertex : first.vertex),angle);
    supported(left ? v.x<retained.x && (two_feet ? retained.x==u.x : retained.x<u.x) && retained.y<v.y :
                     retained.x<v.x && v.y<retained.y && (two_feet ? retained.y==u.y : retained.y<u.y),
              "endpoint vertex event has a simultaneous neighboring/source collapse");
    if (entry && step.oblique) {
        // Incidence on the secondary line is insufficient: an old oblique
        // can hide the vertex beyond the vertical/horizontal step piece.
        if (left) {
            const auto support_endpoints=edge(polygon,*step.oblique);
            const auto a=algebraic_local_point(support_endpoints.first,angle);
            const auto b=algebraic_local_point(support_endpoints.second,angle);
            supported(a.x<b.x && a.y>b.y,"endpoint entry has an invalid oriented oblique support");
            supported(a.x<=foot.x && foot.x<=b.x,"endpoint entry is beyond the finite oblique support");
            const auto vertical_end=a.y+(foot.x-a.x)*(b.y-a.y)/(b.x-a.x);
            supported(vertical_end<=v.y,"endpoint entry vertex is hidden behind the current oblique");
        } else {
            supported(horizontal_piece_begin(polygon,step,retained,foot,angle)<=v.x,
                      "endpoint entry vertex is hidden behind the current oblique");
        }
    }
    std::vector<paper::EdgeRef> supports;
    add_support(supports,event.foot_edge);
    if (two_feet) add_support(supports,event.opposite_edge);
    for (const auto id:rewrite.outgoing) add_support(supports,state.step(id).oblique);
    add_incident_supports(polygon,event.vertex,supports);
    auto support=[&](Endpoint a,Endpoint b,bool on_after) {
        if (two_feet) return ray_shift_detail::step_support(polygon,event.chain.source,a,b,
            left ? event.foot_edge : *event.opposite_edge,left ? *event.opposite_edge : event.foot_edge,
            supports,angle,on_after);
        return endpoint_detail::support_on_side(polygon,event.chain.source,a,b,event.foot_edge,
                                                supports,angle,on_after);
    };
    for (const auto id:rewrite.outgoing) {
        const auto& old=state.step(id);
        supported(support(old.first,old.last,false)==old.oblique,
                  "endpoint vertex witnesses disagree with the one-sided before supports");
    }
    if (entry) {
        const auto middle=Endpoint::at_vertex(event.vertex);
        rewrite.incoming={{first_generation,first,middle,support(first,middle,true)},
                          {first_generation+1,middle,last,support(middle,last,true)}};
    } else rewrite.incoming={{first_generation,first,last,support(first,last,true)}};
    return rewrite;
}
// The ordinary vertical merge can end at D instead of another polygon
// vertex. Its support is supplied by discovery, so the same constant-size
// before/after checks apply without a ray scan or a frontier reconstruction.
inline ChainRewrite plan_terminal_merge(const Polygon& polygon,const MovingStaircaseState& state,
    const InteriorStepEvent& event,InstanceId generation) {
    using namespace interior_detail;
    engine_detail::require(event.kind==InteriorEventKind::merge && state.live(event.step),
                           "terminal merge has no live merge owner");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner) && !(event.angle<state.position()) &&
                           generation>=state.next_generation() && generation<std::numeric_limits<InstanceId>::max(),
                           "terminal merge has a wrong owner, angle or generation");
    const auto& step=state.step(event.step);
    supported(step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::vertex,
              "terminal merge needs two old polygon tips");
    const auto next=state.successor(step.id);
    supported(next.has_value() && state.step(*next).last==Endpoint::down() && event.down_edge.has_value(),
              "terminal merge needs a certified down-foot neighbor");
    const auto& lower=state.step(*next);
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto a=algebraic_local_point(vertex(polygon,step.first.vertex),angle);
    const auto b=algebraic_local_point(vertex(polygon,step.last.vertex),angle);
    const auto d=fixed_edge_ray_foot(polygon,event.chain.source,*event.down_edge,angle,RayFootKind::down);
    supported(a.x==b.x && a.y>b.y && d.x>a.x && d.y<b.y,"terminal merge has a simultaneous endpoint collapse");
    std::vector<paper::EdgeRef> supports{*event.down_edge};
    add_support(supports,step.oblique); add_support(supports,lower.oblique);
    add_incident_supports(polygon,step.last.vertex,supports);
    auto support=[&](Endpoint first,Endpoint last,bool after) {
        return ray_shift_detail::step_support(polygon,event.chain.source,first,last,*event.down_edge,
                                             *event.down_edge,supports,angle,after);
    };
    supported(support(step.first,step.last,false)==step.oblique &&
              support(lower.first,lower.last,false)==lower.oblique,"terminal merge has wrong old supports");
    return {event.chain,TransitionKind::merge,{step.id,lower.id},
            {{generation,step.first,lower.last,support(step.first,lower.last,true)}}};
}

struct EndpointSplitEvent {
    ChainKey chain;
    InstanceId step{};
    EventAngle angle;
    paper::EdgeRef foot_edge;
    paper::VertexRef vertex;
};

// Section 4.2 / Lemma 12's V(b) branch: a visible vertex meets the
// horizontal piece of (L,b), not the secondary vertical ray through L.
// Preconditions: a valid before-frontier, the supplied foot edge certified
// as the same first exit on both sides, visibility-certified incoming vertex,
// and an isolated event. These local checks are not a visibility query.
// Only one step is replaced; no ray scan or staircase reconstruction occurs.
inline ChainRewrite plan_endpoint_split_event(const Polygon& polygon,
    const MovingStaircaseState& state,const EndpointSplitEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(!(event.angle<state.position()),"endpoint split is in the past");
    engine_detail::require(state.live(event.step),"endpoint split references retired step");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"endpoint split has wrong chain");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    engine_detail::require(first_generation<std::numeric_limits<InstanceId>::max(),
                          "endpoint split replacement generations exhausted");
    const auto& step=state.step(event.step);
    supported(step.first.kind==EndpointKind::left_foot && step.last.kind==EndpointKind::vertex,
              "endpoint split requires a left foot and a polygon vertex");
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto u=algebraic_local_point(vertex(polygon,event.chain.source),angle);
    const auto f=fixed_edge_ray_foot(polygon,event.chain.source,event.foot_edge,angle,RayFootKind::left);
    const auto b=algebraic_local_point(vertex(polygon,step.last.vertex),angle);
    const auto v=algebraic_local_point(vertex(polygon,event.vertex),angle);
    supported(f.x<v.x && v.x<b.x && b.x<u.x && v.y==b.y && b.y<f.y,
              "endpoint split lacks a strict horizontal incidence or has a source/secondary-ray tie");
    supported(horizontal_piece_begin(polygon,step,f,b,angle)<=v.x,
              "endpoint split vertex is hidden behind the current oblique");
    std::vector<paper::EdgeRef> supports;
    add_support(supports,event.foot_edge);
    add_support(supports,step.oblique);
    add_incident_supports(polygon,event.vertex,supports);
    auto support=[&](Endpoint first,Endpoint last,bool after) {
        return endpoint_detail::support_on_side(polygon,event.chain.source,first,last,
                                                event.foot_edge,supports,angle,after);
    };
    supported(support(step.first,step.last,false)==step.oblique,
              "endpoint split witnesses disagree with the one-sided before support");
    const auto middle=Endpoint::at_vertex(event.vertex);
    // d(Y_v-Y_b)/dtheta=X_b-X_v>0: v enters above b. Both children
    // need support classification; the lower child can gain an incident edge.
    const auto upper=support(step.first,middle,true);
    const auto lower=support(middle,step.last,true);
    return {event.chain,TransitionKind::split,{step.id},
            {{first_generation,step.first,middle,upper},
             {first_generation+1,middle,step.last,lower}}};
}
} // namespace projectmir::detail::events
