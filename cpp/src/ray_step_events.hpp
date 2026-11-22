#pragma once

// Geometric ray-shift kernels, Section 4.2 / Lemma 12. Source-ray
// discovery is complete in SourceRayIndex; this shift planner deliberately
// covers isolated continuous edge handoffs and both jump directions for each
// foot, including two-foot ranges. Mixed events require a compound planner.
#include "source_ray_events.hpp"
#include "endpoint_geometry.hpp"
#include "ray_shift_helper.hpp"
#include <limits>

namespace projectmir::detail::events {

struct DownRayShiftEvent {
    ChainKey chain;
    EventAngle angle; // Global directed angle.
    paper::VertexRef vertex; // Ray witness; the support slope decides whether it is a tip.
};
struct LeftRayShiftEvent {
    ChainKey chain;
    EventAngle angle; // Global directed angle.
    paper::VertexRef vertex; // Ray witness; foot limits select expansion/contraction.
};
struct RayShiftWork {
    std::size_t order_nodes_visited{},steps_collected{};
    std::size_t helper_builds{},helper_polygon_vertices{},helper_nodes{};
    std::size_t opposite_ray_edges_tested{};
};
struct RayShiftPlan { ChainRewrite rewrite; RayShiftWork work; };

namespace ray_shift_detail {
inline paper::EdgeRef stable_opposite_ray(const Polygon& polygon,paper::VertexRef source,
    const EventAngle& angle,RayFootKind foot,std::size_t& edge_tests) {
    SourceRayWork work;
    const auto before=source_ray_side(polygon,source,angle,foot,false,&work);
    const auto after=source_ray_side(polygon,source,angle,foot,true,&work);
    edge_tests+=work.edges_tested;
    interior_detail::supported(before.active && after.active && before.edge==after.edge,
                               "two-foot ray shift has a simultaneous opposite-ray change");
    return *before.edge;
}

// Shared constant-size rewrite for certified continuous changes and the
// inward-left/outward-down tip jumps. Geometry-specific guards are below.
inline RayShiftPlan endpoint_ray_change(const Polygon& polygon,const MovingStaircaseState& state,
    ChainKey chain,const EventAngle& angle,bool left,bool tip_change,paper::VertexRef witness,
    paper::EdgeRef before_edge,paper::EdgeRef after_edge,InstanceId first_generation) {
    using namespace interior_detail;
    const auto u=algebraic_local_point(vertex(polygon,chain.source),angle);
    const auto q=algebraic_local_point(vertex(polygon,witness),angle);
    const auto& first=state.step(left ? state.front(chain) : state.back(chain));
    supported(left ? first.first==Endpoint::left() : first.last==Endpoint::down(),
              "continuous ray handoff lacks its endpoint step");
    RayShiftPlan result{{chain,TransitionKind::ray,{first.id},{}},{}};
    if (left && tip_change) {
        supported(first.last==Endpoint::at_vertex(witness),"continuous left handoff lacks its departing tip");
        const auto next=state.successor(first.id);
        supported(next.has_value(),"departing ray tip has no following step");
        result.rewrite.outgoing.push_back(*next);
    } else if (left) supported(first.last!=Endpoint::at_vertex(witness),"unexpected departing continuous-ray tip");
    const auto& retained=state.step(result.rewrite.outgoing.back());
    const Endpoint a=left ? Endpoint::left() : first.first;
    const Endpoint b=left ? retained.last : Endpoint::down();
    const bool two_feet=a==Endpoint::left() && b==Endpoint::down();
    std::optional<paper::EdgeRef> opposite;
    if (two_feet) opposite=stable_opposite_ray(polygon,chain.source,angle,
        left ? RayFootKind::down : RayFootKind::left,result.work.opposite_ray_edges_tested);
    auto opposite_limit=[&]() -> AlgebraicPoint {
        const auto f=endpoint_detail::foot_point(polygon,chain.source,*opposite,angle,!left);
        const auto denominator=endpoint_detail::polynomial_value(f.w,angle);
        return {endpoint_detail::polynomial_value(f.x,angle)/denominator,
                endpoint_detail::polynomial_value(f.y,angle)/denominator};
    };
    const auto other=two_feet ? opposite_limit() :
        algebraic_local_point(vertex(polygon,left ? b.vertex : a.vertex),angle);
    supported(left ? q.x<other.x && other.y<q.y && (two_feet || other.x<u.x) :
                     other.x<q.x && q.y<other.y && (two_feet || other.y<u.y),
              "continuous handoff has a simultaneous neighboring/source collapse");
    std::vector<paper::EdgeRef> supports;
    add_support(supports,before_edge); add_support(supports,after_edge); add_support(supports,opposite);
    add_incident_supports(polygon,witness,supports);
    for (const auto id:result.rewrite.outgoing) add_support(supports,state.step(id).oblique);
    auto classify=[&](Endpoint start,Endpoint end,bool after) {
        const auto foot_edge=after ? after_edge : before_edge;
        if (start==Endpoint::left() && end==Endpoint::down())
            return step_support(polygon,chain.source,start,end,left ? foot_edge : *opposite,
                                left ? *opposite : foot_edge,supports,angle,after);
        const auto single_foot=start==Endpoint::left() && !left ? *opposite :
                               end==Endpoint::down() && left ? *opposite : foot_edge;
        return endpoint_detail::support_on_side(polygon,chain.source,start,end,single_foot,supports,angle,after);
    };
    for (const auto id:result.rewrite.outgoing) {
        const auto& old=state.step(id);
        supported(classify(old.first,old.last,false)==old.oblique,
                  "continuous handoff disagrees with its one-sided before support");
    }
    const InstanceId count=!left && tip_change ? 2 : 1;
    engine_detail::require(first_generation<=std::numeric_limits<InstanceId>::max()-count,
                          "continuous handoff replacement generation overflow");
    const auto end=!left && tip_change ? Endpoint::at_vertex(witness) : b;
    result.rewrite.incoming.push_back({first_generation,a,end,classify(a,end,true)});
    if (!left && tip_change)
        result.rewrite.incoming.push_back({first_generation+1,end,b,classify(end,b,true)});
    result.work.steps_collected=result.rewrite.outgoing.size();
    return result;
}

// Continuous incident-edge handoff: no remote frontier is exposed. The
// incoming/outgoing slope determines whether q is an extremal tip.
inline RayShiftPlan continuous_support_change(const Polygon& polygon,const MovingStaircaseState& state,
    ChainKey chain,const EventAngle& angle,bool left,paper::VertexRef witness,
    paper::EdgeRef before_edge,paper::EdgeRef after_edge,InstanceId first_generation) {
    using namespace interior_detail;
    const auto n=ring(polygon,witness.ring).size();
    supported(before_edge==paper::EdgeRef{witness.ring,(witness.vertex+n-1)%n} &&
              after_edge==paper::EdgeRef{witness.ring,witness.vertex},
              "continuous ray handoff must use both incident boundary edges");
    const auto u=algebraic_local_point(vertex(polygon,chain.source),angle);
    const auto q=algebraic_local_point(vertex(polygon,witness),angle);
    const auto p=algebraic_local_point(edge(polygon,before_edge).first,angle);
    const auto r=algebraic_local_point(edge(polygon,after_edge).second,angle);
    supported(left ? q.x<u.x && q.y==u.y && r.y<q.y && q.y<p.y :
                     q.x==u.x && q.y<u.y && p.x<q.x && q.x<r.x,
              "continuous ray handoff has an aligned incident edge or wrong directed incidence");
    const auto slope_edge=edge(polygon,left ? before_edge : after_edge);
    const int slope=side_sign(vertex_alignment_equation(event_geometry::exact(slope_edge.first),
        event_geometry::exact(slope_edge.second),angle.quadrant(),!left),angle,left ? false : true);
    return endpoint_ray_change(polygon,state,chain,angle,left,left ? slope>0 : slope<0,
                               witness,before_edge,after_edge,first_generation);
}

// The other isolated jump directions: a visible reflex tip crosses the top
// boundary (left foot jumps inward), or enters through the right boundary
// (down foot jumps outward). Unlike a left expansion/down contraction, these
// do not reveal/delete a remote chain: (L,q),(q,b) <-> (L,b), respectively
// (a,D) -> (a,q),(q,D). The disappearing/appearing tip is the ray witness.
inline RayShiftPlan tip_endpoint_jump(const Polygon& polygon,const MovingStaircaseState& state,
    ChainKey chain,const EventAngle& angle,bool left,paper::VertexRef witness,
    paper::EdgeRef before_edge,paper::EdgeRef after_edge,InstanceId first_generation) {
    using namespace interior_detail;
    const auto n=ring(polygon,witness.ring).size();
    const paper::EdgeRef incoming{witness.ring,(witness.vertex+n-1)%n};
    const paper::EdgeRef outgoing{witness.ring,witness.vertex};
    supported(left ? after_edge==outgoing : before_edge==incoming,
              "ray tip jump has the wrong incident support");
    const auto u=algebraic_local_point(vertex(polygon,chain.source),angle);
    const auto q=algebraic_local_point(vertex(polygon,witness),angle);
    const auto p=algebraic_local_point(edge(polygon,incoming).first,angle);
    const auto r=algebraic_local_point(edge(polygon,outgoing).second,angle);
    supported(left ? q.x<u.x && q.y==u.y && p.y<q.y && r.y<q.y :
                     q.x==u.x && q.y<u.y && p.x<q.x && r.x<q.x,
              "ray tip jump requires a strict isolated reflex silhouette");
    return endpoint_ray_change(polygon,state,chain,angle,left,true,
                               witness,before_edge,after_edge,first_generation);
}
}

// Dispatch a continuous incident-edge handoff, or the outward tip jump,
// before the down-ray contraction below.
// Otherwise a right-going edge beginning at q becomes the down-ray exit. An ascending
// after-support puts the foot above q: replace the old suffix by (a,D).
// A descending after-support puts it below q: q becomes an extremal vertex,
// and the suffix becomes (a,q),(q,D), the latter supported by the new edge.
// Locate the old step straddling q's height with the balanced chain index.
// A surviving old oblique is reclassified/truncated, not always made a hinge.
// Slope is one-sided, so an exactly horizontal new edge is handled as well.
//
// Preconditions: polygon matches the immutable ray index; canonical valid
// rings; valid one-sided before-frontier with no skipped/interacting events.
// This handler rejects source activation, multiple aligned visible witnesses,
// and cuts at an existing extremal height. If the cut reaches the left foot,
// it also checks for simultaneous opposite-ray changes; it does not prove
// global isolation for other ranges.
// It does not reconstruct either the source staircase or a helper staircase.
// Geometry costs O(log n+k) operations for k retired steps, and committing
// their rewrite costs O(k log(n+k)), apart from exact-number bit complexity.
// If the cut reaches the left foot, two O(n) queries certify its fixed support;
// both moving feet are classified using exact rational-function germs.
inline RayShiftPlan plan_down_ray_shift(const Polygon& polygon,const MovingStaircaseState& state,
    const SourceRayIndex& rays,const DownRayShiftEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(rays.source()==event.chain.source && rays.foot()==RayFootKind::down,
                           "down-ray shift has the wrong ray index");
    engine_detail::require(state.has_chain(event.chain),"down-ray shift has no maintained chain");
    engine_detail::require(!(event.angle<state.position()),"down-ray shift is in the past");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    const auto moment=rays.at_angle(event.angle,event.chain.right);
    supported(moment.has_value(),"down-ray shift has no source-ray event at this angle");
    supported(moment->before.active && moment->after.active && moment->before.edge!=moment->after.edge,
              "down-ray shift requires a positive ray on both sides and a support change");
    supported(moment->vertices.size()==1 && moment->vertices.front()==event.vertex,
              "down-ray shift requires one isolated visible vertex witness");
    const auto before_edge=*moment->before.edge,after_edge=*moment->after.edge;
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto u=algebraic_local_point(vertex(polygon,event.chain.source),angle);
    const auto q=algebraic_local_point(vertex(polygon,event.vertex),angle);
    const auto endpoints=edge(polygon,after_edge);
    const auto other=algebraic_local_point(endpoints.second,angle);
    const bool entering_tip=side_sign(vertex_alignment_equation(
        event_geometry::exact(endpoints.first),event_geometry::exact(endpoints.second),
        angle.quadrant(),true),angle,true)<0;
    auto foot_limit=[&](paper::EdgeRef support,bool left=false) -> AlgebraicPoint {
        const auto point=endpoint_detail::foot_point(polygon,event.chain.source,support,angle,left);
        const auto denominator=endpoint_detail::polynomial_value(point.w,angle);
        return {endpoint_detail::polynomial_value(point.x,angle)/denominator,
                endpoint_detail::polynomial_value(point.y,angle)/denominator};
    };
    const auto old_foot=foot_limit(before_edge),new_foot=foot_limit(after_edge);
    if (old_foot.x==q.x && old_foot.y==q.y && new_foot.x==q.x && new_foot.y==q.y)
        return ray_shift_detail::continuous_support_change(polygon,state,event.chain,angle,false,
            event.vertex,before_edge,after_edge,first_generation);
    if (old_foot.x==q.x && old_foot.y==q.y && new_foot.y<q.y)
        return ray_shift_detail::tip_endpoint_jump(polygon,state,event.chain,angle,false,
            event.vertex,before_edge,after_edge,first_generation);
    supported(after_edge==paper::EdgeRef{event.vertex.ring,event.vertex.vertex},
              "down-ray contraction must enter the edge beginning at its witness");
    supported(q.x==u.x && q.y<u.y && q.x<other.x,
              "down-ray contraction needs a strictly right-going new support");
    supported(new_foot.x==q.x && new_foot.y==q.y && old_foot.y<q.y,
              "down-ray event is not a strict upward jump of the limiting foot");

    RayShiftPlan result{{event.chain,TransitionKind::ray,{},{}},{}};
    const auto cut=state.first_satisfying(event.chain,[&](const StepSpec& step) {
        if (step.last.kind==EndpointKind::down_foot) return old_foot.y<q.y;
        supported(step.last.kind==EndpointKind::vertex,"invalid last endpoint in down-ray search");
        return algebraic_local_point(vertex(polygon,step.last.vertex),angle).y<q.y;
    },&result.work.order_nodes_visited);
    supported(cut.has_value(),"down-ray contraction has no crossing step");
    const auto& step=state.step(*cut);
    supported(step.first.kind==EndpointKind::vertex || step.first.kind==EndpointKind::left_foot,
              "down-ray cut has an invalid first endpoint");
    std::optional<paper::EdgeRef> left_edge;
    if (step.first.kind==EndpointKind::left_foot)
        left_edge=ray_shift_detail::stable_opposite_ray(polygon,event.chain.source,angle,RayFootKind::left,
                                                       result.work.opposite_ray_edges_tested);
    const auto a=left_edge ? foot_limit(*left_edge,true) :
        algebraic_local_point(vertex(polygon,step.first.vertex),angle);
    const auto b=step.last.kind==EndpointKind::down_foot ? old_foot :
        algebraic_local_point(vertex(polygon,step.last.vertex),angle);
    supported(a.x<u.x && q.y<a.y && (left_edge ? a.y==u.y : a.y<u.y) && b.y<q.y,
              "down-ray cut coincides with an extremal height or a source event");
    std::vector<paper::EdgeRef> supports;
    add_support(supports,step.oblique);
    add_support(supports,after_edge);
    add_support(supports,left_edge);
    auto classify=[&](Endpoint last,paper::EdgeRef down_edge,bool after) {
        return left_edge ? ray_shift_detail::step_support(polygon,event.chain.source,step.first,last,
                           *left_edge,down_edge,supports,angle,after) :
            endpoint_detail::support_on_side(polygon,event.chain.source,step.first,last,
                                              down_edge,supports,angle,after);
    };
    supported(classify(step.last,before_edge,false)==step.oblique,
              "down-ray cut disagrees with the one-sided before support");
    const auto last=entering_tip ? Endpoint::at_vertex(event.vertex) : Endpoint::down();
    const auto support=classify(last,after_edge,true);
    std::optional<InstanceId> id=*cut;
    while (id) {
        ++result.work.steps_collected;
        result.rewrite.outgoing.push_back(*id);
        id=state.successor(*id);
    }
    const InstanceId count=entering_tip ? 2 : 1;
    engine_detail::require(first_generation<=std::numeric_limits<InstanceId>::max()-count,
                           "down-ray replacement generation overflow");
    result.rewrite.incoming={{first_generation,step.first,last,support}};
    if (entering_tip) {
        const auto terminal=endpoint_detail::support_on_side(polygon,event.chain.source,last,Endpoint::down(),
                                                            after_edge,{after_edge},angle,true);
        supported(terminal==after_edge,"entering down-ray tip must end on its incident support");
        result.rewrite.incoming.push_back({first_generation+1,last,Endpoint::down(),terminal});
    }
    return result;
}

// Dispatch a continuous incident-edge handoff, or the inward tip jump,
// before the left-ray expansion below.
// Otherwise release the left-ray blocker q and replace (L,b), or (L,q),(q,b) when q
// was an extremal vertex on the before side. The old support's one-sided
// horizontal direction decides which case applies, including a vertical edge.
// The revealed prefix comes from the Lemma 12 helper, evaluated in the exact
// after-neighborhood and clipped to the MAIN top edge (see ray_shift_helper).
// If the helper ends above b, extend its last support into the old step;
// otherwise splice at b's height. Never insert either helper foot or q as an
// extremal vertex. Unchanged suffix instances and their certificates survive.
//
// Preconditions match plan_down_ray_shift, including a valid before-state
// and no simultaneous event affecting the retained suffix. One source-ray
// witness alone does NOT prove this isolation. Current helper construction
// costs O(n^2) field operations; the retained chain is not scanned/rebuilt.
// A range ending at the down foot additionally certifies that opposite ray's
// stable ownership with two O(n) queries, then clips to its AFTER germ height.
inline RayShiftPlan plan_left_ray_shift(const Polygon& polygon,const MovingStaircaseState& state,
    const SourceRayIndex& rays,const LeftRayShiftEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(rays.source()==event.chain.source && rays.foot()==RayFootKind::left,
                           "left-ray shift has the wrong ray index");
    engine_detail::require(state.has_chain(event.chain),"left-ray shift has no maintained chain");
    engine_detail::require(!(event.angle<state.position()),"left-ray shift is in the past");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    const auto moment=rays.at_angle(event.angle,event.chain.right);
    supported(moment.has_value(),"left-ray shift has no source-ray event at this angle");
    supported(moment->before.active && moment->after.active && moment->before.edge!=moment->after.edge,
              "left-ray shift requires a positive ray on both sides and a support change");
    supported(moment->vertices.size()==1 && moment->vertices.front()==event.vertex,
              "left-ray shift requires one isolated visible vertex witness");
    const auto before_edge=*moment->before.edge,after_edge=*moment->after.edge;
    const auto size=ring(polygon,event.vertex.ring).size();
    const auto angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    const auto u=algebraic_local_point(vertex(polygon,event.chain.source),angle);
    const auto q=algebraic_local_point(vertex(polygon,event.vertex),angle);
    const auto upper=algebraic_local_point(edge(polygon,before_edge).first,angle);
    const bool leaving_tip=side_sign(vertex_alignment_equation(
        event_geometry::exact(edge(polygon,before_edge).first),
        event_geometry::exact(vertex(polygon,event.vertex)),angle.quadrant(),false),angle,false)>0;
    auto foot_limit=[&](paper::EdgeRef support,bool left=true) -> AlgebraicPoint {
        const auto point=endpoint_detail::foot_point(polygon,event.chain.source,support,angle,left);
        const auto denominator=endpoint_detail::polynomial_value(point.w,angle);
        return {endpoint_detail::polynomial_value(point.x,angle)/denominator,
                endpoint_detail::polynomial_value(point.y,angle)/denominator};
    };
    const auto old_foot=foot_limit(before_edge),new_foot=foot_limit(after_edge);
    if (old_foot.x==q.x && old_foot.y==q.y && new_foot.x==q.x && new_foot.y==q.y)
        return ray_shift_detail::continuous_support_change(polygon,state,event.chain,angle,true,
            event.vertex,before_edge,after_edge,first_generation);
    if (new_foot.x==q.x && new_foot.y==q.y && old_foot.x<q.x)
        return ray_shift_detail::tip_endpoint_jump(polygon,state,event.chain,angle,true,
            event.vertex,before_edge,after_edge,first_generation);
    supported(before_edge==paper::EdgeRef{event.vertex.ring,(event.vertex.vertex+size-1)%size},
              "left-ray expansion must leave the edge ending at its witness");
    supported(q.x<u.x && q.y==u.y && q.y<upper.y,
              "left-ray expansion needs a strictly descending old support");
    supported(old_foot.x==q.x && old_foot.y==q.y && new_foot.x<q.x,
              "left-ray event is not a strict leftward jump of the limiting foot");
    const auto& first=state.step(state.front(event.chain));
    supported(first.first==Endpoint::left() &&
              (first.last.kind==EndpointKind::vertex || first.last.kind==EndpointKind::down_foot),
              "left-ray expansion has invalid first-step endpoints");
    std::vector<InstanceId> outgoing{first.id};
    if (leaving_tip) {
        supported(first.last==Endpoint::at_vertex(event.vertex),
                  "left-ray departing tip is missing from the before frontier");
        supported(endpoint_detail::support_on_side(polygon,event.chain.source,first.first,first.last,
                      before_edge,{before_edge},angle,false)==first.oblique && first.oblique==before_edge,
                  "departing left-ray tip must start on its incident support");
        const auto next=state.successor(first.id);
        supported(next.has_value(),"left-ray departing tip has no following step");
        outgoing.push_back(*next);
    } else {
        supported(first.last!=Endpoint::at_vertex(event.vertex),
                  "left-ray witness is not a before-side extremal vertex");
    }
    const auto& old=state.step(outgoing.back());
    supported(old.last.kind==EndpointKind::vertex || old.last.kind==EndpointKind::down_foot,
              "left-ray expansion has an invalid splice endpoint");
    std::optional<paper::EdgeRef> down_edge;
    std::size_t opposite_tests=0;
    if (old.last.kind==EndpointKind::down_foot)
        down_edge=ray_shift_detail::stable_opposite_ray(polygon,event.chain.source,angle,RayFootKind::down,
                                                       opposite_tests);
    const auto b=down_edge ? foot_limit(*down_edge,false) :
        algebraic_local_point(vertex(polygon,old.last.vertex),angle);
    supported(q.x<b.x && (down_edge ? b.x==u.x : b.x<u.x) && b.y<u.y,
              "left-ray splice coincides with an extremal abscissa or a source event");
    std::vector<paper::EdgeRef> old_supports;
    add_support(old_supports,old.oblique);
    add_support(old_supports,before_edge);
    add_support(old_supports,down_edge);
    const auto old_support=down_edge ? ray_shift_detail::step_support(polygon,event.chain.source,old.first,
        old.last,before_edge,*down_edge,old_supports,angle,false) :
        endpoint_detail::support_on_side(polygon,event.chain.source,old.first,old.last,
                                         before_edge,old_supports,angle,false);
    supported(old_support==old.oblique,
              "left-ray splice disagrees with the one-sided before support");

    const auto helper=ray_shift_detail::left_ray_helper(
        polygon,event.chain.source,event.vertex,after_edge,angle);
    RayShiftPlan result{{event.chain,TransitionKind::ray,std::move(outgoing),{}},{}};
    result.work.steps_collected=result.rewrite.outgoing.size();
    result.work.helper_builds=1;
    result.work.helper_polygon_vertices=helper.polygon_vertices;
    result.work.helper_nodes=helper.nodes.size();
    result.work.opposite_ray_edges_tested=opposite_tests;
    const auto retained=down_edge ? ray_shift_detail::moving_foot(polygon,event.chain.source,*down_edge,
                                                                  angle,false,true) :
        ray_shift_detail::local_point(vertex(polygon,old.last.vertex),angle);
    Endpoint previous=Endpoint::left();
    std::optional<paper::EdgeRef> support;
    auto emit=[&](Endpoint last,std::optional<paper::EdgeRef> oblique) {
        engine_detail::require(first_generation<std::numeric_limits<InstanceId>::max(),
                               "left-ray replacement generation overflow");
        result.rewrite.incoming.push_back({first_generation++,previous,last,oblique});
        previous=last;
    };
    for (std::size_t i=1;i<helper.nodes.size();++i) {
        const auto& node=helper.nodes[i];
        if (node.incoming==paper::StaircaseSegmentKind::oblique) {
            supported(!support || support==node.boundary_edge,
                      "left-ray helper step has multiple oblique supports");
            support=node.boundary_edge;
        }
        // The crossing link's support is needed for the bridge. Its endpoint
        // below b must not become a new main extremal vertex.
        if (node.point.y<=retained.y) break;
        if (i+1==helper.nodes.size() || !node.polygon_vertex) continue;
        supported(helper.left.x<node.point.x && node.point.y<helper.origin.y,
                  "left-ray helper has a collapsed endpoint step");
        std::vector<paper::EdgeRef> candidates;
        add_support(candidates,support);
        const auto last=Endpoint::at_vertex(*node.polygon_vertex);
        supported(endpoint_detail::support_on_side(polygon,event.chain.source,previous,last,
                      after_edge,candidates,angle,true)==support,
                  "left-ray helper support disagrees with its main-source step");
        emit(last,support);
        support.reset();
    }
    std::vector<paper::EdgeRef> bridge_supports;
    add_support(bridge_supports,support);
    add_support(bridge_supports,old.oblique);
    add_support(bridge_supports,down_edge);
    const auto bridge=down_edge ? ray_shift_detail::step_support(polygon,event.chain.source,previous,old.last,
        after_edge,*down_edge,bridge_supports,angle,true) :
        endpoint_detail::support_on_side(polygon,event.chain.source,previous,old.last,
                                         after_edge,bridge_supports,angle,true);
    emit(old.last,bridge);
    return result;
}

} // namespace projectmir::detail::events
