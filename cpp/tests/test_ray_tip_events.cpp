#include "../src/ray_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Full main snapshots, not the shift planner; shared frontier builder.
#include "../src/internal.hpp" // Polygon fixture validation only.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
using projectmir::paper::EdgeRef;

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
EventAngle at(ExactRational t) {
    return EventAngle::at(0,0,AlgebraicRoot::rational(std::move(t)));
}
EventAngle before_zero() {
    return EventAngle::at(-1,3,AlgebraicRoot::rational(1000));
}
std::vector<StepTopology> oracle(const Polygon& polygon,VertexRef source,bool right,const EventAngle& angle) {
    return step_topology(exact_staircase(polygon,source,
        (angle.quadrant()+(right ? 1u : 0u))%4,angle.coordinate().rational_value()));
}
std::vector<StepTopology> topology(const MovingStaircaseState& state,ChainKey chain) {
    std::vector<StepTopology> result;
    std::optional<InstanceId> id=state.front(chain);
    while (id) {
        const auto& step=state.step(*id);
        result.push_back({step.first,step.last,step.oblique});
        id=state.successor(*id);
    }
    return result;
}
std::vector<InstanceId> generations(const MovingStaircaseState& state,ChainKey chain) {
    std::vector<InstanceId> result;
    std::optional<InstanceId> id=state.front(chain);
    while (id) { result.push_back(*id); id=state.successor(*id); }
    return result;
}
Polygon fixture(bool left,bool clipped,bool horizontal) {
    const double y=clipped ? -3.75 : 0.0;
    Polygon polygon{{{-20,-20},{20,-21},{20,y-4},{0,y},{20,y+(horizontal ? 0 : -2)},
                     {20,15},{4,15},{0,10},{-4,15},{-24,15},{-22,8},{-12,6},{-23,4},
                     {-8,2},{-21,0},{-22,-2},{-5,-4},{-21,-6},{-22,-8},{-2,-10},{-21,-12}}, {}};
    if (left) {
        for (auto& p:polygon.outer) std::swap(p.x,p.y);
        std::reverse(polygon.outer.begin(),polygon.outer.end());
    }
    return polygon;
}
void transform(Polygon& polygon,bool right,bool rotated) {
    for (auto& p:polygon.outer) {
        if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
        if (right) p={-p.y,p.x};
        const int exponent=right ? -3 : 4;
        p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
    }
}

void verify_tip_transition(bool left,bool clipped,bool horizontal,bool right,bool rotated) {
    auto polygon=fixture(left,clipped,horizontal);
    transform(polygon,right,rotated);
    (void)projectmir::detail::normalized_polygon(polygon);
    const VertexRef source{0,left ? 13u : 7u},q{0,left ? 17u : 3u};
    const ChainKey chain{source,right};
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1000) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1000) : at(ExactRational(1)/1000);
    const auto initial=oracle(polygon,source,right,before);
    const auto expected=oracle(polygon,source,right,after);
    require(initial.size()==(left ? 5u : 6u) && expected.size()==(left ? 6u : 5u),
            "ray-tip fixture has incorrect before/after chain sizes");
    const auto bridge=clipped ? std::optional<EdgeRef>{left ? EdgeRef{0,4} : EdgeRef{0,15}} : std::nullopt;
    std::vector<StepTopology> replacement;
    if (left) {
        const std::vector<StepTopology> old_prefix{
            {Endpoint::left(),Endpoint::at_vertex(q),EdgeRef{0,16}},
            {Endpoint::at_vertex(q),Endpoint::at_vertex({0,7}),bridge}};
        require(std::equal(old_prefix.begin(),old_prefix.end(),initial.begin()),
                "released left-ray witness must be the old first extremal vertex with its incident oblique");
        replacement={
            {Endpoint::left(),Endpoint::at_vertex({0,1}),EdgeRef{0,19}},
            {Endpoint::at_vertex({0,1}),Endpoint::at_vertex({0,4}),EdgeRef{0,1}},
            {Endpoint::at_vertex({0,4}),Endpoint::at_vertex({0,7}),EdgeRef{0,4}}};
        require(std::equal(replacement.begin(),replacement.end(),expected.begin()) &&
                std::equal(initial.begin()+2,initial.end(),expected.begin()+3),
                "left-ray tip removal must replace its two old steps and retain the entire suffix");
    } else {
        const std::vector<VertexRef> initial_tips{{0,10},{0,11},{0,13},{0,16},{0,19}};
        for (std::size_t i=0;i<initial_tips.size();++i)
            require(initial[i].last==Endpoint::at_vertex(initial_tips[i]),
                    "down-ray tip fixture lost an expected before extremal vertex");
        replacement={
            {Endpoint::at_vertex({0,13}),Endpoint::at_vertex(q),bridge},
            {Endpoint::at_vertex(q),Endpoint::down(),EdgeRef{0,3}}};
        require(std::equal(initial.begin(),initial.begin()+3,expected.begin()) &&
                std::equal(replacement.begin(),replacement.end(),expected.begin()+3),
                "down-ray tip insertion must preserve the prefix and end with q plus its new support");
    }

    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto ids=generations(state,chain);
    const std::vector<InstanceId> outgoing=left ? std::vector<InstanceId>{ids[0],ids[1]} :
        std::vector<InstanceId>(ids.begin()+3,ids.end());
    const std::vector<InstanceId> survivors=left ? std::vector<InstanceId>(ids.begin()+2,ids.end()) :
        std::vector<InstanceId>(ids.begin(),ids.begin()+3);
    std::vector<const StepSpec*> addresses;
    for (auto id:survivors) addresses.push_back(&state.step(id));
    const SourceRayIndex rays(polygon,source,left ? RayFootKind::left : RayFootKind::down);
    const auto moment=rays.at_angle(event,right);
    require(moment && moment->vertices==std::vector<VertexRef>{q} && moment->before.active && moment->after.active &&
            moment->before.edge==(left ? EdgeRef{0,16} : EdgeRef{0,0}) &&
            moment->after.edge==(left ? EdgeRef{0,19} : EdgeRef{0,3}),
            "ray-tip fixture lacks the intended isolated source-ray ownership change");
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,outgoing});
    queue.schedule({2,after,CertificateKind::step,chain,{survivors.front()}});
    const auto fresh=state.next_generation();
    const auto plan=left ? plan_left_ray_shift(polygon,state,rays,{chain,event,q},fresh) :
                           plan_down_ray_shift(polygon,state,rays,{chain,event,q},fresh);
    require(topology(state,chain)==initial && state.position()==before && state.next_generation()==fresh &&
            queue.contains(1) && queue.size()==2,"ray-tip planner changed state before its transaction");
    require(plan.rewrite.kind==TransitionKind::ray && plan.rewrite.outgoing==outgoing &&
            plan.rewrite.incoming.size()==replacement.size(),"ray-tip planner selected the wrong local changed range");
    for (std::size_t i=0;i<replacement.size();++i) {
        const auto& actual=plan.rewrite.incoming[i];
        require(actual.id==fresh+i && StepTopology{actual.first,actual.last,actual.oblique}==replacement[i],
                "ray-tip replacement has incorrect generation, extremal vertex or oblique support");
    }
    require(plan.work.steps_collected==outgoing.size() && plan.work.helper_builds==(left ? 1u : 0u),
            "ray-tip planning inspected an unrelated step or rebuilt an unnecessary helper");
    const auto update=queue.apply(event,{plan.rewrite});
    require(update.work.old_steps_visited==outgoing.size() && update.work.new_steps_validated==replacement.size(),
            "ray-tip transaction touched more than its changed prefix/suffix");
    for (std::size_t i=0;i<survivors.size();++i)
        require(state.live(survivors[i]) && &state.step(survivors[i])==addresses[i],
                "ray-tip update invalidated an unchanged step handle");
    require(queue.size()==1 && queue.contains(2) && !queue.contains(1),
            "ray-tip dependency cancellation disturbed an unaffected certificate");
    require(topology(state,chain)==expected,"ray-tip local transition disagrees with exact after-event geometry");
}

void transformed_tip_events() {
    for (bool left:{false,true}) for (bool clipped:{false,true}) for (bool horizontal:{false,true})
        for (bool right:{false,true}) for (bool rotated:{false,true}) {
            try { verify_tip_transition(left,clipped,horizontal,right,rotated); }
            catch (const std::exception& error) {
                throw std::runtime_error("left="+std::to_string(left)+", clip="+std::to_string(clipped)+
                    ", horizontal="+std::to_string(horizontal)+", right="+std::to_string(right)+
                    ", rotate="+std::to_string(rotated)+": "+error.what());
            }
        }
}

void missing_released_tip_is_retryable() {
    const auto polygon=fixture(true,false,false);
    const VertexRef source{0,13},q{0,17};
    const ChainKey chain{source,false};
    const auto initial=oracle(polygon,source,false,before_zero());
    require(initial.size()==5 && initial[0].last==Endpoint::at_vertex(q),
            "missing-tip regression lacks a genuine released before-state extremal vertex");
    // Deliberately stale topology: erase the witness while leaving a connected
    // chain. This is not claimed to be another valid geometric before-state.
    auto stale=initial;
    stale[0].last=stale[1].last;
    stale[0].oblique=stale[1].oblique;
    stale.erase(stale.begin()+1);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(stale,next)}},before_zero());
    const auto fresh=state.next_generation();
    const auto ids=generations(state,chain);
    const SourceRayIndex rays(polygon,source,RayFootKind::left);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::ray,chain,{ids.front()}});
    bool rejected=false;
    try { (void)plan_left_ray_shift(polygon,state,rays,{chain,at(0),q},fresh); }
    catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected,"left-ray planner silently accepted a missing released extremal vertex");
    require(state.position()==before_zero() && state.next_generation()==fresh && generations(state,chain)==ids &&
            topology(state,chain)==stale && queue.size()==1 && queue.contains(1),
            "missing-tip rejection consumed state or the pending ray event");
}

void generation_overflow_is_retryable() {
    for (bool left:{false,true}) {
        const auto polygon=fixture(left,false,true);
        const VertexRef source{0,left ? 13u : 7u},q{0,left ? 17u : 3u};
        const ChainKey chain{source,false};
        const auto initial=oracle(polygon,source,false,before_zero());
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before_zero());
        const auto ids=generations(state,chain);
        const auto fresh=state.next_generation();
        const SourceRayIndex rays(polygon,source,left ? RayFootKind::left : RayFootKind::down);
        LiveCertificateQueue queue(state);
        queue.schedule({1,at(0),CertificateKind::ray,chain,{left ? ids.front() : ids.back()}});
        bool rejected=false;
        try {
            if (left) (void)plan_left_ray_shift(polygon,state,rays,{chain,at(0),q},std::numeric_limits<InstanceId>::max());
            else (void)plan_down_ray_shift(polygon,state,rays,{chain,at(0),q},std::numeric_limits<InstanceId>::max());
        } catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"multi-step ray-tip replacement overflow was not rejected");
        require(state.position()==before_zero() && state.next_generation()==fresh && generations(state,chain)==ids &&
                topology(state,chain)==initial && queue.size()==1 && queue.contains(1),
                "ray-tip generation overflow changed pending state");
        const auto plan=left ? plan_left_ray_shift(polygon,state,rays,{chain,at(0),q},fresh) :
                               plan_down_ray_shift(polygon,state,rays,{chain,at(0),q},fresh);
        queue.apply(at(0),{plan.rewrite});
        require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1000)),
                "valid ray-tip rewrite could not be retried after generation overflow");
    }
}

void inward_left_and_outward_down_jumps() {
    for (bool down:{false,true}) for (bool oblique:{false,true})
        for (bool two_feet:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true}) {
        Polygon polygon{{{-10,-10},{-4,0},{0,8},{oblique ? 2.0 : -2.0,0},
                         {4,3},{6,-3},{12,-1},{12,14},{8,8},{2,14},{-10,14}},{}};
        VertexRef source{0,8},q{0,2};
        if (two_feet) {
            // The departing first tip is the only tip; avoid an unrelated
            // horizontal bottom-edge event at the tested orientation.
            if (oblique) {
                polygon={{{-10,-10},{-4,0},{0,8},{12,-4},{14,0},{14,14},{8,8},{2,14},{-10,14}},{}};
                source.vertex=6;
            } else {
                polygon={{{-10,-10},{-4,0},{0,8},{-2,0},{-4,-8},{14,-4},{14,14},{8,8},{2,14},{-10,14}},{}};
                source.vertex=7;
            }
        }
        if (down) {
            for (auto& p:polygon.outer) std::swap(p.x,p.y);
            std::reverse(polygon.outer.begin(),polygon.outer.end());
            source.vertex=polygon.outer.size()-1-source.vertex;
            q.vertex=polygon.outer.size()-1-q.vertex;
        }
        transform(polygon,right,rotated);
        (void)projectmir::detail::normalized_polygon(polygon);
        const ChainKey chain{source,right};
        const auto event=rotated ? at(ExactRational(4)/3) : at(0);
        const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1000) : before_zero();
        const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1000) : at(ExactRational(1)/1000);
        const auto initial=oracle(polygon,source,right,before),expected=oracle(polygon,source,right,after);
        require(initial.size()==(two_feet ? (down ? 1u : 2u) : (down ? 2u : 3u)) &&
                expected.size()==(two_feet ? (down ? 2u : 1u) : (down ? 3u : 2u)),
                "opposite-jump fixture has wrong tip counts");
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
        const auto generation=state.next_generation();
        const SourceRayIndex rays(polygon,source,down ? RayFootKind::down : RayFootKind::left);
        const auto owner=down ? state.back(chain) : state.front(chain);
        const auto survivor=two_feet ? std::optional<InstanceId>{} :
            std::optional<InstanceId>{down ? state.front(chain) : state.back(chain)};
        const auto* address=survivor ? &state.step(*survivor) : nullptr;
        LiveCertificateQueue queue(state);
        queue.schedule({1,event,CertificateKind::ray,chain,{owner}});
        if (survivor) queue.schedule({2,after,CertificateKind::step,chain,{*survivor}});
        const auto plan=down ? plan_down_ray_shift(polygon,state,rays,{chain,event,q},generation) :
                               plan_left_ray_shift(polygon,state,rays,{chain,event,q},generation);
        require(plan.rewrite.outgoing.size()==(down ? 1u : 2u) &&
                plan.rewrite.incoming.size()==(down ? 2u : 1u) &&
                plan.work.helper_builds==0 && plan.work.order_nodes_visited==0 &&
                plan.work.steps_collected==plan.rewrite.outgoing.size(),
                "opposite-jump update rebuilt or searched a chain");
        require(topology(state,chain)==initial,"opposite-jump planning mutated live state");
        queue.apply(event,{plan.rewrite});
        require(topology(state,chain)==expected,"opposite-jump local update differs from exact frontier");
        if (survivor) require(&state.step(*survivor)==address && queue.contains(2) && queue.size()==1,
                             "opposite-jump update invalidated unaffected steps/certificates");
        else require(queue.empty(),"opposite-jump update retained an obsolete certificate");
    }
}
} // namespace

int main() {
    std::string context;
    try {
        context="transformed tip appearance/removal"; transformed_tip_events();
        context="missing released tip"; missing_released_tip_is_retryable();
        context="generation overflow"; generation_overflow_is_retryable();
        context="inward-left/outward-down jumps"; inward_left_and_outward_down_jumps();
    } catch (const std::exception& error) {
        std::cerr<<"ray-tip events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"source-ray tip appearance/removal tests passed\n";
}
