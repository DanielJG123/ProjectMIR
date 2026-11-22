#include "../src/ray_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Independent snapshots, test-only.
#include "../src/internal.hpp" // Fixture topology validation only.

#include <cmath>
#include <iostream>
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
std::vector<StepTopology> oracle(const Polygon& polygon,VertexRef source,bool right,
                                const EventAngle& angle) {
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
Polygon fixture(double notch_y=0) {
    return {{{-20,-20},{20,-21},{20,notch_y-4},{0,notch_y},{20,notch_y+4},
             {20,15},{4,15},{0,10},{-4,15},{-24,15},{-22,8},{-12,6},{-23,4},
             {-8,2},{-21,0},{-22,-2},{-5,-4},{-21,-6},{-22,-8},{-2,-10},{-21,-12}}, {}};
}
void validate(const Polygon& polygon) {
    (void)projectmir::detail::normalized_polygon(polygon);
}

void verify_contraction(Polygon polygon,bool clipped,bool right,bool rotated) {
    validate(polygon);
    const VertexRef source{0,7},blocker{0,3},retained{0,13};
    const ChainKey chain{source,right};
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1000) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1000) : at(ExactRational(1)/1000);
    const auto initial=oracle(polygon,source,right,before);
    const auto expected=oracle(polygon,source,right,after);
    require(initial.size()==6 && expected.size()==4,"ray-shift fixture lost its six-to-four step contraction");
    const std::vector<VertexRef> old_tips{{0,10},{0,11},{0,13},{0,16},{0,19}};
    for (std::size_t i=0;i<old_tips.size();++i)
        require(initial[i].last==Endpoint::at_vertex(old_tips[i]),"before oracle has unexpected extremal tips");
    require(expected.back().first==Endpoint::at_vertex(retained) && expected.back().last==Endpoint::down(),
            "new first-exit blocker must truncate the frontier without becoming an extremal tip");
    require(initial[3].oblique==EdgeRef{0,15},"cut step must initially have the descending boundary support");
    require(expected.back().oblique==(clipped ? std::optional<EdgeRef>{{0,15}} : std::nullopt),
            "after oracle does not distinguish an oblique clip from complete oblique removal");

    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto ids=generations(state,chain);
    const std::vector<InstanceId> outgoing(ids.begin()+3,ids.end());
    std::vector<const StepSpec*> prefix_addresses;
    for (std::size_t i=0;i<3;++i) prefix_addresses.push_back(&state.step(ids[i]));
    const SourceRayIndex rays(polygon,source,RayFootKind::down);
    const auto ray=rays.at_angle(event,right);
    require(ray && ray->before.active && ray->after.active && ray->vertices==std::vector<VertexRef>{blocker} &&
            ray->before.edge==EdgeRef{0,0} && ray->after.edge==EdgeRef{0,3},
            "fixture needs one visible down-ray blocker and a strict source-foot support jump");
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,outgoing});
    queue.schedule({2,after,CertificateKind::step,chain,{ids.front()}});
    const auto fresh=state.next_generation();
    const auto plan=plan_down_ray_shift(polygon,state,rays,{chain,event,blocker},fresh);
    require(topology(state,chain)==initial && state.position()==before && state.next_generation()==fresh &&
            queue.size()==2 && queue.contains(1),"planning consumed the pending event or mutated staircase state");
    require(plan.rewrite.kind==TransitionKind::ray && plan.rewrite.outgoing==outgoing &&
            plan.rewrite.incoming.size()==1,"down-ray contraction did not replace precisely the affected suffix");
    const auto& incoming=plan.rewrite.incoming.front();
    require(incoming.id==fresh && incoming.first==Endpoint::at_vertex(retained) && incoming.last==Endpoint::down() &&
            incoming.oblique==expected.back().oblique,"down-ray replacement has incorrect identity, endpoints or support");
    require(plan.work.steps_collected==outgoing.size() && plan.work.order_nodes_visited<=4,
            "down-ray planner scanned outside the affected suffix or exceeded an AVL search path");
    const auto result=queue.apply(event,{plan.rewrite});
    require(result.work.old_steps_visited==3 && result.work.new_steps_validated==1 &&
            result.retired==outgoing && result.created==std::vector<InstanceId>{fresh},
            "ray transaction did not touch exactly the output-sensitive changed range");
    for (std::size_t i=0;i<3;++i)
        require(state.live(ids[i]) && &state.step(ids[i])==prefix_addresses[i],
                "ray suffix contraction invalidated an untouched prefix handle");
    require(queue.size()==1 && queue.contains(2) && !queue.contains(1),
            "ray event cancellation affected unrelated certificates or retained a retired dependency");
    require(topology(state,chain)==expected,"local ray shift disagrees with independent exact after-event staircase");
}

void isolated_suffix_contractions() {
    for (bool clipped:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true}) {
        auto polygon=fixture(clipped ? -3.75 : 0.0);
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            if (right) p={-p.y,p.x};
            const int exponent=right ? -3 : 4;
            p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
        }
        try { verify_contraction(std::move(polygon),clipped,right,rotated); }
        catch (const std::exception& error) {
            throw std::runtime_error("clip="+std::to_string(clipped)+", right="+std::to_string(right)+
                ", rotate="+std::to_string(rotated)+": "+error.what());
        }
    }
}

void rejected_witnesses_are_retryable() {
    const auto polygon=fixture();
    const VertexRef source{0,7},blocker{0,3};
    const ChainKey chain{source,false};
    const auto event=at(0),before=before_zero();
    const auto initial=oracle(polygon,source,false,before);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto ids=generations(state,chain);
    const auto fresh=state.next_generation();
    const SourceRayIndex rays(polygon,source,RayFootKind::down);
    const SourceRayIndex wrong_foot(polygon,source,RayFootKind::left);
    const SourceRayIndex wrong_source(polygon,{0,3},RayFootKind::down);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,{ids.back()}});
    const DownRayShiftEvent correct{chain,event,blocker};
    auto unchanged=[&] {
        require(state.position()==before && state.next_generation()==fresh && generations(state,chain)==ids &&
                topology(state,chain)==initial && queue.contains(1) && queue.size()==1,
                "rejected ray event is not retryable without reconstructing state");
    };
    auto malformed=[&](const SourceRayIndex& index,const DownRayShiftEvent& witness,InstanceId generation) {
        bool rejected=false;
        try { (void)plan_down_ray_shift(polygon,state,index,witness,generation); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"malformed ray event/index was not rejected explicitly"); unchanged();
    };
    malformed(wrong_foot,correct,fresh);
    malformed(wrong_source,correct,fresh);
    malformed(rays,correct,fresh-1);
    auto past=correct; past.angle=EventAngle::at(-1,3,AlgebraicRoot::rational(999));
    malformed(rays,past,fresh);
    auto unresolved=[&](const DownRayShiftEvent& witness) {
        bool rejected=false;
        try { (void)plan_down_ray_shift(polygon,state,rays,witness,fresh); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported geometric ray witness was accepted"); unchanged();
    };
    auto wrong_vertex=correct; wrong_vertex.vertex={0,13}; unresolved(wrong_vertex);
    auto not_an_event=correct; not_an_event.angle=at(ExactRational(1)/1000); unresolved(not_an_event);
    const auto plan=plan_down_ray_shift(polygon,state,rays,correct,fresh);
    queue.apply(event,{plan.rewrite});
    require(!queue.contains(1) && topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1000)),
            "corrected ray witness could not be applied after rejected attempts");
}

void unsupported_mixed_change() {
    const auto mixed=fixture(2.0); // The new foot height equals retained extremal vertex 13.
    for (const auto* polygon:{&mixed}) {
        validate(*polygon);
        const VertexRef source{0,7},blocker{0,3};
        const ChainKey chain{source,false};
        const auto initial=oracle(*polygon,source,false,before_zero());
        const SourceRayIndex rays(*polygon,source,RayFootKind::down);
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before_zero());
        const auto ids=generations(state,chain);
        const auto fresh=state.next_generation();
        LiveCertificateQueue queue(state);
        queue.schedule({1,at(0),CertificateKind::ray,chain,{ids.back()}});
        bool rejected=false;
        try { (void)plan_down_ray_shift(*polygon,state,rays,{chain,at(0),blocker},fresh); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"mixed endpoint-height source-ray event was silently treated as isolated");
        require(state.position()==before_zero() && state.next_generation()==fresh && generations(state,chain)==ids &&
                topology(state,chain)==initial && queue.size()==1 && queue.contains(1),
                "unsupported ray event altered pending state");
    }
}
} // namespace

int main() {
    std::string context;
    try {
        context="isolated down-ray contractions"; isolated_suffix_contractions();
        context="retryable invalid witnesses"; rejected_witnesses_are_retryable();
        context="mixed-event rejection"; unsupported_mixed_change();
    } catch (const std::exception& error) {
        std::cerr<<"ray-step events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"local source-ray suffix contraction tests passed\n";
}
