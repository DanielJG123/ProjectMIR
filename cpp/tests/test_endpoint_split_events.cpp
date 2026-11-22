#include "../src/endpoint_step_events.hpp"
#include "../src/exact_staircase.hpp" // Snapshot construction is test-only.
#include "../src/internal.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
using projectmir::paper::EdgeRef;

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
EventAngle at(ExactRational t) { return EventAngle::at(0,0,AlgebraicRoot::rational(std::move(t))); }
EventAngle before_zero() { return EventAngle::at(-1,3,AlgebraicRoot::rational(1024)); }
std::vector<StepTopology> oracle(const Polygon& polygon,VertexRef source,bool right,const EventAngle& angle) {
    const auto local=right ? angle.shifted_quarters(1) : angle;
    return step_topology(exact_staircase(polygon,source,local.quadrant(),local.coordinate().rational_value()));
}
std::vector<StepTopology> topology(const MovingStaircaseState& state,ChainKey chain) {
    std::vector<StepTopology> result;
    for (std::optional<InstanceId> id=state.front(chain);id;id=state.successor(*id)) {
        const auto& step=state.step(*id);
        result.push_back({step.first,step.last,step.oblique});
    }
    return result;
}
Polygon fixture(bool oblique) {
    // L=(-5,10), b=(-1,0), v=(-4.5,0). Before zero, v is below b;
    // afterwards it is a new tip between L and b. The lower child gains
    // edge 11. With a higher vertex 10, edge 10 is inherited by the upper
    // child; otherwise both the original step and upper child are hinges.
    return {{{-10,-10},{-2,-10},{-1,0},{-.5,-10},{10,15},{2,15},{0,10},
             {-2,15},{-4,10.25},{-6,9.75},{-6,oblique ? 1.0 : -1.0},{-4.5,0},{-4,-5}}, {}};
}
constexpr VertexRef source{0,6},incoming{0,11},bottom{0,2};
constexpr EdgeRef foot_edge{0,8};

void transition(bool oblique,bool right,bool rotated,int exponent) {
    auto polygon=fixture(oblique);
    for (auto& point:polygon.outer) {
        const auto old=point;
        if (rotated) point={3*old.x-4*old.y,4*old.x+3*old.y};
        if (right) point={-point.y,point.x};
        point={std::ldexp(point.x,exponent)+1024,std::ldexp(point.y,exponent)-512};
    }
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
    const ChainKey chain{source,right};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,right,before),next)}},before);
    const auto owner=state.front(chain),survivor=state.back(chain);
    require(owner!=survivor,"split fixture needs an unaffected neighboring step");
    const auto original=topology(state,chain);
    require(original.front()==StepTopology{Endpoint::left(),Endpoint::at_vertex(bottom),
                oblique ? std::optional<EdgeRef>(EdgeRef{0,10}) : std::nullopt},
            "split fixture has wrong explicit before topology");
    const auto* survivor_address=&state.step(survivor);
    const auto generation=state.next_generation();
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{owner}});
    queue.schedule({2,after,CertificateKind::step,chain,{survivor}});
    const auto plan=plan_endpoint_split_event(polygon,state,
        {chain,owner,event,foot_edge,incoming},generation);
    require(plan.kind==TransitionKind::split && plan.outgoing==std::vector<InstanceId>{owner} &&
            plan.incoming.size()==2,"endpoint split did not produce one-to-two local replacement");
    require(plan.incoming[0].id==generation && plan.incoming[1].id==generation+1 &&
            plan.incoming[0].first==Endpoint::left() &&
            plan.incoming[0].last==Endpoint::at_vertex(incoming) &&
            plan.incoming[0].oblique==original.front().oblique &&
            plan.incoming[1].first==Endpoint::at_vertex(incoming) &&
            plan.incoming[1].last==Endpoint::at_vertex(bottom) &&
            plan.incoming[1].oblique==EdgeRef{0,11},
            "endpoint split selected wrong child endpoints/supports");
    require(topology(state,chain)==original && state.next_generation()==generation && queue.size()==2,
            "pure endpoint split planning changed live state");
    const auto changed=queue.apply(event,{plan});
    require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==2,
            "endpoint split touched more than its affected step");
    require(&state.step(survivor)==survivor_address && queue.size()==1 && queue.contains(2),
            "endpoint split disturbed an unaffected neighbor or certificate");
    require(topology(state,chain)==oracle(polygon,source,right,after),
            "endpoint split differs from independent exact after snapshot");
}

void invalid_witnesses_are_retryable() {
    const auto polygon=fixture(true);
    const ChainKey chain{source,false};
    const auto before=before_zero(),event=at(0),after=at(ExactRational(1)/1024);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before),next)}},before);
    const auto owner=state.front(chain),generation=state.next_generation();
    const auto original=topology(state,chain);
    const auto* owner_address=&state.step(owner);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{owner}});
    const EndpointSplitEvent correct{chain,owner,event,foot_edge,incoming};
    auto reject=[&](const EndpointSplitEvent& witness,bool malformed,InstanceId fresh) {
        bool rejected=false;
        try { (void)plan_endpoint_split_event(polygon,state,witness,fresh); }
        catch (const UnresolvedStepEvent&) { rejected=!malformed; }
        catch (const std::invalid_argument&) { rejected=malformed; }
        require(rejected,"invalid endpoint split witness was accepted or had the wrong error kind");
    };
    auto wrong=correct; wrong.angle=at(ExactRational(1)/3); reject(wrong,false,generation);
    wrong=correct; wrong.vertex=bottom; reject(wrong,false,generation);
    wrong=correct; wrong.vertex=source; reject(wrong,false,generation);
    wrong=correct; wrong.foot_edge={0,0}; reject(wrong,false,generation);
    wrong=correct; wrong.step=state.back(chain); reject(wrong,false,generation);
    wrong=correct; wrong.step=generation; reject(wrong,true,generation);
    wrong=correct; wrong.chain.right=true; reject(wrong,true,generation);
    wrong=correct; wrong.angle=EventAngle::at(-1,3,AlgebraicRoot::rational(512)); reject(wrong,true,generation);
    reject(correct,true,owner);
    reject(correct,true,std::numeric_limits<InstanceId>::max());
    require(topology(state,chain)==original && state.next_generation()==generation &&
            &state.step(owner)==owner_address && queue.size()==1 && queue.next_batch()->angle==event,
            "rejected endpoint split modified state or consumed the pending event");
    queue.apply(event,{plan_endpoint_split_event(polygon,state,correct,generation)});
    require(queue.empty() && topology(state,chain)==oracle(polygon,source,false,after),
            "correct endpoint split was not retryable");
    reject(correct,true,state.next_generation());
}

void secondary_ray_tie_is_not_a_strict_split() {
    auto polygon=fixture(true);
    polygon.outer[incoming.vertex].x=-5;
    (void)projectmir::detail::normalized_polygon(polygon);
    const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    const auto original=topology(state,chain);
    bool rejected=false;
    try { (void)plan_endpoint_split_event(polygon,state,
        {chain,state.front(chain),at(0),foot_edge,incoming},state.next_generation()); }
    catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && topology(state,chain)==original,
            "compound horizontal/secondary-ray corner was handled as an isolated split");
}

void nonincident_oblique_alignment_needs_a_compound_plan() {
    auto polygon=fixture(true);
    // At zero L=(-5,10), with X_L'=5. The old unrelated oblique
    // g=[(-5,7),(-5,-1)] becomes vertical. Its upper vertex has X'=7
    // and therefore enters to the RIGHT of L immediately afterwards.
    // Merely deleting g would omit that new tip and its incident edge 9.
    polygon.outer[8]={-4,11};
    polygon.outer[9]={-6,9};
    polygon.outer[10]={-5,7};
    polygon.outer[11]={-5,-1};
    (void)projectmir::detail::normalized_polygon(polygon);
    const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    const auto original=topology(state,chain);
    require(original.front()==StepTopology{Endpoint::left(),Endpoint::at_vertex(bottom),EdgeRef{0,10}},
            "compound alignment fixture lacks the unrelated old oblique");
    const auto after=oracle(polygon,source,false,at(ExactRational(1)/1024));
    require(after.size()==original.size()+1 &&
            after[0]==StepTopology{Endpoint::left(),Endpoint::at_vertex({0,10}),EdgeRef{0,9}} &&
            after[1]==StepTopology{Endpoint::at_vertex({0,10}),Endpoint::at_vertex(bottom),std::nullopt},
            "compound alignment fixture did not gain its expected secondary-ray tip");
    LiveCertificateQueue queue(state);
    const auto owner=state.front(chain),generation=state.next_generation();
    const auto* owner_address=&state.step(owner);
    queue.schedule({1,at(0),CertificateKind::step,chain,{owner}});
    bool rejected=false;
    try { (void)plan_endpoint_step_event(polygon,state,
        {chain,owner,at(0),EndpointEventKind::left_oblique_disappears,foot_edge,EdgeRef{0,10}},generation); }
    catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && topology(state,chain)==original && state.next_generation()==generation &&
            &state.step(owner)==owner_address && queue.size()==1 && queue.next_batch()->angle==at(0),
            "nonincident aligned oblique was silently removed without its simultaneous vertex entry");
}
}

int main() {
    try {
        for (bool oblique:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true})
            for (int exponent:{-12,0,12}) transition(oblique,right,rotated,exponent);
        invalid_witnesses_are_retryable();
        secondary_ray_tie_is_not_a_strict_split();
        nonincident_oblique_alignment_needs_a_compound_plan();
    } catch (const std::exception& error) {
        std::cerr<<"endpoint split events: "<<error.what()<<'\n';
        return 1;
    }
    return 0;
}
