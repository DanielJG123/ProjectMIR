#include "../src/ray_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Full main snapshots, not the shift planner; test-only.
#include "../src/internal.hpp" // Validate fixtures, not the transition.

#include <algorithm>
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
Polygon reflected(Polygon polygon) {
    // Reflection exchanges the foot roles and reverses angular time. Reverse
    // the rings too, retaining canonical winding and explicit reference maps.
    auto transform=[](auto& ring) {
        for (auto& p:ring) std::swap(p.x,p.y);
        std::reverse(ring.begin(),ring.end());
    };
    transform(polygon.outer);
    for (auto& hole:polygon.holes) transform(hole);
    return polygon;
}
Polygon fixture(double notch_y=0) {
    return reflected({{{-20,-20},{20,-21},{20,notch_y-4},{0,notch_y},{20,notch_y+4},
                       {20,15},{4,15},{0,10},{-4,15},{-24,15},{-22,8},{-12,6},{-23,4},
                       {-8,2},{-21,0},{-22,-2},{-5,-4},{-21,-6},{-22,-8},{-2,-10},{-21,-12}}, {}});
}
void validate(const Polygon& polygon) {
    (void)projectmir::detail::normalized_polygon(polygon);
}

void verify_expansion(Polygon polygon,bool clipped,bool right,bool rotated) {
    validate(polygon);
    // Vertex i maps to 20-i and edge i to (40-i)%21 under reflection.
    const VertexRef source{0,13},witness{0,17},retained{0,7};
    const ChainKey chain{source,right};
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1000) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1000) : at(ExactRational(1)/1000);
    const auto initial=oracle(polygon,source,right,before);
    const auto expected=oracle(polygon,source,right,after);
    require(initial.size()==4 && expected.size()==6,"left-ray fixture lost its four-to-six step expansion");
    const std::vector<VertexRef> old_tips{{0,7},{0,9},{0,10}};
    const std::vector<VertexRef> new_tips{{0,1},{0,4},{0,7},{0,9},{0,10}};
    for (std::size_t i=0;i<old_tips.size();++i)
        require(initial[i].last==Endpoint::at_vertex(old_tips[i]),"before oracle has unexpected left-ray extremal tips");
    for (std::size_t i=0;i<new_tips.size();++i)
        require(expected[i].last==Endpoint::at_vertex(new_tips[i]),"after oracle has unexpected left-ray extremal tips");
    require(initial.front().first==Endpoint::left() && initial.front().last==Endpoint::at_vertex(retained) &&
            initial.front().oblique==(clipped ? std::optional<EdgeRef>{{0,4}} : std::nullopt),
            "left-ray bridge fixture lost its distinct hinge/old-oblique cases");
    const std::vector<StepTopology> explicit_prefix{
        {Endpoint::left(),Endpoint::at_vertex({0,1}),EdgeRef{0,19}},
        {Endpoint::at_vertex({0,1}),Endpoint::at_vertex({0,4}),EdgeRef{0,1}},
        {Endpoint::at_vertex({0,4}),Endpoint::at_vertex(retained),EdgeRef{0,4}}};
    require(std::equal(explicit_prefix.begin(),explicit_prefix.end(),expected.begin()),
            "new prefix must extend to retained vertex 7 with its full boundary support, not stop at the helper foot");
    require(std::equal(initial.begin()+1,initial.end(),expected.begin()+3),
            "test fixture contains an independent change in the supposedly unaffected suffix");

    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto ids=generations(state,chain);
    std::vector<const StepSpec*> suffix_addresses;
    for (std::size_t i=1;i<ids.size();++i) suffix_addresses.push_back(&state.step(ids[i]));
    const SourceRayIndex rays(polygon,source,RayFootKind::left);
    const auto ray=rays.at_angle(event,right);
    require(ray && ray->before.active && ray->after.active && ray->vertices==std::vector<VertexRef>{witness} &&
            ray->before.edge==EdgeRef{0,16} && ray->after.edge==EdgeRef{0,19},
            "fixture requires one departing left-ray blocker and the correct before/after exit edges");
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,{ids.front()}});
    queue.schedule({2,after,CertificateKind::step,chain,{ids.back()}});
    const auto fresh=state.next_generation();
    const auto plan=plan_left_ray_shift(polygon,state,rays,{chain,event,witness},fresh);
    require(topology(state,chain)==initial && state.position()==before && state.next_generation()==fresh &&
            queue.size()==2 && queue.contains(1),"left-ray planning consumed the event or mutated before-state");
    require(plan.rewrite.kind==TransitionKind::ray && plan.rewrite.outgoing==std::vector<InstanceId>{ids.front()} &&
            plan.rewrite.incoming.size()==3,"left-ray expansion replaced more than the first old step");
    for (std::size_t i=0;i<explicit_prefix.size();++i) {
        const auto& actual=plan.rewrite.incoming[i];
        require(actual.id==fresh+i && StepTopology{actual.first,actual.last,actual.oblique}==explicit_prefix[i],
                "left-ray splice has an incorrect generation, tip or defining support");
    }
    require(plan.work.steps_collected==1 && plan.work.helper_builds==1,
            "left-ray expansion must collect one old step and construct one witness helper only");
    const auto result=queue.apply(event,{plan.rewrite});
    require(result.work.old_steps_visited==1 && result.work.new_steps_validated==3 &&
            result.retired==std::vector<InstanceId>{ids.front()} &&
            result.created==std::vector<InstanceId>{fresh,fresh+1,fresh+2},
            "left-ray transaction did not perform the specified local prefix splice");
    for (std::size_t i=1;i<ids.size();++i)
        require(state.live(ids[i]) && &state.step(ids[i])==suffix_addresses[i-1],
                "left-ray prefix expansion invalidated an untouched suffix handle");
    require(queue.size()==1 && queue.contains(2) && !queue.contains(1),
            "left-ray event disturbed unrelated certificates or retained retired dependencies");
    require(topology(state,chain)==expected,"left-ray local expansion differs from exact after-event geometry");
}

void transformed_expansions() {
    for (bool clipped:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true}) {
        auto polygon=fixture(clipped ? -3.75 : 0.0);
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            if (right) p={-p.y,p.x};
            const int exponent=right ? -3 : 4;
            p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
        }
        try { verify_expansion(std::move(polygon),clipped,right,rotated); }
        catch (const std::exception& error) {
            throw std::runtime_error("clip="+std::to_string(clipped)+", right="+std::to_string(right)+
                ", rotate="+std::to_string(rotated)+": "+error.what());
        }
    }
}

void rejected_witnesses_are_retryable() {
    const auto polygon=fixture();
    const VertexRef source{0,13},witness{0,17};
    const ChainKey chain{source,false};
    const auto before=before_zero(),event=at(0);
    const auto initial=oracle(polygon,source,false,before);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto ids=generations(state,chain);
    const auto fresh=state.next_generation();
    const SourceRayIndex rays(polygon,source,RayFootKind::left);
    const SourceRayIndex wrong_foot(polygon,source,RayFootKind::down);
    const SourceRayIndex wrong_source(polygon,witness,RayFootKind::left);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,{ids.front()}});
    const LeftRayShiftEvent correct{chain,event,witness};
    auto unchanged=[&] {
        require(state.position()==before && state.next_generation()==fresh && generations(state,chain)==ids &&
                topology(state,chain)==initial && queue.contains(1) && queue.size()==1,
                "rejected left-ray witness consumed state or its queued certificate");
    };
    auto malformed=[&](const SourceRayIndex& index,const LeftRayShiftEvent& candidate,InstanceId generation) {
        bool rejected=false;
        try { (void)plan_left_ray_shift(polygon,state,index,candidate,generation); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"malformed left-ray index/event was not rejected explicitly"); unchanged();
    };
    malformed(wrong_foot,correct,fresh);
    malformed(wrong_source,correct,fresh);
    malformed(rays,correct,fresh-1);
    auto past=correct; past.angle=EventAngle::at(-1,3,AlgebraicRoot::rational(999));
    malformed(rays,past,fresh);
    auto unresolved=[&](const LeftRayShiftEvent& candidate) {
        bool rejected=false;
        try { (void)plan_left_ray_shift(polygon,state,rays,candidate,fresh); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported left-ray geometry was accepted"); unchanged();
    };
    auto wrong_vertex=correct; wrong_vertex.vertex={0,7}; unresolved(wrong_vertex);
    auto not_an_event=correct; not_an_event.angle=at(ExactRational(1)/1000); unresolved(not_an_event);
    const auto plan=plan_left_ray_shift(polygon,state,rays,correct,fresh);
    queue.apply(event,{plan.rewrite});
    require(!queue.contains(1) && topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1000)),
            "correct left-ray witness did not remain applicable after rejected retries");
}

void unsupported_mixed_event() {
    const auto mixed=fixture(2.0);
    for (const auto* polygon:{&mixed}) {
        validate(*polygon);
        const auto n=polygon->outer.size();
        const VertexRef source{0,n-1-7},witness{0,n-1-3};
        const ChainKey chain{source,false};
        const auto initial=oracle(*polygon,source,false,before_zero());
        require(initial.front().last==Endpoint::at_vertex({0,7}),
                "mixed-cut fixture lost the extremal vertex aligned with its departing source-ray witness");
        const SourceRayIndex rays(*polygon,source,RayFootKind::left);
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before_zero());
        const auto ids=generations(state,chain);
        const auto fresh=state.next_generation();
        LiveCertificateQueue queue(state);
        queue.schedule({1,at(0),CertificateKind::ray,chain,{ids.front()}});
        bool rejected=false;
        try { (void)plan_left_ray_shift(*polygon,state,rays,{chain,at(0),witness},fresh); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"mixed seam expansion was silently treated as an isolated splice");
        require(state.position()==before_zero() && state.next_generation()==fresh && generations(state,chain)==ids &&
                topology(state,chain)==initial && queue.contains(1) && queue.size()==1,
                "unsupported left-ray event altered pending state");
    }
}

Polygon narrow_strip_fixture(bool hole=false) {
    // u=(10,0), q=(0,0), v=(-11,-15). The far-left edge lies on
    // y=x+11. Immediately after zero, the main ray's foot has
    // X=-11-21t+O(t^2), whereas the literal S(q) foot has
    // X=-11-11t+O(t^2), with X_v=-11-15t strictly between them.
    Polygon polygon{{{-12,-32},{-11,-15},{-8,-34},{-6,-33},{-4,-18},{-2,-34},
                     {0,-33},{2,-21},{4,-34},{6,-23},{8,-25},{15,-35},
                     {15,-4},{10,0},{15,4},{15,20},{4,20},{0,0},
                     {-4,20},{-5,6},{-25,-14}}, {}};
    if (hole) polygon.holes.push_back({{-8,-10},{-8,-8},{-6,-8},{-6,-10}});
    return polygon;
}

bool has_tip(const std::vector<StepTopology>& steps,VertexRef ref) {
    return std::any_of(steps.begin(),steps.end(),[&](const StepTopology& step) {
        return step.first==Endpoint::at_vertex(ref) || step.last==Endpoint::at_vertex(ref);
    });
}

void projected_helper_narrow_strip_and_hole() {
    namespace eg=projectmir::detail::event_geometry;
    const VertexRef source{0,13},released{0,17},strip_vertex{0,1},retained{0,7};
    const ChainKey chain{source,false};
    const auto before=before_zero(),event=at(0),after=at(ExactRational(1)/1000);
    for (bool hole:{false,true}) {
        const auto polygon=narrow_strip_fixture(hole);
        validate(polygon);
        const auto initial=oracle(polygon,source,false,before);
        const auto expected=oracle(polygon,source,false,after);
        require(initial.size()==4 && initial.front().last==Endpoint::at_vertex(retained),
                "strip fixture must leave the old first step and three suffix steps available");
        if (!hole) {
            const eg::ExactDomain domain(polygon);
            const ExactRational t=after.coordinate().rational_value();
            const auto main_foot=domain.first_exit(eg::exact(polygon.outer[source.vertex]),{-1,-t});
            const auto literal_foot=domain.first_exit(eg::exact(polygon.outer[released.vertex]),{-1,-t});
            const ExactRational main_x=main_foot.point.x+t*main_foot.point.y;
            const ExactRational literal_x=literal_foot.point.x+t*literal_foot.point.y;
            const ExactRational vertex_x=-11-15*t;
            require(main_foot.incident_edges==std::vector<EdgeRef>{{0,19}} &&
                    literal_foot.incident_edges==std::vector<EdgeRef>{{0,19}} &&
                    main_x<vertex_x && vertex_x<literal_x,
                    "analytic strip fixture did not put the tip between the main and literal-helper feet");
            require(has_tip(expected,strip_vertex) &&
                    !has_tip(oracle(polygon,released,false,after),strip_vertex),
                    "literal S(q) regression must actually omit a valid main-frontier tip");
        } else {
            require(!has_tip(expected,strip_vertex),
                    "an enclosed hole must obstruct the previously valid narrow-strip corner");
            require(std::any_of(expected.begin(),expected.end(),[](const StepTopology& step) {
                return (step.first.kind==EndpointKind::vertex && step.first.vertex.ring==1) ||
                       (step.last.kind==EndpointKind::vertex && step.last.vertex.ring==1);
            }),"hole-blocked expansion needs an actual hole-boundary extremal contact");
        }
        const auto seam=std::find_if(expected.begin(),expected.end(),[&](const StepTopology& step) {
            return step.last==Endpoint::at_vertex(retained);
        });
        require(seam!=expected.end(),"strip expansion lost its retained seam");
        const auto replacement_count=static_cast<std::size_t>(std::distance(expected.begin(),seam))+1;
        require(std::equal(initial.begin()+1,initial.end(),seam+1,expected.end()),
                "strip/hole fixture unexpectedly changed the retained suffix");
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
        const auto ids=generations(state,chain);
        std::vector<const StepSpec*> addresses;
        for (std::size_t i=1;i<ids.size();++i) addresses.push_back(&state.step(ids[i]));
        const SourceRayIndex rays(polygon,source,RayFootKind::left);
        LiveCertificateQueue queue(state);
        queue.schedule({1,event,CertificateKind::ray,chain,{ids.front()}});
        queue.schedule({2,after,CertificateKind::step,chain,{ids.back()}});
        const auto plan=plan_left_ray_shift(polygon,state,rays,{chain,event,released},state.next_generation());
        require(plan.rewrite.outgoing==std::vector<InstanceId>{ids.front()} &&
                plan.rewrite.incoming.size()==replacement_count && plan.work.steps_collected==1 &&
                plan.work.helper_builds==1,"projected helper did not produce precisely the newly exposed prefix");
        queue.apply(event,{plan.rewrite});
        require(topology(state,chain)==expected,
                "projected-helper splice differs from exact main geometry in the strip/hole regression");
        for (std::size_t i=1;i<ids.size();++i)
            require(&state.step(ids[i])==addresses[i-1],"projected helper rebuilt an unchanged suffix step");
        require(queue.size()==1 && queue.contains(2),"projected helper disturbed the retained suffix certificate");
    }
}
} // namespace

int main() {
    std::string context;
    try {
        context="transformed left-ray expansions"; transformed_expansions();
        context="retryable invalid witnesses"; rejected_witnesses_are_retryable();
        context="mixed-event rejection"; unsupported_mixed_event();
        context="projected helper strip and hole"; projected_helper_narrow_strip_and_hole();
    } catch (const std::exception& error) {
        std::cerr<<"left-ray step events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"local source-ray prefix expansion tests passed\n";
}
