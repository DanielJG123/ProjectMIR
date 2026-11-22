#include "../src/endpoint_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Independent snapshot oracle, test-only.
#include "../src/internal.hpp" // Validate fixture topology, not local updates.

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
    return EventAngle::at(-1,3,AlgebraicRoot::rational(1024));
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

struct Fixture {
    Polygon polygon;
    VertexRef source,opposite;
    EdgeRef support;
};
Fixture left_fixture(bool hole) {
    // The left foot and its downward intersection with y=opposite.y both
    // lie strictly inside one vertical edge. No source ray hits a vertex.
    if (hole) return {{{{-10,-10},{5,2},{10,-10},{10,20},{8,8},{-10,20}},
                        {{{-2,0},{-2,10},{0,10},{0,0}}}},
                      {0,4},{0,1},{1,2}};
    return {{{{0,0},{5,2},{10,0},{10,10},{8,8},{0,10}},{}},
            {0,4},{0,1},{0,5}};
}
Fixture reflected_fixture(Fixture input) {
    // Reflection swaps endpoint roles AND reverses rotation. Reversing each
    // ring restores canonical winding, without changing the polygon domain.
    auto ring_size=[&](std::size_t ring) {
        return ring==0 ? input.polygon.outer.size() : input.polygon.holes.at(ring-1).size();
    };
    input.source.vertex=ring_size(input.source.ring)-1-input.source.vertex;
    input.opposite.vertex=ring_size(input.opposite.ring)-1-input.opposite.vertex;
    const auto n=ring_size(input.support.ring);
    input.support.edge=(2*n-2-input.support.edge)%n;
    auto reflect=[](auto& ring) {
        for (auto& point:ring) std::swap(point.x,point.y);
        std::reverse(ring.begin(),ring.end());
    };
    reflect(input.polygon.outer);
    for (auto& ring:input.polygon.holes) reflect(ring);
    return input;
}

void local_endpoint_transition(bool down,bool hole,bool right,bool rotated,int exponent) {
    auto fixture=left_fixture(hole);
    if (down) fixture=reflected_fixture(std::move(fixture));
    auto transform=[&](auto& ring) {
        for (auto& point:ring) {
            const auto original=point;
            if (rotated) point={3*original.x-4*original.y,4*original.x+3*original.y};
            if (right) point={-point.y,point.x};
            point={std::ldexp(point.x,exponent)+1048576,
                   std::ldexp(point.y,exponent)-262144};
        }
    };
    transform(fixture.polygon.outer);
    for (auto& ring:fixture.polygon.holes) transform(ring);
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
    const ChainKey chain{fixture.source,right};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,right,before),next)}},before);
    const auto step=down ? state.back(chain) : state.front(chain);
    const auto& old=state.step(step);
    require(old.first==(down ? Endpoint::at_vertex(fixture.opposite) : Endpoint::left()) &&
            old.last==(down ? Endpoint::down() : Endpoint::at_vertex(fixture.opposite)),
            "endpoint fixture has unexpected extremal endpoints");
    require(old.oblique==(down ? std::nullopt : std::optional<EdgeRef>(fixture.support)),
            "endpoint fixture has unexpected before support");
    const auto survivor=down ? state.front(chain) : state.back(chain);
    require(survivor!=step,"endpoint fixture needs an unaffected step");
    const auto* survivor_address=&state.step(survivor);
    const auto old_first=old.first,old_last=old.last;
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{step}});
    // Unrelated dependency/certificate must survive the local update too.
    queue.schedule({2,after,CertificateKind::step,chain,{survivor}});
    const EndpointStepEvent witness{chain,step,event,
        down ? EndpointEventKind::down_oblique_appears : EndpointEventKind::left_oblique_disappears,
        fixture.support};
    const auto plan=plan_endpoint_step_event(fixture.polygon,state,witness,state.next_generation());
    require(plan.outgoing==std::vector<InstanceId>{step} && plan.incoming.size()==1 &&
            plan.incoming[0].first==old_first && plan.incoming[0].last==old_last &&
            plan.incoming[0].oblique==(down ? std::optional<EdgeRef>(fixture.support) : std::nullopt),
            "endpoint planner changed endpoints or chose the wrong support");
    const auto changed=queue.apply(event,{plan});
    require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==1,
            "endpoint transition touched more than one step");
    require(&state.step(survivor)==survivor_address && queue.size()==1 && queue.contains(2),
            "endpoint transition replaced unaffected state or certificates");
    require(topology(state,chain)==oracle(fixture.polygon,fixture.source,right,after),
            "endpoint local update differs from exact after geometry");
}

Fixture nonfoot_fixture() {
    // At tan(theta)=1/4, e3 becomes vertical but the down foot stays on e4.
    // In the unnormalized local chart, a=(21/4,-1/4),
    // D=(10,-429/328), and e3 ends at (21/4,-191/16). Thus the hinge is
    // strictly inside e3, not at either polygon vertex or on the foot edge.
    return {{{{-10,-10},{0,3},{3,-10},{5,1},{7.75,-10},{12,14},{8,8},{2,12},{-2,4}},{}},
            {0,6},{0,3},{0,4}};
}

void nonfoot_oblique_transition(bool down,bool right,bool at_cut,int exponent) {
    auto fixture=nonfoot_fixture();
    EdgeRef oblique{0,3};
    if (!down) {
        fixture=reflected_fixture(std::move(fixture));
        oblique={0,4};
    }
    auto transform=[&](auto& ring) {
        for (auto& point:ring) {
            if (at_cut) {
                const auto p=point;
                // Rotate the event onto zero using an exact similarity.
                point=down ? projectmir::Point{4*p.x+p.y,-p.x+4*p.y} :
                             projectmir::Point{4*p.x-p.y,p.x+4*p.y};
            }
            if (right) point={-point.y,point.x};
            point={std::ldexp(point.x,exponent)+1024,
                   std::ldexp(point.y,exponent)-512};
        }
    };
    transform(fixture.polygon.outer);
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const auto event=at_cut ? at(0) : down ? at(ExactRational(1)/4) :
        EventAngle::at(-1,3,AlgebraicRoot::rational(4));
    const auto before=at_cut ? before_zero() : down ? at(ExactRational(1)/4-ExactRational(1)/1024) :
        EventAngle::at(-1,3,AlgebraicRoot::rational(4-ExactRational(1)/1024));
    const auto after=at_cut ? at(ExactRational(1)/1024) : down ? at(ExactRational(1)/4+ExactRational(1)/1024) :
        EventAngle::at(-1,3,AlgebraicRoot::rational(4+ExactRational(1)/1024));
    const ChainKey chain{fixture.source,right};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,right,before),next)}},before);
    const auto id=down ? state.back(chain) : state.front(chain);
    const auto& old=state.step(id);
    require(old.first==(down ? Endpoint::at_vertex(fixture.opposite) : Endpoint::left()) &&
            old.last==(down ? Endpoint::down() : Endpoint::at_vertex(fixture.opposite)) &&
            old.oblique==(down ? std::optional<EdgeRef>(oblique) : std::nullopt),
            "non-foot alignment fixture has the wrong before step");
    const auto survivor=down ? state.front(chain) : state.back(chain);
    require(survivor!=id,"non-foot alignment needs an unaffected step");
    const auto* survivor_address=&state.step(survivor);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{id}});
    queue.schedule({2,after,CertificateKind::step,chain,{survivor}});
    const EndpointStepEvent witness{chain,id,event,
        down ? EndpointEventKind::down_oblique_disappears : EndpointEventKind::left_oblique_appears,
        fixture.support,oblique};
    const auto plan=plan_endpoint_step_event(fixture.polygon,state,witness,state.next_generation());
    require(plan.outgoing==std::vector<InstanceId>{id} && plan.incoming.size()==1 &&
            plan.incoming[0].first==old.first && plan.incoming[0].last==old.last &&
            plan.incoming[0].oblique==(down ? std::nullopt : std::optional<EdgeRef>(oblique)),
            "non-foot alignment changed endpoints or selected the foot edge as oblique");
    const auto changed=queue.apply(event,{plan});
    require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==1 &&
            &state.step(survivor)==survivor_address && queue.size()==1 && queue.contains(2),
            "non-foot alignment replaced unaffected state or certificates");
    require(topology(state,chain)==oracle(fixture.polygon,fixture.source,right,after),
            "non-foot alignment local update differs from exact after geometry");
}

void nonfoot_invalid_witnesses_and_finite_incidence() {
    auto fixture=nonfoot_fixture();
    const auto event=at(ExactRational(1)/4),before=at(ExactRational(6)/25),after=at(ExactRational(13)/50);
    const ChainKey chain{fixture.source,false};
    const auto baseline=oracle(fixture.polygon,fixture.source,false,before);
    // This hole is above the source in the event chart and does not alter the
    // staircase. Its e0 has EXACTLY the same vertical supporting line as e3,
    // but its finite Y interval [49/8,33/4] cannot contain the hinge.
    fixture.polygon.holes={{{3,9},{3.5,7},{3.375,6.96875},{2.875,8.96875}}};
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    require(oracle(fixture.polygon,fixture.source,false,before)==baseline &&
            oracle(fixture.polygon,fixture.source,false,after)==
                oracle(nonfoot_fixture().polygon,fixture.source,false,after),
            "finite-incidence fixture changed the intended staircase");
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(baseline,next)}},before);
    const auto id=state.back(chain),generation=state.next_generation();
    const auto original=topology(state,chain);
    const auto* address=&state.step(id);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{id}});
    const EndpointStepEvent correct{chain,id,event,EndpointEventKind::down_oblique_disappears,
                                    fixture.support,EdgeRef{0,3}};
    auto rejected=[&](const EndpointStepEvent& witness,const char* expected_reason=nullptr) {
        bool failed=false;
        try { (void)plan_endpoint_step_event(fixture.polygon,state,witness,generation); }
        catch (const UnresolvedStepEvent& error) {
            failed=true;
            require(!expected_reason || std::string(error.what()).find(expected_reason)!=std::string::npos,
                    "non-foot witness was rejected for a different condition than the regression checks");
        }
        require(failed,"invalid non-foot oblique witness was accepted");
        require(topology(state,chain)==original && &state.step(id)==address &&
                state.next_generation()==generation && queue.size()==1 && queue.next_batch()->angle==event,
                "rejected non-foot witness mutated state or consumed the pending event");
    };
    auto wrong=correct;
    wrong.angle=at(ExactRational(13)/50); rejected(wrong);
    wrong=correct; wrong.oblique_edge=EdgeRef{0,1}; rejected(wrong);
    wrong=correct; wrong.oblique_edge=EdgeRef{1,0}; rejected(wrong,"finite edge/hinge incidence");
    wrong=correct; wrong.foot_edge={0,2}; rejected(wrong);
    wrong=correct; wrong.kind=EndpointEventKind::down_oblique_appears; rejected(wrong);
    wrong=correct; wrong.kind=EndpointEventKind::left_oblique_disappears; rejected(wrong);

    const auto foot=fixed_edge_ray_foot(fixture.polygon,fixture.source,fixture.support,event,RayFootKind::down);
    require(foot.x==10 && foot.y==QuadraticValue(ExactRational(-429)/328),
            "non-foot fixture lost its analytically constructed foot");
    const auto false_edge=interior_detail::edge(fixture.polygon,{1,0});
    const auto p=algebraic_local_point(false_edge.first,event),q=algebraic_local_point(false_edge.second,event);
    require(p.x==QuadraticValue(ExactRational(21)/4) && p.x==q.x &&
            q.y==QuadraticValue(ExactRational(49)/8) && p.y==QuadraticValue(ExactRational(33)/4) && foot.y<q.y,
            "false witness does not isolate a finite-edge versus supporting-line distinction");

    // A structurally valid but geometrically incorrect before support is not
    // permission for the local planner to overwrite the state's certificate.
    auto incorrect=baseline;
    incorrect.back().oblique.reset();
    InstanceId wrong_next=1;
    MovingStaircaseState wrong_state({{chain,instantiate_steps(incorrect,wrong_next)}},before);
    bool rejected_before=false;
    try { (void)plan_endpoint_step_event(fixture.polygon,wrong_state,correct,wrong_state.next_generation()); }
    catch (const UnresolvedStepEvent&) { rejected_before=true; }
    require(rejected_before && topology(wrong_state,chain)==incorrect,
            "non-foot alignment accepted or changed an incorrect before support");
    const auto plan=plan_endpoint_step_event(fixture.polygon,state,correct,generation);
    queue.apply(event,{plan});
    require(queue.empty() && topology(state,chain)==oracle(fixture.polygon,fixture.source,false,after),
            "valid non-foot retry did not commit the exact endpoint event");
}

void invalid_witnesses_remain_retryable() {
    const auto fixture=left_fixture(false);
    const ChainKey chain{fixture.source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,false,before_zero()),next)}},before_zero());
    const auto step=state.front(chain);
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    const EndpointStepEvent correct{chain,step,at(0),EndpointEventKind::left_oblique_disappears,fixture.support};
    auto unsupported=[&](const EndpointStepEvent& witness) {
        bool rejected=false;
        try { (void)plan_endpoint_step_event(fixture.polygon,state,witness,state.next_generation()); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported endpoint geometry was silently accepted");
    };
    auto malformed=[&](const EndpointStepEvent& witness,InstanceId generation) {
        bool rejected=false;
        try { (void)plan_endpoint_step_event(fixture.polygon,state,witness,generation); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"malformed endpoint witness was silently accepted");
    };
    auto wrong=correct;
    wrong.angle=at(ExactRational(1)/3); unsupported(wrong);
    wrong=correct; wrong.foot_edge={0,0}; unsupported(wrong);
    wrong=correct; wrong.kind=EndpointEventKind::down_oblique_appears; unsupported(wrong);
    wrong=correct; wrong.step=state.next_generation(); malformed(wrong,state.next_generation());
    wrong=correct; wrong.chain.right=true; malformed(wrong,state.next_generation());
    wrong=correct;
    wrong.angle=EventAngle::at(-1,3,AlgebraicRoot::rational(512));
    malformed(wrong,state.next_generation());
    malformed(correct,step);
    require(topology(state,chain)==original && queue.size()==1 && queue.next_batch()->angle==at(0),
            "rejected endpoint witness mutated state or consumed the pending event");
    const auto plan=plan_endpoint_step_event(fixture.polygon,state,correct,state.next_generation());
    queue.apply(at(0),{plan});
    require(queue.empty() && topology(state,chain)==
            oracle(fixture.polygon,fixture.source,false,at(ExactRational(1)/1024)),
            "valid retry did not commit the endpoint event");
    // Retired generations cannot be revived by a geometrically valid retry.
    malformed(correct,state.next_generation());
}

void fixed_foot_intersections_and_limits() {
    const auto fixture=left_fixture(false);
    auto foot=fixed_edge_ray_foot(fixture.polygon,fixture.source,fixture.support,at(0),RayFootKind::left);
    require(foot.x==0 && foot.y==8,"vertical support returned the wrong left foot");
    foot=fixed_edge_ray_foot(fixture.polygon,fixture.source,{0,1},at(0),RayFootKind::down);
    require(foot.x==8 && foot.y==QuadraticValue(ExactRational(4)/5),
            "oblique support returned the wrong down foot");
    // The helper is also exact away from rational event angles.
    const auto angle=EventAngle::at(0,0,AlgebraicRoot::quadratic(32,0,-1,RootBranch::upper));
    const auto t=QuadraticValue::generator(angle.coordinate());
    foot=fixed_edge_ray_foot(fixture.polygon,fixture.source,fixture.support,angle,RayFootKind::left);
    require(foot.x==8*t-8*t*t && foot.y==8-8*t,
            "irrational fixed-edge foot was rounded or used the wrong chart");
    auto reject=[](const Polygon& polygon,VertexRef source,EdgeRef edge,RayFootKind kind) {
        bool rejected=false;
        try { (void)fixed_edge_ray_foot(polygon,source,edge,at(0),kind); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported fixed-edge foot incidence was accepted");
    };
    const Polygon box{{{0,0},{10,0},{10,10},{0,10}}, {}};
    reject(box,{0,2},{0,0},RayFootKind::left); // Parallel ray/support line.
    reject(box,{0,2},{0,1},RayFootKind::down);
    reject(box,{0,2},{0,1},RayFootKind::left); // Edge's domain side faces away.
    reject(box,{0,2},{0,2},RayFootKind::down);
    reject(fixture.polygon,{0,0},fixture.support,RayFootKind::left); // Lower endpoint.
    reject(fixture.polygon,{0,5},fixture.support,RayFootKind::left); // Upper endpoint.
    auto wrong_direction=fixture;
    wrong_direction.polygon.holes={{{6,1.75},{6,3},{7,3},{7,1.75}}};
    wrong_direction.source={0,1};
    wrong_direction.support={1,2};
    (void)projectmir::detail::normalized_polygon(wrong_direction.polygon);
    reject(wrong_direction.polygon,wrong_direction.source,wrong_direction.support,RayFootKind::left);
    wrong_direction=reflected_fixture(std::move(wrong_direction));
    reject(wrong_direction.polygon,wrong_direction.source,wrong_direction.support,RayFootKind::down);

    // Deliberate contract test: the exterior edge is hidden behind the hole.
    // Local finite incidence accepts it; only visibility/ray shooting can
    // identify the true first exit. Do not silently turn this helper into an
    // O(n) ray scan or mistake its successful return for certification.
    const auto hidden=left_fixture(true);
    foot=fixed_edge_ray_foot(hidden.polygon,hidden.source,{0,5},at(0),RayFootKind::left);
    const auto snapshot=exact_staircase(hidden.polygon,hidden.source,0,0);
    require(foot.x==-10 && foot.y==8 && snapshot.left_foot.x==0 && snapshot.left_foot.y==8,
            "fixed-edge helper was mistaken for a first-exit visibility oracle");
}

void both_chains_commit_atomically() {
    // Both source horizontal feet stay on vertical exterior edges. The left
    // chain loses its first oblique while the quarter-turned right chain
    // gains its last one. The source downward ray crosses an edge interior,
    // so this is not a coincident source-ray/shift event.
    const Polygon polygon{{{0,0},{2,2},{4,0},{8,3},{10,0},{10,10},{5,8},{0,10}}, {}};
    const VertexRef source{0,6};
    const ChainKey left{source,false},right{source,true};
    (void)projectmir::detail::normalized_polygon(polygon);
    InstanceId next=1;
    auto initial_left=instantiate_steps(oracle(polygon,source,false,before_zero()),next);
    auto initial_right=instantiate_steps(oracle(polygon,source,true,before_zero()),next);
    MovingStaircaseState state({{left,initial_left},{right,initial_right}},before_zero());
    const auto first=state.front(left),last=state.back(right);
    require(state.step(first).last==Endpoint::at_vertex({0,1}) &&
            state.step(last).first==Endpoint::at_vertex({0,3}),
            "double endpoint fixture has unexpected opposite extrema");
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,left,{first}});
    queue.schedule({2,at(0),CertificateKind::step,right,{last}});
    const auto pending=queue.next_batch();
    require(pending && pending->certificates.size()==2,"double endpoint event was not batched");
    const auto left_plan=plan_endpoint_step_event(polygon,state,
        {left,first,at(0),EndpointEventKind::left_oblique_disappears,{0,7}},state.next_generation());
    const auto right_plan=plan_endpoint_step_event(polygon,state,
        {right,last,at(0),EndpointEventKind::down_oblique_appears,{0,4}},state.next_generation()+1);
    const auto changed=queue.apply(at(0),{right_plan,left_plan});
    require(changed.work.old_steps_visited==2 && changed.work.new_steps_validated==2 && queue.empty(),
            "double endpoint update was not one local atomic batch");
    const auto after=at(ExactRational(1)/1024);
    require(topology(state,left)==oracle(polygon,source,false,after) &&
            topology(state,right)==oracle(polygon,source,true,after),
            "double endpoint batch differs from exact after geometry");
}

void coincident_source_ray_requires_compound_handler() {
    // Moving the original bottom tip onto the source's vertical line, then
    // reflecting, puts the down-step upper vertex on the source's horizontal
    // ray at the event. It is strictly southwest BEFORE the event but leaves
    // the staircase afterwards. The down foot remains strictly inside its
    // own fixed edge, so checking that foot alone misses this mixed event.
    auto fixture=left_fixture(false);
    fixture.polygon.outer[1].x=8;
    fixture=reflected_fixture(std::move(fixture));
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const ChainKey chain{fixture.source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,false,before_zero()),next)}},before_zero());
    const auto step=state.back(chain);
    require(state.step(step).first==Endpoint::at_vertex(fixture.opposite) &&
            state.step(step).last==Endpoint::down() && !state.step(step).oblique,
            "mixed source-ray fixture does not have its intended valid before step");
    const auto foot=fixed_edge_ray_foot(fixture.polygon,fixture.source,fixture.support,at(0),RayFootKind::down);
    require(foot.x==8 && foot.y==0,"mixed fixture changed the certified down-foot support");
    const auto after=oracle(fixture.polygon,fixture.source,false,at(ExactRational(1)/1024));
    for (const auto& item:after)
        require(item.first!=Endpoint::at_vertex(fixture.opposite) &&
                item.last!=Endpoint::at_vertex(fixture.opposite),
                "mixed fixture did not lose the source-aligned extremal vertex");
    const auto before=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    bool rejected=false;
    try {
        (void)plan_endpoint_step_event(fixture.polygon,state,
            {chain,step,at(0),EndpointEventKind::down_oblique_appears,fixture.support},state.next_generation());
    } catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && topology(state,chain)==before && queue.size()==1 && queue.next_batch()->angle==at(0),
            "mixed source-ray event was partially handled or consumed its pending certificate");
}
} // namespace

int main() {
    try {
        for (bool down:{false,true}) for (bool hole:{false,true})
            for (bool right:{false,true}) for (bool rotated:{false,true})
                for (int exponent:{-20,0,20})
                    local_endpoint_transition(down,hole,right,rotated,exponent);
        for (bool down:{false,true}) for (bool right:{false,true}) for (bool at_cut:{false,true})
            for (int exponent:{-12,0,12}) nonfoot_oblique_transition(down,right,at_cut,exponent);
        nonfoot_invalid_witnesses_and_finite_incidence();
        invalid_witnesses_remain_retryable();
        fixed_foot_intersections_and_limits();
        both_chains_commit_atomically();
        coincident_source_ray_requires_compound_handler();
    } catch (const std::exception& error) {
        std::cerr<<"endpoint step events: "<<error.what()<<'\n';
        return 1;
    }
    return 0;
}
