#include "../src/endpoint_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Independent snapshot oracle, test-only.
#include "../src/internal.hpp" // Validate fixture topology, not event updates.

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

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
    VertexRef source,vertex,opposite;
    EdgeRef support,interior_support;
};
Fixture left_fixture(bool entry,bool hole) {
    // At theta=0 the left foot is (0,8) and the entering/leaving vertex
    // is (0,3). Changing the support slope reverses the exact crossing.
    if (hole) return {
        {{{-10,-10},{0,3},{3,-10},{5,1},{10,-10},{12,14},{8,8},{6,16},{-10,16}},
         {{{-6,12},{entry ? 4.0 : 2.0,12},{entry ? -4.0 : -2.0,4},{-6,4}}}},
        {0,6},{0,1},{0,3},{1,1},{0,1}};
    return {{{{-10,-10},{0,3},{3,-10},{5,1},{10,-10},{12,14},{8,8},
               {entry ? 4.0 : 2.0,12},{entry ? -4.0 : -2.0,4}},{}},
            {0,6},{0,1},{0,3},{0,7},{0,1}};
}
Fixture reflected_fixture(Fixture fixture) {
    // Reflection exchanges left/down feet and reverses directed rotation.
    // Ring reversal restores outer-CCW/hole-CW winding.
    auto ring_size=[&](std::size_t ring) {
        return ring==0 ? fixture.polygon.outer.size() : fixture.polygon.holes.at(ring-1).size();
    };
    for (auto* ref:{&fixture.source,&fixture.vertex,&fixture.opposite})
        ref->vertex=ring_size(ref->ring)-1-ref->vertex;
    for (auto* ref:{&fixture.support,&fixture.interior_support}) {
        const auto n=ring_size(ref->ring);
        ref->edge=(2*n-2-ref->edge)%n;
    }
    auto reflect=[](auto& ring) {
        for (auto& point:ring) std::swap(point.x,point.y);
        std::reverse(ring.begin(),ring.end());
    };
    reflect(fixture.polygon.outer);
    for (auto& ring:fixture.polygon.holes) reflect(ring);
    return fixture;
}

void verify_transition(Fixture fixture,bool down,bool entry,bool right,
                       const EventAngle& before,const EventAngle& event,const EventAngle& after) {
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const ChainKey chain{fixture.source,right};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,right,before),next)}},before);
    const auto adjacent=down ? state.back(chain) : state.front(chain);
    const auto& old=state.step(adjacent);
    require(old.first==(down ? Endpoint::at_vertex(entry ? fixture.opposite : fixture.vertex) : Endpoint::left()) &&
            old.last==(down ? Endpoint::down() : Endpoint::at_vertex(entry ? fixture.opposite : fixture.vertex)),
            "endpoint vertex fixture has the wrong foot-adjacent before step");
    require(old.oblique==(entry ? std::optional<EdgeRef>(fixture.interior_support) : std::nullopt),
            "endpoint vertex fixture has the wrong before support");
    const auto survivor=down ? state.front(chain) : state.back(chain);
    require(survivor!=adjacent,"endpoint vertex fixture needs an unaffected step");
    const auto* survivor_address=&state.step(survivor);
    std::vector<InstanceId> outgoing{adjacent};
    if (!entry) {
        const auto second=down ? state.predecessor(adjacent) : state.successor(adjacent);
        require(second.has_value() && *second!=survivor,"endpoint loss fixture lacks an interior neighboring step");
        require(state.step(*second).oblique==fixture.interior_support,
                "endpoint loss fixture has the wrong interior support");
        if (down) outgoing.insert(outgoing.begin(),*second);
        else outgoing.push_back(*second);
    }
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,outgoing});
    queue.schedule({2,after,CertificateKind::step,chain,{survivor}});
    const auto generation=state.next_generation();
    const EndpointVertexEvent witness{chain,adjacent,event,down ? RayFootKind::down : RayFootKind::left,
        entry ? EndpointVertexKind::entry : EndpointVertexKind::loss,fixture.support,fixture.vertex};
    const auto plan=plan_endpoint_vertex_event(fixture.polygon,state,witness,generation);
    require(plan.kind==TransitionKind::endpoint && plan.outgoing==outgoing &&
            plan.incoming.size()==(entry ? 2u : 1u),"endpoint vertex event produced the wrong local rewrite shape");
    require(plan.incoming.front().first==(down ? Endpoint::at_vertex(fixture.opposite) : Endpoint::left()) &&
            plan.incoming.back().last==(down ? Endpoint::down() : Endpoint::at_vertex(fixture.opposite)),
            "endpoint vertex event changed the retained outer endpoints");
    if (entry) require(plan.incoming[0].last==Endpoint::at_vertex(fixture.vertex) &&
                       plan.incoming[1].first==Endpoint::at_vertex(fixture.vertex),
                       "endpoint entry did not insert its defining vertex");
    if (entry) require(!plan.incoming[down ? 1 : 0].oblique &&
                       plan.incoming[down ? 0 : 1].oblique==fixture.interior_support,
                       "endpoint entry selected the wrong child supports");
    else require(plan.incoming[0].oblique==fixture.interior_support,
                 "endpoint loss did not retain the surviving oblique support");
    const auto update=queue.apply(event,{plan});
    require(update.work.old_steps_visited==(entry ? 1u : 2u) &&
            update.work.new_steps_validated==(entry ? 2u : 1u),
            "endpoint vertex update touched more than its local steps");
    require(&state.step(survivor)==survivor_address && queue.size()==1 && queue.contains(2),
            "endpoint vertex update disturbed unrelated state or a certificate");
    require(topology(state,chain)==oracle(fixture.polygon,fixture.source,right,after),
            "endpoint vertex update differs from exact after-event geometry");
}

void transformed_transition(bool original_entry,bool hole,bool down,bool right,bool rotated,int exponent) {
    auto fixture=left_fixture(original_entry,hole);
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
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
    verify_transition(std::move(fixture),down,original_entry!=down,right,before,event,after);
}

void irrational_entry() {
    auto fixture=left_fixture(false,false);
    fixture.polygon.outer[fixture.vertex.vertex].x=-0.125;
    // A moving-foot incidence is rational in the chart, not generally a
    // vertex-pair alignment. This exact root is strictly between 4/25 and 1/6.
    const auto event=EventAngle::at(0,0,AlgebraicRoot::quadratic(168,-15,-2,RootBranch::upper));
    require(!event.coordinate().is_rational(),"irrational fixture lost its quadratic root");
    verify_transition(std::move(fixture),false,true,false,at(ExactRational(4)/25),event,at(ExactRational(1)/6));
}

void invalid_witnesses_remain_retryable() {
    const auto fixture=left_fixture(true,false);
    const ChainKey chain{fixture.source,false};
    const auto before=before_zero(),event=at(0),after=at(ExactRational(1)/1024);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,false,before),next)}},before);
    const auto step=state.front(chain);
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{step}});
    const EndpointVertexEvent correct{chain,step,event,RayFootKind::left,EndpointVertexKind::entry,
                                      fixture.support,fixture.vertex};
    auto unsupported=[&](const EndpointVertexEvent& witness) {
        bool rejected=false;
        try { (void)plan_endpoint_vertex_event(fixture.polygon,state,witness,state.next_generation()); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected,"unsupported endpoint vertex witness was accepted");
    };
    auto malformed=[&](const EndpointVertexEvent& witness,InstanceId generation) {
        bool rejected=false;
        try { (void)plan_endpoint_vertex_event(fixture.polygon,state,witness,generation); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"malformed endpoint vertex witness was accepted");
    };
    auto wrong=correct;
    wrong.angle=at(ExactRational(1)/3); unsupported(wrong);
    wrong=correct; wrong.kind=EndpointVertexKind::loss; unsupported(wrong);
    wrong=correct; wrong.foot=RayFootKind::down; unsupported(wrong);
    wrong=correct; wrong.foot_edge={0,0}; unsupported(wrong);
    wrong=correct; wrong.vertex=fixture.source; unsupported(wrong);
    wrong=correct; wrong.step=state.next_generation(); malformed(wrong,state.next_generation());
    wrong=correct; wrong.chain.right=true; malformed(wrong,state.next_generation());
    wrong=correct; wrong.kind=static_cast<EndpointVertexKind>(99); malformed(wrong,state.next_generation());
    wrong=correct; wrong.foot=static_cast<RayFootKind>(99); malformed(wrong,state.next_generation());
    wrong=correct; wrong.angle=EventAngle::at(-1,3,AlgebraicRoot::rational(512));
    malformed(wrong,state.next_generation());
    malformed(correct,step);
    malformed(correct,std::numeric_limits<InstanceId>::max());
    require(topology(state,chain)==original && queue.size()==1 && queue.next_batch()->angle==event,
            "rejected endpoint vertex event modified state or consumed its certificate");
    const auto plan=plan_endpoint_vertex_event(fixture.polygon,state,correct,state.next_generation());
    queue.apply(event,{plan});
    require(queue.empty() && topology(state,chain)==oracle(fixture.polygon,fixture.source,false,after),
            "a valid retry failed after rejected endpoint vertex witnesses");
    malformed(correct,state.next_generation());
}

void hidden_secondary_witness(bool down) {
    // The lower collinear vertex is a real boundary vertex on the secondary
    // ray, but the old oblique intercepts that ray at the upper vertex first.
    // Select the original crossing direction so reflection is an ENTRY too:
    // this reaches the exposure guard, rather than a loss identity check.
    auto fixture=left_fixture(!down,false);
    fixture.polygon.outer.insert(fixture.polygon.outer.begin()+1,{0,2});
    ++fixture.source.vertex;
    ++fixture.opposite.vertex;
    ++fixture.support.edge;
    ++fixture.interior_support.edge;
    // fixture.vertex still refers to index 1, the newly inserted hidden point.
    if (down) fixture=reflected_fixture(std::move(fixture));
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const ChainKey chain{fixture.source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,false,before_zero()),next)}},before_zero());
    const auto step=down ? state.back(chain) : state.front(chain);
    require(state.step(step).oblique==fixture.interior_support,
            "hidden witness fixture lacks its blocking oblique");
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    bool rejected=false;
    try {
        (void)plan_endpoint_vertex_event(fixture.polygon,state,
            {chain,step,at(0),down ? RayFootKind::down : RayFootKind::left,
             EndpointVertexKind::entry,fixture.support,fixture.vertex},state.next_generation());
    } catch (const UnresolvedStepEvent& error) {
        rejected=std::string(error.what()).find("hidden behind")!=std::string::npos;
    }
    require(rejected,"secondary-line incidence accepted a hidden vertex or missed its exposure guard");
    require(topology(state,chain)==original && queue.size()==1 && queue.next_batch()->angle==at(0),
            "hidden secondary witness altered state or consumed its pending certificate");
    // The actual upper vertex remains retryable at the same pending event.
    // Reflection reverses indexing as well as chain order.
    const VertexRef upper{0,down ? fixture.polygon.outer.size()-3 : 2};
    const auto plan=plan_endpoint_vertex_event(fixture.polygon,state,
        {chain,step,at(0),down ? RayFootKind::down : RayFootKind::left,
         EndpointVertexKind::entry,fixture.support,upper},state.next_generation());
    queue.apply(at(0),{plan});
    require(queue.empty() && topology(state,chain)==
            oracle(fixture.polygon,fixture.source,false,at(ExactRational(1)/1024)),
            "visible endpoint entry was not retryable after hidden witness rejection");
}

void simultaneous_support_alignment_is_explicit() {
    auto fixture=left_fixture(false,false);
    fixture.polygon.outer[7]={0,12};
    fixture.polygon.outer[8]={0,4};
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const ChainKey chain{fixture.source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(
        oracle(fixture.polygon,fixture.source,false,before_zero()),next)}},before_zero());
    const auto step=state.front(chain);
    require(state.step(step).last.kind==EndpointKind::vertex,
            "mixed endpoint fixture lacks a finite extremal vertex");
    const auto vertex=state.step(step).last.vertex;
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    bool rejected=false;
    try {
        (void)plan_endpoint_vertex_event(fixture.polygon,state,
            {chain,step,at(0),RayFootKind::left,EndpointVertexKind::loss,fixture.support,vertex},
            state.next_generation());
    } catch (const UnresolvedStepEvent& error) {
        rejected=std::string(error.what()).find("neighboring/source collapse")!=std::string::npos;
    }
    require(rejected && topology(state,chain)==original && queue.size()==1 &&
            queue.next_batch()->angle==at(0),
            "aligned endpoint loss with a tied neighboring vertex was partially handled or consumed");
}

} // namespace

int main() {
    std::string context;
    try {
        for (bool entry:{false,true}) for (bool hole:{false,true}) for (bool down:{false,true})
            for (bool right:{false,true}) for (bool rotated:{false,true}) for (int exponent:{-20,0,20}) {
                std::ostringstream label;
                label<<"entry="<<entry<<", hole="<<hole<<", down="<<down<<", right="<<right
                     <<", rotated="<<rotated<<", scale="<<exponent;
                context=label.str();
                transformed_transition(entry,hole,down,right,rotated,exponent);
            }
        context="irrational entry"; irrational_entry();
        context="invalid witness retries"; invalid_witnesses_remain_retryable();
        context="hidden left-foot witness"; hidden_secondary_witness(false);
        context="hidden down-foot witness"; hidden_secondary_witness(true);
        context="simultaneous support alignment"; simultaneous_support_alignment_is_explicit();
    } catch (const std::exception& error) {
        std::cerr<<"endpoint vertex events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    return 0;
}
