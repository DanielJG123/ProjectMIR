#include "../src/ray_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Full snapshots bypass the planner; shared frontier builder.
#include "../src/internal.hpp" // Fixture topology validation only.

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
EventAngle before_zero() { return EventAngle::at(-1,3,AlgebraicRoot::rational(1000)); }
std::vector<StepTopology> oracle(const Polygon& p,VertexRef source,bool right,const EventAngle& angle) {
    return step_topology(exact_staircase(p,source,(angle.quadrant()+(right ? 1u : 0u))%4,
                                       angle.coordinate().rational_value()));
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
std::vector<InstanceId> ids(const MovingStaircaseState& state,ChainKey chain) {
    std::vector<InstanceId> result;
    std::optional<InstanceId> id=state.front(chain);
    while (id) { result.push_back(*id); id=state.successor(*id); }
    return result;
}
Polygon fixture(bool long_chain,int slope) {
    const double y=long_chain ? 9 : 0;
    if (long_chain) return {{{-20,-20},{20,-21},{20,y-4},{0,y},{20,y+slope},
                            {20,15},{4,15},{0,10},{-4,15},{-24,15},{-22,8},{-12,6},{-23,4},
                            {-8,2},{-21,0},{-22,-2},{-5,-4},{-21,-6},{-22,-8},{-2,-10},{-21,-12}}, {}};
    return {{{-24,-20},{20,-21},{20,-4},{0,0},{20,static_cast<double>(slope)},
             {20,15},{4,15},{0,10},{-4,15},{-20,15}}, {}};
}
void reflect(Polygon& polygon) {
    auto change=[](auto& ring) {
        for (auto& p:ring) std::swap(p.x,p.y);
        std::reverse(ring.begin(),ring.end());
    };
    change(polygon.outer);
    for (auto& ring:polygon.holes) change(ring);
}

void verify_whole_range(bool long_chain,bool left,int slope,bool right,bool rotated,bool hole=false) {
    auto polygon=fixture(long_chain,slope);
    if (hole) polygon.holes.push_back({{-11,9},{-10,11},{-8,11},{-9,9}});
    if (left) reflect(polygon);
    auto transform=[&](auto& ring) { for (auto& p:ring) {
        if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
        if (right) p={-p.y,p.x};
        const int exponent=right ? -3 : 4;
        p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
    }};
    transform(polygon.outer);
    for (auto& ring:polygon.holes) transform(ring);
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto n=polygon.outer.size();
    const VertexRef source{0,left ? n-1-7 : 7},q{0,left ? n-1-3 : 3};
    const ChainKey chain{source,right};
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1000) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1000) : at(ExactRational(1)/1000);
    const auto initial=oracle(polygon,source,right,before),expected=oracle(polygon,source,right,after);
    if (hole) {
        const auto local=right ? event.shifted_quarters(1) : event;
        const auto foot=left ? RayFootKind::down : RayFootKind::left;
        const auto a=source_ray_side(polygon,source,local,foot,false);
        const auto b=source_ray_side(polygon,source,local,foot,true);
        require(a==b && a.active && a.edge==EdgeRef{1,left ? 0u : 2u},
                "hole fixture must use the same hole edge as the opposite first exit on both sides");
    }
    const bool tip=slope<=0;
    const auto bridge=long_chain ? std::optional<EdgeRef>{{0,left ? 10u : 9u}} : std::nullopt;
    const std::vector<StepTopology> short_topology=tip ?
        (left ? std::vector<StepTopology>{{Endpoint::left(),Endpoint::at_vertex(q),EdgeRef{0,long_chain ? 16u : 5u}},
                                         {Endpoint::at_vertex(q),Endpoint::down(),bridge}} :
                std::vector<StepTopology>{{Endpoint::left(),Endpoint::at_vertex(q),bridge},
                                         {Endpoint::at_vertex(q),Endpoint::down(),EdgeRef{0,3}}}) :
        std::vector<StepTopology>{{Endpoint::left(),Endpoint::down(),bridge}};
    require((left ? initial : expected)==short_topology,
            "whole-range ray transition has the wrong explicit one/two-step topology or support");
    const auto& expanded=left ? expected : initial;
    if (!long_chain) {
        require(expanded==std::vector<StepTopology>{{Endpoint::left(),Endpoint::down(),EdgeRef{0,left ? 8u : 0u}}},
                "ten-vertex whole-range fixture lost its single boundary-supported two-foot step");
    } else {
        const std::vector<VertexRef> tips=left ? std::vector<VertexRef>{{0,1},{0,4},{0,7},{0,9},{0,10}} :
                                                std::vector<VertexRef>{{0,10},{0,11},{0,13},{0,16},{0,19}};
        require(expanded.size()==6,"whole-range shift must expose/retire six steps in the long-chain fixture");
        for (std::size_t i=0;i<tips.size();++i)
            require(expanded[i].last==Endpoint::at_vertex(tips[i]),"whole-range expansion/contraction has incorrect extremal tips");
        require((left ? expanded.back() : expanded.front()).oblique==EdgeRef{0,left ? 10u : 9u},
                "whole-range bridge must retain the oblique crossing the old first step");
    }
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before);
    const auto outgoing=ids(state,chain);
    const auto fresh=state.next_generation();
    const SourceRayIndex rays(polygon,source,left ? RayFootKind::left : RayFootKind::down);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::ray,chain,outgoing});
    const auto plan=left ? plan_left_ray_shift(polygon,state,rays,{chain,event,q},fresh) :
                           plan_down_ray_shift(polygon,state,rays,{chain,event,q},fresh);
    require(state.position()==before && state.next_generation()==fresh && topology(state,chain)==initial &&
            queue.size()==1 && queue.contains(1),"whole-range planning mutated its pending state");
    require(plan.rewrite.kind==TransitionKind::ray && plan.rewrite.outgoing==outgoing &&
            plan.rewrite.incoming.size()==expected.size(),"two-foot planner did not replace exactly the whole affected chain");
    for (std::size_t i=0;i<expected.size();++i) {
        const auto& actual=plan.rewrite.incoming[i];
        require(actual.id==fresh+i && StepTopology{actual.first,actual.last,actual.oblique}==expected[i],
                "two-foot replacement differs from full main-source geometry");
    }
    require(plan.work.steps_collected==outgoing.size() && plan.work.helper_builds==(left ? 1u : 0u) &&
            plan.work.opposite_ray_edges_tested==2*(n+(hole ? 4 : 0)),
            "two-foot planner failed its changed-range/helper/opposite-ray certification work contract");
    const auto update=queue.apply(event,{plan.rewrite});
    require(update.work.old_steps_visited==initial.size() && update.work.new_steps_validated==expected.size() &&
            queue.empty() && topology(state,chain)==expected,
            "whole-chain ray transaction failed to retire its dependencies or install the exact after topology");
}

void opposite_foot_on_hole() {
    for (bool left:{false,true}) for (int slope:{4,-2,0})
        for (bool right:{false,true}) for (bool rotated:{false,true})
            verify_whole_range(false,left,slope,right,rotated,true);
}

void all_whole_range_branches() {
    for (bool long_chain:{false,true}) for (bool left:{false,true}) for (int slope:{4,-2,0})
        for (bool right:{false,true}) for (bool rotated:{false,true}) {
            try { verify_whole_range(long_chain,left,slope,right,rotated); }
            catch (const std::exception& error) {
                throw std::runtime_error("long="+std::to_string(long_chain)+", left="+std::to_string(left)+
                    ", slope="+std::to_string(slope)+", right="+std::to_string(right)+
                    ", rotate="+std::to_string(rotated)+": "+error.what());
            }
        }
}

void simultaneous_opposite_ray_change_is_retryable(bool left) {
    // Two different notches are met simultaneously: down witness (0,0)
    // and left witness (-15,10). Both rays stay active but change support.
    // Reflection exchanges roles AND reverses angular time.
    Polygon polygon{{{-24,-20},{20,-21},{20,-4},{0,0},{20,4},{20,15},
                      {4,15},{0,10},{-8,15},{-15,10},{-20,15}}, {}};
    if (left) reflect(polygon);
    (void)projectmir::detail::normalized_polygon(polygon);
    const VertexRef source{0,left ? 3u : 7u},q{0,left ? 7u : 3u};
    const ChainKey chain{source,false};
    const auto opposite=left ? RayFootKind::down : RayFootKind::left;
    const auto other_before=source_ray_side(polygon,source,at(0),opposite,false);
    const auto other_after=source_ray_side(polygon,source,at(0),opposite,true);
    require(other_before.active && other_after.active && other_before.edge!=other_after.edge,
            "mixed-ray fixture must change the opposite ray's first-exit edge");
    const SourceRayIndex rays(polygon,source,left ? RayFootKind::left : RayFootKind::down);
    const auto moment=rays.at_angle(at(0));
    require(moment && moment->before.active && moment->after.active && moment->vertices==std::vector<VertexRef>{q},
            "mixed-ray fixture needs one visible primary witness and positive rays");
    const auto initial=oracle(polygon,source,false,before_zero());
    require(initial.size()==1 && initial.front().first==Endpoint::left() &&
            initial.front().last==Endpoint::down(),"mixed-ray fixture must span both feet");
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(initial,next)}},before_zero());
    const auto outgoing=ids(state,chain);
    const auto fresh=state.next_generation();
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::ray,chain,outgoing});
    bool rejected=false;
    try {
        if (left) (void)plan_left_ray_shift(polygon,state,rays,{chain,at(0),q},fresh);
        else (void)plan_down_ray_shift(polygon,state,rays,{chain,at(0),q},fresh);
    }
    catch (const UnresolvedStepEvent& error) {
        rejected=std::string(error.what()).find("opposite-ray change")!=std::string::npos;
    }
    require(rejected,"two-foot planner did not explicitly reject simultaneous opposite-ray change");
    require(state.position()==before_zero() && state.next_generation()==fresh && ids(state,chain)==outgoing &&
            topology(state,chain)==initial && queue.size()==1 && queue.contains(1),
            "opposite-ray rejection altered the before-state or pending certificate");
}
} // namespace

int main() {
    std::string context;
    try {
        context="all whole-range branches"; all_whole_range_branches();
        context="opposite foot on a hole"; opposite_foot_on_hole();
        context="simultaneous opposite-ray change";
        for (bool left:{false,true}) simultaneous_opposite_ray_change_is_retryable(left);
    } catch (const std::exception& error) {
        std::cerr<<"two-foot ray events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"whole-range two-foot ray shift tests passed\n";
}
