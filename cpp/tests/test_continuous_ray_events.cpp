#include "../src/ray_step_events.hpp"
#include "../src/exact_staircase.hpp" // Test-only full snapshots.
#include "../src/internal.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace projectmir::detail::events;
namespace event_geometry = projectmir::detail::event_geometry;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
using projectmir::paper::EdgeRef;
void require(bool condition,const char* message) { if (!condition) throw std::runtime_error(message); }
EventAngle at(ExactRational t) { return EventAngle::at(0,0,AlgebraicRoot::rational(std::move(t))); }
EventAngle before_zero() { return EventAngle::at(-1,3,AlgebraicRoot::rational(1024)); }
std::vector<StepTopology> snapshot(const Polygon& p,VertexRef u,bool right,const EventAngle& global) {
    const auto local=right ? global.shifted_quarters(1) : global;
    return step_topology(exact_staircase(p,u,local.quadrant(),local.coordinate().rational_value()));
}
std::vector<StepTopology> topology(const MovingStaircaseState& state,ChainKey chain) {
    std::vector<StepTopology> result;
    for (std::optional<InstanceId> id=state.front(chain);id;id=state.successor(*id)) {
        const auto& s=state.step(*id); result.push_back({s.first,s.last,s.oblique});
    }
    return result;
}
struct Fixture { Polygon polygon; VertexRef source,witness; EdgeRef before,after; };
Fixture fixture(bool tip,bool oblique,bool two_feet) {
    // q=(0,8), u=(8,8). Both limiting LEFT feet equal q at zero;
    // ownership changes from (p,q) to (q,r). p.x controls a departing tip,
    // r.x controls the surviving oblique. No numerical angle was fitted.
    if (two_feet)
        return {{{{oblique ? 12.0 : -2.0,oblique ? -4.0 : 0.0},{14,oblique ? 0.0 : 2.0},
                   {14,14},{8,8},{tip ? -2.0 : 2.0,12},{0,8}},{}},
                {0,3},{0,5},{0,4},{0,5}};
    return {{{{oblique ? 2.0 : -2.0,0},{5,2},{10,0},{11,13},{8,8},
               {tip ? -2.0 : 2.0,12},{0,8}},{}},{0,4},{0,6},{0,5},{0,6}};
}
void reflect(Fixture& f) {
    // Swap axes and reverse time: left-tip loss becomes down-tip entry.
    const auto n=f.polygon.outer.size();
    f.source.vertex=n-1-f.source.vertex; f.witness.vertex=n-1-f.witness.vertex;
    const auto old=f.before;
    f.before={0,(2*n-2-f.after.edge)%n}; f.after={0,(2*n-2-old.edge)%n};
    for (auto& p:f.polygon.outer) std::swap(p.x,p.y);
    std::reverse(f.polygon.outer.begin(),f.polygon.outer.end());
}
void transition(bool down,bool tip,bool oblique,bool two_feet,bool right,bool rotated,int exponent) {
    auto f=fixture(tip,oblique,two_feet);
    // These transitions occur under the manuscript's no-three-collinear
    // assumption; they are not merely optional degenerate-input extensions.
    for (std::size_t i=0;i<f.polygon.outer.size();++i)
        for (std::size_t j=i+1;j<f.polygon.outer.size();++j)
            for (std::size_t k=j+1;k<f.polygon.outer.size();++k) {
                const auto a=event_geometry::exact(f.polygon.outer[i]);
                const auto b=event_geometry::exact(f.polygon.outer[j]);
                const auto c=event_geometry::exact(f.polygon.outer[k]);
                require(event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,a))!=0,
                        "continuous-ray family accidentally relies on three collinear vertices");
            }
    if (down) reflect(f);
    for (auto& p:f.polygon.outer) {
        const auto original=p;
        if (rotated) p={3*original.x-4*original.y,4*original.x+3*original.y};
        if (right) p={-p.y,p.x};
        p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
    }
    (void)projectmir::detail::normalized_polygon(f.polygon);
    const auto event=rotated ? at(ExactRational(4)/3) : at(0);
    const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
    const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
    const ChainKey chain{f.source,right};
    const auto foot=down ? RayFootKind::down : RayFootKind::left;
    const SourceRayIndex rays(f.polygon,f.source,foot);
    const auto moment=rays.at_angle(event,right);
    require(moment && moment->before.active && moment->after.active &&
            moment->before.edge==f.before && moment->after.edge==f.after &&
            moment->vertices==std::vector<VertexRef>{f.witness},"continuous fixture has wrong ray owners/witnesses");
    const auto expected_before=snapshot(f.polygon,f.source,right,before);
    const auto expected_after=snapshot(f.polygon,f.source,right,after);
    const auto expected_delta=tip ? (down ? 1 : -1) : 0;
    require(static_cast<int>(expected_after.size())-static_cast<int>(expected_before.size())==expected_delta,
            "continuous fixture has wrong tip-count change");
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(expected_before,next)}},before);
    const auto generation=state.next_generation();
    const auto owner=down ? state.back(chain) : state.front(chain);
    const auto survivor=two_feet ? std::optional<InstanceId>{} :
        std::optional<InstanceId>{down ? state.front(chain) : state.back(chain)};
    const auto* survivor_address=survivor ? &state.step(*survivor) : nullptr;
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{owner}});
    if (survivor) queue.schedule({2,after,CertificateKind::step,chain,{*survivor}});
    const auto plan=down ? plan_down_ray_shift(f.polygon,state,rays,{chain,event,f.witness},generation) :
                           plan_left_ray_shift(f.polygon,state,rays,{chain,event,f.witness},generation);
    require(plan.rewrite.outgoing.size()==(!down && tip ? 2u : 1u) &&
            plan.rewrite.incoming.size()==(down && tip ? 2u : 1u),"continuous ray event has wrong local rewrite size");
    const auto expected_support=oblique ? std::optional<EdgeRef>{down ? f.before : f.after} : std::nullopt;
    require(plan.rewrite.incoming.front().oblique==expected_support,
            "continuous handoff lost the inherited finite oblique or invented one");
    if (down && tip) require(plan.rewrite.incoming.back().first==Endpoint::at_vertex(f.witness) &&
                            plan.rewrite.incoming.back().last==Endpoint::down() &&
                            plan.rewrite.incoming.back().oblique==f.after,
                            "continuous down handoff did not attach the tip to its outgoing edge");
    require(plan.work.helper_builds==0 && plan.work.order_nodes_visited==0 &&
            plan.work.steps_collected==plan.rewrite.outgoing.size(),"continuous ray event built a helper or searched the chain");
    require(topology(state,chain)==expected_before && state.next_generation()==generation,
            "planning a continuous ray event changed live state");
    for (std::size_t i=0;i<plan.rewrite.incoming.size();++i)
        require(plan.rewrite.incoming[i].id==generation+i,"continuous ray event reused step generations");
    const auto changed=queue.apply(event,{plan.rewrite});
    require(changed.work.old_steps_visited==plan.rewrite.outgoing.size() &&
            changed.work.new_steps_validated==plan.rewrite.incoming.size() &&
            topology(state,chain)==expected_after,"continuous local update differs from full after geometry");
    if (survivor) require(&state.step(*survivor)==survivor_address && queue.contains(2) && queue.size()==1,
                         "continuous event rebuilt an unaffected step or invalidated its certificate");
    else require(queue.empty(),"continuous two-foot event left an obsolete certificate");
}
void retry_and_mixed_contacts() {
    auto f=fixture(true,true,false);
    const ChainKey chain{f.source,false};
    const SourceRayIndex rays(f.polygon,f.source,RayFootKind::left);
    const auto before=before_zero(),event=at(0);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(snapshot(f.polygon,f.source,false,before),next)}},before);
    const auto original=topology(state,chain);
    const auto generation=state.next_generation();
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{state.front(chain)}});
    bool rejected=false;
    try { (void)plan_left_ray_shift(f.polygon,state,rays,{chain,event,{0,0}},generation); }
    catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && topology(state,chain)==original && state.next_generation()==generation &&
            queue.size()==1 && queue.next_angle()==event,"invalid handoff witness consumed pending state");
    queue.apply(event,{plan_left_ray_shift(f.polygon,state,rays,{chain,event,f.witness},generation).rewrite});
    require(topology(state,chain)==snapshot(f.polygon,f.source,false,at(ExactRational(1)/1024)),
            "valid handoff could not be retried");

    // A point on the opposite half-ray is not a same-ray witness.
    f=fixture(false,false,false);
    f.polygon.outer.insert(f.polygon.outer.begin()+4,{10,8});
    // The added point is on the opposite half-ray: it must not create a tie.
    f.source.vertex=5; f.witness.vertex=7;
    const SourceRayIndex opposite(f.polygon,f.source,RayFootKind::left);
    require(opposite.at_angle(event)->vertices==std::vector<VertexRef>{f.witness},
            "opposite half-ray contact was treated as a same-ray witness");

    f=fixture(false,false,false);
    f.polygon.holes={{{4,8},{3,9},{5,9}}};
    (void)projectmir::detail::normalized_polygon(f.polygon);
    const SourceRayIndex tied(f.polygon,f.source,RayFootKind::left);
    require(tied.at_angle(event)->vertices.size()==2,"mixed fixture lacks its tangent-hole/ray contact");
    const ChainKey mixed_chain{f.source,false};
    next=1;
    MovingStaircaseState mixed({{mixed_chain,instantiate_steps(snapshot(f.polygon,f.source,false,before),next)}},before);
    const auto mixed_before=topology(mixed,mixed_chain);
    rejected=false;
    try { (void)plan_left_ray_shift(f.polygon,mixed,tied,{mixed_chain,event,f.witness},mixed.next_generation()); }
    catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && topology(mixed,mixed_chain)==mixed_before,
            "one continuous witness silently consumed a simultaneous hole contact");
}
}
int main() {
    std::string context;
    try {
        for (bool down:{false,true}) for (bool tip:{false,true}) for (bool oblique:{false,true})
            for (bool two_feet:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true})
                for (int exponent:{-12,0,12}) {
                    context="down="+std::to_string(down)+" tip="+std::to_string(tip)+
                        " oblique="+std::to_string(oblique)+" two_feet="+std::to_string(two_feet)+
                        " right="+std::to_string(right)+" rotated="+std::to_string(rotated);
                    transition(down,tip,oblique,two_feet,right,rotated,exponent);
                }
        context="retry and contacts"; retry_and_mixed_contacts();
    } catch (const std::exception& e) {
        std::cerr<<"continuous ray events ("<<context<<"): "<<e.what()<<'\n'; return 1;
    }
}
