#include "../src/interior_step_events.hpp"
#include "../src/exact_topology_sweep.hpp" // Test oracle only; never used by the planner.
#include "../src/internal.hpp" // Validate fixture topology; never used by the local planner.

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
using projectmir::paper::EdgeRef;
void require(bool condition,const char* message) { if (!condition) throw std::runtime_error(message); }
EventAngle at(ExactRational t) { return EventAngle::at(0,0,AlgebraicRoot::rational(t)); }
EventAngle before_zero() { return EventAngle::at(-1,3,AlgebraicRoot::rational(1024)); }
std::vector<StepTopology> oracle(const Polygon& polygon,VertexRef source,bool right,const EventAngle& angle) {
    return step_topology(exact_staircase(polygon,source,(angle.quadrant()+(right ? 1u : 0u))%4,
                                        angle.coordinate().rational_value()));
}
InstanceId find_step(const MovingStaircaseState& state,ChainKey chain,VertexRef a,VertexRef b) {
    std::optional<InstanceId> id=state.front(chain);
    while (id) {
        const auto& step=state.step(*id);
        if (step.first==Endpoint::at_vertex(a) && step.last==Endpoint::at_vertex(b)) return *id;
        id=state.successor(*id);
    }
    std::ostringstream description;
    description<<"missing before step ("<<a.ring<<':'<<a.vertex<<","<<b.ring<<':'<<b.vertex
               <<") for source "<<chain.source.ring<<':'<<chain.source.vertex<<" right="<<chain.right<<"; chain:";
    id=state.front(chain);
    while (id) {
        const auto& item=state.step(*id);
        description<<" ["<<static_cast<int>(item.first.kind)<<':'<<item.first.vertex.ring<<':'<<item.first.vertex.vertex
                   <<" -> "<<static_cast<int>(item.last.kind)<<':'<<item.last.vertex.ring<<':'<<item.last.vertex.vertex<<']';
        id=state.successor(*id);
    }
    throw std::runtime_error(description.str());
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

void merge_fixture(bool right,bool transformed,bool collapsing) {
    Polygon polygon{{{-10,-10},{1,0},{10,-10},{3,2},{10,10},
                      {2,4},{-10,10},{-3,3},{-10,0},{-3,1}}, {}};
    if (collapsing) polygon.outer[8]={-10,2};
    for (auto& point:polygon.outer) {
        const auto original=point;
        if (transformed) point={3*original.x-4*original.y,4*original.x+3*original.y};
        if (right) point={-point.y,point.x};
    }
    const VertexRef source{0,5},a{0,7},b{0,9},c{0,1};
    const ChainKey chain{source,right};
    const auto event=transformed ? at(ExactRational(4)/3) : at(0);
    const auto before=transformed ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
    const auto after=transformed ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,right,before),next)}},before);
    const auto step=find_step(state,chain,a,b);
    const auto lower=find_step(state,chain,b,c);
    require(state.step(step).oblique==(collapsing ? std::optional<EdgeRef>(EdgeRef{0,8}) : std::nullopt),
            "merge fixture has the wrong initial oblique");
    const auto survivor=state.front(chain);
    const auto* address=&state.step(survivor);
    LiveCertificateQueue queue(state);
    queue.schedule({1,event,CertificateKind::step,chain,{step,lower}});
    const auto pending=queue.next_batch();
    require(pending && pending->angle==event,"merge was not the next scheduled event");
    const auto plan=plan_interior_step_event(polygon,state,
        {chain,step,event,InteriorEventKind::merge,{},{}},state.next_generation());
    require(plan.incoming.size()==1 && plan.incoming[0].first==Endpoint::at_vertex(a) &&
            plan.incoming[0].last==Endpoint::at_vertex(c),"merge did not retain the correct extremal endpoints");
    const auto changed=queue.apply(event,{plan});
    require(changed.work.old_steps_visited==2 && changed.work.new_steps_validated==1,
            "merge visited more than its two outgoing/one incoming steps");
    require(queue.empty() && &state.step(survivor)==address,"merge touched unaffected state or kept dead event");
    require(topology(state,chain)==oracle(polygon,source,right,after),"local merge differs from exact after geometry");
}

void split_inherits_oblique() {
    const Polygon polygon{{{-10,-10},{2,1},{10,-10},{10,10},{4,5},
                            {-10,10},{-3,3},{-10,2},{0,1},{-10,0}}, {}};
    const VertexRef source{0,4},a{0,6},b{0,1},v{0,8};
    const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    const auto step=find_step(state,chain,a,b);
    require(state.step(step).oblique==EdgeRef{0,7},"split fixture lost its old oblique");
    const auto plan=plan_interior_step_event(polygon,state,
        {chain,step,at(0),InteriorEventKind::split,v,{}},state.next_generation());
    require(plan.incoming.size()==2 && plan.incoming[0].last==Endpoint::at_vertex(v) &&
            plan.incoming[0].oblique==EdgeRef{0,7} && !plan.incoming[1].oblique,
            "split failed to retain the oblique on its upper child");
    const auto changed=state.apply(at(0),{plan});
    require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==2,
            "split was not a local edit");
    require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1024)),
            "local split differs from exact after geometry");
}

void oblique_creation_and_removal() {
    const Polygon polygon{{{2,-2},{20,-20},{20,20},{3,8},{-10,20},{-2,2},{-4,-1},{0,-3}}, {}};
    const VertexRef source{0,3},a{0,5},b{0,0};
    const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    auto step=find_step(state,chain,a,b);
    require(!state.step(step).oblique,"oblique fixture did not start with type A step");
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    const auto create=plan_interior_step_event(polygon,state,
        {chain,step,at(0),InteriorEventKind::oblique_appears,{},EdgeRef{0,6}},state.next_generation());
    queue.apply(at(0),{create});
    step=create.incoming.front().id;
    require(state.step(step).oblique==EdgeRef{0,6},"hinge event failed to create oblique");
    require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1024)),
            "local oblique creation differs from exact after geometry");
    // The independent support equation is -8*t+24*t^2. The second root
    // removes the very same oblique; no snapshot is used to change the state.
    const auto removal=at(ExactRational(1)/3);
    queue.schedule({2,removal,CertificateKind::step,chain,{step}});
    const auto erase=plan_interior_step_event(polygon,state,
        {chain,step,removal,InteriorEventKind::oblique_disappears,{},EdgeRef{0,6}},state.next_generation());
    const auto changed=queue.apply(removal,{erase});
    require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==1 && queue.empty(),
            "oblique removal was not local or retained its certificate");
    require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/3+ExactRational(1)/1024)),
            "local oblique removal differs from exact after geometry");
}

void unresolved_compound_is_explicit() {
    // Of three aligned extremal vertices, the lower two disappear together.
    // The isolated API must not guess an order or consume the pending event.
    const Polygon polygon{{{-10,-10},{1,0},{10,-10},{10,10},{2,7},
                            {-10,10},{-3,5},{-10,4},{-3,3},{-10,2},{-3,1}}, {}};
    const VertexRef source{0,4}; const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    const auto step=find_step(state,chain,{0,6},{0,8});
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    bool rejected=false;
    try {
        (void)plan_interior_step_event(polygon,state,
            {chain,step,at(0),InteriorEventKind::merge,{},{}},state.next_generation());
    } catch (const UnresolvedStepEvent&) { rejected=true; }
    require(rejected && original==topology(state,chain),"compound merge was silently accepted or mutated state");
    require(queue.size()==1 && queue.next_batch()->angle==at(0),
            "unsupported geometry consumed its retryable pending event");
}

Polygon aligned_run_polygon(std::size_t vertices) {
    const auto height=2.0*vertices-1;
    Polygon polygon{{{-10,-10},{1,0},{10,-10},{10,height+5},{2,height+2},{-10,height+5}}, {}};
    for (std::size_t i=0;i<vertices;++i) {
        polygon.outer.push_back({-3,height-2*i});
        if (i+1<vertices) polygon.outer.push_back({-10,height-2*i-1});
    }
    return polygon;
}

bool same_rewrites(const std::vector<ChainRewrite>& a,const std::vector<ChainRewrite>& b) {
    if (a.size()!=b.size()) return false;
    for (std::size_t i=0;i<a.size();++i) {
        if (a[i].chain<b[i].chain || b[i].chain<a[i].chain || a[i].kind!=b[i].kind ||
            a[i].outgoing!=b[i].outgoing || a[i].incoming.size()!=b[i].incoming.size()) return false;
        for (std::size_t j=0;j<a[i].incoming.size();++j) {
            const auto& x=a[i].incoming[j]; const auto& y=b[i].incoming[j];
            if (x.id!=y.id || x.first!=y.first || x.last!=y.last || x.oblique!=y.oblique) return false;
        }
    }
    return true;
}

void compound_merge_runs() {
    for (std::size_t count:{2u,3u,8u}) for (bool right:{false,true}) for (bool rotated:{false,true})
      for (int scale:{-20,0,20}) {
        auto polygon=aligned_run_polygon(count);
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            if (right) p={-p.y,p.x};
            p={std::ldexp(p.x,scale)+1048576,std::ldexp(p.y,scale)-262144};
        }
        (void)projectmir::detail::normalized_polygon(polygon);
        const VertexRef source{0,4}; const ChainKey chain{source,right};
        const auto angle=rotated ? at(ExactRational(4)/3) : at(0);
        const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
        const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,right,before),next)}},before);
        const auto original=topology(state,chain);
        const auto survivor=state.front(chain); const auto* address=&state.step(survivor);
        std::vector<InteriorStepEvent> witnesses;
        for (std::size_t i=0;i+1<count;++i) witnesses.push_back({chain,
            find_step(state,chain,{0,6+2*i},{0,8+2*i}),angle,InteriorEventKind::merge,{},{}});
        // The bottom witness alone must discover the same maximal run as
        // all witnesses in any order, without mutating the before-frontier.
        const auto last_only=plan_interior_merge_batch(polygon,state,{witnesses.back()},next);
        const auto plan=plan_interior_merge_batch(polygon,state,witnesses,next);
        std::reverse(witnesses.begin(),witnesses.end());
        const auto reverse=plan_interior_merge_batch(polygon,state,witnesses,next);
        const auto repeated=witnesses;
        witnesses.insert(witnesses.end(),repeated.begin(),repeated.end());
        const auto duplicates=plan_interior_merge_batch(polygon,state,witnesses,next);
        require(same_rewrites(plan.rewrites,last_only.rewrites) && same_rewrites(plan.rewrites,reverse.rewrites) &&
                same_rewrites(plan.rewrites,duplicates.rewrites),"compound merge depends on witness order or multiplicity");
        require(original==topology(state,chain) && state.position()==before,"merge planner mutated before-state");
        require(plan.rewrites.size()==1 && plan.rewrites.front().outgoing.size()==count,
                "aligned run was not collected as one maximal rewrite");
        const auto& incoming=plan.rewrites.front().incoming.front();
        require(incoming.first==Endpoint::at_vertex({0,6}) && incoming.last==Endpoint::at_vertex({0,1}) &&
                !incoming.oblique,"compound merge disagrees with hand-derived final step");
        require(duplicates.work.runs==1 && duplicates.work.steps_collected==count &&
                duplicates.work.support_tests<=10*count && duplicates.work.neighbor_queries<=2*count+1,
                "duplicate witnesses retraversed/reclassified the merge run");
        LiveCertificateQueue queue(state);
        CertificateId certificate=1;
        for (const auto& witness:repeated)
            queue.schedule({certificate++,angle,CertificateKind::step,chain,{witness.step}});
        const auto changed=queue.apply(plan.angle,plan.rewrites);
        require(changed.work.old_steps_visited==count && changed.work.new_steps_validated==1,
                "compound merge touched steps outside its run");
        require(queue.empty() && &state.step(survivor)==address,"compound merge lost stable state or left dead certificates");
        require(topology(state,chain)==oracle(polygon,source,right,after),
                "compound merge differs from independent exact after geometry");
    }
}

void double_chain_merge_batch_and_rejections() {
    // Independent vertical alignments in the left chart and in the chart
    // rotated by pi/2, at the SAME global event. Source 11 is a reflex notch.
    const Polygon polygon{{{-10,-10},{1,0},{3,-10},{4,-3},{5,-10},{6,-3},
        {7,-10},{8,-3},{20,-10},{10,1},{20,10},{2,7},{-10,10},
        {-3,5},{-10,4},{-3,3},{-10,2},{-3,1}}, {}};
    (void)projectmir::detail::normalized_polygon(polygon);
    const VertexRef source{0,11}; const ChainKey left{source,false},right{source,true};
    InstanceId next=1;
    std::map<ChainKey,std::vector<StepSpec>> initial;
    initial[left]=instantiate_steps(oracle(polygon,source,false,before_zero()),next);
    initial[right]=instantiate_steps(oracle(polygon,source,true,before_zero()),next);
    MovingStaircaseState state(initial,before_zero());
    const auto l=find_step(state,left,{0,15},{0,17}),r=find_step(state,right,{0,5},{0,7});
    const std::vector<InteriorStepEvent> witnesses{{left,l,at(0),InteriorEventKind::merge,{},{}},
                                                 {right,r,at(0),InteriorEventKind::merge,{},{}}};
    const auto plan=plan_interior_merge_batch(polygon,state,witnesses,next);
    const auto reversed=plan_interior_merge_batch(polygon,state,{witnesses[1],witnesses[0]},next);
    require(plan.rewrites.size()==2 && same_rewrites(plan.rewrites,reversed.rewrites),
            "double-chain plan depends on certificate arrival order");
    const auto old_left=topology(state,left),old_right=topology(state,right);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,left,{l}});
    queue.schedule({2,at(0),CertificateKind::step,right,{r}});
    for (unsigned failure=0;failure<6;++failure) {
        auto bad=witnesses;
        auto generation=next;
        if (failure==0) bad[1].angle=at(ExactRational(1)/ExactRational(ExactInteger(1)<<512));
        if (failure==1) bad[1].kind=InteriorEventKind::split;
        if (failure==2) bad[1].chain=left;
        if (failure==3) bad[1].step=next; // Nonexistent generation.
        if (failure==4) bad[1].step=state.back(right); // Endpoint/ray interaction.
        if (failure==5) generation=std::numeric_limits<InstanceId>::max(); // Two fresh IDs needed.
        bool rejected=false;
        try { (void)plan_interior_merge_batch(polygon,state,bad,generation); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected && topology(state,left)==old_left && topology(state,right)==old_right &&
                state.next_generation()==next && state.position()==before_zero() &&
                queue.size()==2 && queue.next_batch()->angle==at(0),
                "failed compound planning consumed an event or partially changed a chain");
    }
    const auto changed=queue.apply(plan.angle,plan.rewrites);
    require(changed.work.old_steps_visited==6 && changed.work.new_steps_validated==2 && queue.empty(),
            "double-chain merge did not commit exactly two local runs");
    for (const auto chain:{left,right})
        require(topology(state,chain)==oracle(polygon,source,chain.right,at(ExactRational(1)/1024)),
                "simultaneous double-chain merge differs from exact after geometry");
}

void long_merge_run_is_output_sensitive() {
    for (std::size_t count:{8u,128u,1024u}) {
        const auto polygon=aligned_run_polygon(count);
        const VertexRef source{0,4}; const ChainKey chain{source,false};
        const auto before=EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(16)*count*count));
        // Hand-derived before frontier: each inward tooth ends the previous
        // oblique, and all these obliques collapse at zero rotation. Checking
        // the small instance against static geometry audits the construction;
        // no quadratic/cubic snapshot is needed for the 1,024-step work test.
        std::vector<StepTopology> expected{{Endpoint::left(),Endpoint::at_vertex({0,6}),EdgeRef{0,5}}};
        for (std::size_t i=0;i+1<count;++i)
            expected.push_back({Endpoint::at_vertex({0,6+2*i}),Endpoint::at_vertex({0,8+2*i}),EdgeRef{0,7+2*i}});
        expected.push_back({Endpoint::at_vertex({0,4+2*count}),Endpoint::at_vertex({0,1}),{}});
        expected.push_back({Endpoint::at_vertex({0,1}),Endpoint::down(),EdgeRef{0,1}});
        if (count==8) require(expected==oracle(polygon,source,false,before),"long-run analytic before topology is wrong");
        InstanceId next=1;
        const auto initial=instantiate_steps(expected,next);
        MovingStaircaseState state({{chain,initial}},before);
        std::vector<InteriorStepEvent> witnesses;
        // Worst arrival order for a naive pairwise handler, with duplicates.
        for (std::size_t i=count-1;i>0;--i) for (unsigned duplicate=0;duplicate<3;++duplicate)
            witnesses.push_back({chain,initial[i].id,at(0),InteriorEventKind::merge,{},{}});
        const auto plan=plan_interior_merge_batch(polygon,state,witnesses,next);
        require(plan.work.witnesses_checked==witnesses.size() && plan.work.runs==1 &&
                plan.work.steps_collected==count && plan.work.neighbor_queries<=2*count+1 &&
                plan.work.support_tests<=10*count,"merge planning work grew faster than the affected run");
        state.apply(plan.angle,plan.rewrites);
        require(state.size(chain)==3 && !state.step(plan.rewrites.front().incoming.front().id).oblique,
                "long merge run did not leave the three hand-derived final steps");
        require(state.live(initial.front().id) && state.live(initial.back().id),"long merge changed endpoint steps");
    }
}

void adjacent_runs_and_hole_run() {
    const std::vector<Polygon> polygons{
        // Two disjoint rewrites share their surviving endpoint at vertex 10.
        {{{-10,-20},{3,-2},{10,-20},{10,10},{6,7},{-10,10},
           {-3,5},{-10,4},{-3,3},{-10,-1},{1,1},{-10,-2},{1,-1}},{}},
        // A clockwise hole supplies all three aligned extremal vertices;
        // the lower retained endpoint belongs to the outer boundary. Its
        // top edge is deliberately nonhorizontal: making vertex 7's y=6
        // induces an independent endpoint entry at the same angle, outside
        // this pure-merge contract (it requires the future endpoint planner).
        // The outer left edge is also nonvertical, so its foot-step oblique
        // does not collapse simultaneously with the hole's merge run.
        {{{-10,-10},{1,0},{10,-10},{10,10},{2,7},{-11,10}},
          {{{-6,6},{-3,5},{-6,4},{-3,3},{-6,2},{-3,1},{-7,0},{-7,6.5}}}}
    };
    for (std::size_t fixture=0;fixture<polygons.size();++fixture) {
        const auto& polygon=polygons[fixture];
        (void)projectmir::detail::normalized_polygon(polygon);
        const VertexRef source{0,4}; const ChainKey chain{source,false};
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
        std::vector<InteriorStepEvent> witnesses;
        if (fixture==0) {
            witnesses.push_back({chain,find_step(state,chain,{0,6},{0,8}),at(0),InteriorEventKind::merge,{},{}});
            witnesses.push_back({chain,find_step(state,chain,{0,10},{0,12}),at(0),InteriorEventKind::merge,{},{}});
        } else {
            witnesses.push_back({chain,find_step(state,chain,{1,1},{1,3}),at(0),InteriorEventKind::merge,{},{}});
            witnesses.push_back({chain,find_step(state,chain,{1,3},{1,5}),at(0),InteriorEventKind::merge,{},{}});
        }
        const auto plan=plan_interior_merge_batch(polygon,state,witnesses,next);
        std::reverse(witnesses.begin(),witnesses.end());
        require(same_rewrites(plan.rewrites,plan_interior_merge_batch(polygon,state,witnesses,next).rewrites),
                "adjacent/hole merge depends on witness order");
        require(plan.rewrites.size()==(fixture==0 ? 2u : 1u),"adjacent/hole merge has the wrong number of runs");
        state.apply(plan.angle,plan.rewrites);
        const auto actual=topology(state,chain);
        const auto expected=oracle(polygon,source,false,at(ExactRational(1)/1024));
        if (actual!=expected) {
            std::ostringstream message;
            message<<"adjacent/hole fixture "<<fixture<<" differs from exact after geometry";
            auto describe=[&](const auto& steps) {
                for (const auto& step:steps) {
                    message<<" ["<<static_cast<int>(step.first.kind)<<':'<<step.first.vertex.ring<<':'<<step.first.vertex.vertex
                           <<" -> "<<static_cast<int>(step.last.kind)<<':'<<step.last.vertex.ring<<':'<<step.last.vertex.vertex;
                    if (step.oblique) message<<" edge="<<step.oblique->ring<<':'<<step.oblique->edge;
                    message<<']';
                }
            };
            message<<"; planned:"; describe(actual); message<<"; expected:"; describe(expected);
            throw std::runtime_error(message.str());
        }
    }
}

Polygon reflected_polygon(Polygon polygon,bool diagonal=true) {
    auto reflect=[&](projectmir::Ring& ring) {
        for (auto& p:ring) {
            if (diagonal) std::swap(p.x,p.y);
            else p.x=-p.x;
        }
        std::reverse(ring.begin(),ring.end());
    };
    reflect(polygon.outer); for (auto& hole:polygon.holes) reflect(hole);
    return polygon;
}
VertexRef reflected_vertex(const Polygon& polygon,VertexRef ref) {
    const auto n=ref.ring==0 ? polygon.outer.size() : polygon.holes.at(ref.ring-1).size();
    return {ref.ring,n-1-ref.vertex};
}
EdgeRef reflected_edge(const Polygon& polygon,EdgeRef ref) {
    const auto n=ref.ring==0 ? polygon.outer.size() : polygon.holes.at(ref.ring-1).size();
    return {ref.ring,(2*n-2-ref.edge)%n};
}

void compound_split_runs() {
    // Axis reflection reverses chain order and time, turning the analytically
    // constructed vertical merges into horizontal simultaneous vertex entries.
    for (std::size_t count:{2u,3u,8u}) for (bool right:{false,true}) for (bool rotated:{false,true})
      for (int scale:{-20,0,20}) {
        auto polygon=reflected_polygon(aligned_run_polygon(count));
        const auto source=reflected_vertex(polygon,{0,4});
        const auto a=reflected_vertex(polygon,{0,1}),b=reflected_vertex(polygon,{0,6});
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            if (right) p={-p.y,p.x};
            p={std::ldexp(p.x,scale)+1048576,std::ldexp(p.y,scale)-262144};
        }
        (void)projectmir::detail::normalized_polygon(polygon);
        const ChainKey chain{source,right};
        const auto angle=rotated ? at(ExactRational(4)/3) : at(0);
        const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
        const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,right,before),next)}},before);
        const auto step=find_step(state,chain,a,b);
        const auto initial=topology(state,chain);
        const auto survivor=state.front(chain); const auto* address=&state.step(survivor);
        std::vector<InteriorStepEvent> witnesses;
        for (std::size_t i=1;i<count;++i) witnesses.push_back({chain,step,angle,InteriorEventKind::split,
                                                           reflected_vertex(polygon,{0,6+2*i}),{}});
        const auto plan=plan_interior_split_batch(polygon,state,witnesses,next);
        if (count==2) require(same_rewrites(plan.rewrites,{plan_interior_step_event(polygon,state,witnesses[0],next)}),
                              "split batch disagrees with isolated split kernel");
        std::reverse(witnesses.begin(),witnesses.end());
        const auto reverse=plan_interior_split_batch(polygon,state,witnesses,next);
        const auto copy=witnesses;
        witnesses.insert(witnesses.end(),copy.begin(),copy.end());
        const auto duplicates=plan_interior_split_batch(polygon,state,witnesses,next);
        require(same_rewrites(plan.rewrites,reverse.rewrites) && same_rewrites(plan.rewrites,duplicates.rewrites),
                "split batch depends on witness order/multiplicity");
        require(state.position()==before && topology(state,chain)==initial,"split planning mutated before-frontier");
        require(plan.rewrites.size()==1 && plan.rewrites[0].outgoing==std::vector<InstanceId>{step} &&
                plan.rewrites[0].incoming.size()==count,"split batch did not replace one step by the complete entry run");
        require(duplicates.work.steps_collected==1 && duplicates.work.vertices_checked==count-1 &&
                duplicates.work.new_steps==count && duplicates.work.support_tests<=7*count,
                "split batch reprocessed duplicate entries or did quadratic support work");
        LiveCertificateQueue queue(state);
        // One next-event slot for the old step; its geometry bundle contains
        // ALL simultaneous entries, not one competing queue slot per vertex.
        queue.schedule({1,angle,CertificateKind::step,chain,{step}});
        const auto changed=queue.apply(plan.angle,plan.rewrites);
        require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==count &&
                queue.empty() && &state.step(survivor)==address,"split batch was not a dependency-local update");
        require(topology(state,chain)==oracle(polygon,source,right,after),"split batch differs from exact after geometry");
    }
}

void double_chain_split_batch_and_rejections() {
    // Reflection in the vertical axis swaps the two directed chains and
    // reverses rotation, unlike the diagonal reflection of a single chain.
    const auto polygon=reflected_polygon({{{-10,-10},{1,0},{3,-10},{4,-3},{5,-10},{6,-3},
        {7,-10},{8,-3},{20,-10},{10,1},{20,10},{2,7},{-10,10},
        {-3,5},{-10,4},{-3,3},{-10,2},{-3,1}},{}},false);
    (void)projectmir::detail::normalized_polygon(polygon);
    auto ref=[&](std::size_t i) { return reflected_vertex(polygon,{0,i}); };
    const auto source=ref(11); const ChainKey left{source,false},right{source,true};
    InstanceId next=1;
    std::map<ChainKey,std::vector<StepSpec>> initial;
    initial[left]=instantiate_steps(oracle(polygon,source,false,before_zero()),next);
    initial[right]=instantiate_steps(oracle(polygon,source,true,before_zero()),next);
    MovingStaircaseState state(initial,before_zero());
    const auto l=find_step(state,left,ref(9),ref(3)),r=find_step(state,right,ref(1),ref(13));
    std::vector<InteriorStepEvent> witnesses{
        {left,l,at(0),InteriorEventKind::split,ref(5),{}},
        {right,r,at(0),InteriorEventKind::split,ref(15),{}},
        {left,l,at(0),InteriorEventKind::split,ref(7),{}},
        {right,r,at(0),InteriorEventKind::split,ref(17),{}}};
    const auto plan=plan_interior_split_batch(polygon,state,witnesses,next);
    const auto originals=witnesses;
    std::reverse(witnesses.begin(),witnesses.end());
    require(plan.rewrites.size()==2 && same_rewrites(plan.rewrites,plan_interior_split_batch(polygon,state,witnesses,next).rewrites),
            "double-chain split generations depend on witness order");
    const auto old_left=topology(state,left),old_right=topology(state,right);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,left,{l}});
    queue.schedule({2,at(0),CertificateKind::step,right,{r}});
    for (unsigned failure=0;failure<9;++failure) {
        auto bad=originals;
        auto generation=next;
        if (failure==0) bad.back().angle=at(ExactRational(1)/ExactRational(ExactInteger(1)<<512));
        if (failure==1) bad.back().kind=InteriorEventKind::merge;
        if (failure==2) bad.back().chain=left;
        if (failure==3) bad.back().step=next;
        if (failure==4) bad.back().step=state.back(right);
        if (failure==5) generation=std::numeric_limits<InstanceId>::max()-4; // Six incoming steps.
        if (failure==6) bad.back().vertex.reset();
        if (failure==7) bad.back().vertex=ref(13); // Already the lower endpoint.
        if (failure==8) bad.back().vertex=source; // Not a horizontal incidence.
        bool rejected=false;
        try { (void)plan_interior_split_batch(polygon,state,bad,generation); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected && topology(state,left)==old_left && topology(state,right)==old_right &&
                state.position()==before_zero() && state.next_generation()==next &&
                queue.size()==2 && queue.next_batch()->angle==at(0),"failed split batch changed state or consumed events");
    }
    const auto changed=queue.apply(plan.angle,plan.rewrites);
    require(changed.work.old_steps_visited==2 && changed.work.new_steps_validated==6 && queue.empty(),
            "double-chain split did not commit exactly its two affected steps");
    for (const auto chain:{left,right})
        require(topology(state,chain)==oracle(polygon,source,chain.right,at(ExactRational(1)/1024)),
                "double-chain split differs from exact after geometry");
}

void long_split_run_is_output_sensitive() {
    for (std::size_t count:{8u,128u,1024u}) {
        const auto polygon=reflected_polygon(aligned_run_polygon(count));
        auto ref=[&](std::size_t i) { return reflected_vertex(polygon,{0,i}); };
        auto edge=[&](std::size_t i) { return reflected_edge(polygon,{0,i}); };
        const auto source=ref(4); const ChainKey chain{source,false};
        const auto before=EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(16)*count*count));
        const std::vector<StepTopology> initial{{Endpoint::left(),Endpoint::at_vertex(ref(1)),edge(1)},
            {Endpoint::at_vertex(ref(1)),Endpoint::at_vertex(ref(6)),{}},
            {Endpoint::at_vertex(ref(6)),Endpoint::down(),edge(5)}};
        if (count==8) require(initial==oracle(polygon,source,false,before),"analytic split before-frontier is wrong");
        InstanceId next=1;
        const auto steps=instantiate_steps(initial,next);
        MovingStaircaseState state({{chain,steps}},before);
        std::vector<InteriorStepEvent> witnesses;
        for (std::size_t i=1;i<count;++i) for (unsigned repeat=0;repeat<3;++repeat)
            witnesses.push_back({chain,steps[1].id,at(0),InteriorEventKind::split,ref(6+2*i),{}});
        const auto plan=plan_interior_split_batch(polygon,state,witnesses,next);
        require(plan.work.witnesses_checked==witnesses.size() && plan.work.steps_collected==1 &&
                plan.work.vertices_checked==count-1 && plan.work.new_steps==count && plan.work.support_tests<=7*count,
                "long split repeated support checks for duplicate entries or scanned all edges per child");
        const auto log=static_cast<std::size_t>(std::ceil(std::log2(static_cast<double>(count))));
        require(plan.work.ordering_comparisons<=4*count*log,"split ordering exceeded a logarithmic sort bound");
        const auto changed=state.apply(plan.angle,plan.rewrites);
        std::vector<StepTopology> expected{initial.front(),
            {Endpoint::at_vertex(ref(1)),Endpoint::at_vertex(ref(4+2*count)),{}}};
        for (std::size_t i=count-1;i>0;--i)
            expected.push_back({Endpoint::at_vertex(ref(6+2*i)),Endpoint::at_vertex(ref(4+2*i)),edge(5+2*i)});
        expected.push_back(initial.back());
        require(topology(state,chain)==expected,"long split differs from hand-derived after steps/supports");
        if (count==8) require(expected==oracle(polygon,source,false,at(ExactRational(1)/(ExactRational(16)*count*count))),
                             "analytic split after-frontier is wrong");
        require(changed.work.old_steps_visited==1 && changed.work.new_steps_validated==count &&
                state.live(steps.front().id) && state.live(steps.back().id),"long split touched unaffected endpoint steps");
    }
}

void hidden_split_witness_is_rejected() {
    // Vertex 10 is horizontally aligned with the lower endpoint but lies
    // strictly left of the old oblique's horizontal intersection (vertex 8).
    // It is NOT another visible entry. Equal-angle algebra alone is inadequate.
    const Polygon polygon{{{-10,-10},{2,1},{10,-10},{10,10},{4,5},{-10,10},
        {-3,3},{-10,2},{0,1},{-0.5,0},{-1,1},{-10,0}}, {}};
    (void)projectmir::detail::normalized_polygon(polygon);
    const VertexRef source{0,4}; const ChainKey chain{source,false};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
    const auto step=find_step(state,chain,{0,6},{0,1});
    require(state.step(step).oblique==EdgeRef{0,7},"hidden-entry fixture lost its blocking oblique");
    const auto original=topology(state,chain);
    LiveCertificateQueue queue(state);
    queue.schedule({1,at(0),CertificateKind::step,chain,{step}});
    const InteriorStepEvent visible{chain,step,at(0),InteriorEventKind::split,VertexRef{0,8},{}};
    const InteriorStepEvent hidden{chain,step,at(0),InteriorEventKind::split,VertexRef{0,10},{}};
    for (const auto& witnesses:std::vector<std::vector<InteriorStepEvent>>{{visible,hidden},{hidden,visible}}) {
        bool rejected=false;
        try { (void)plan_interior_split_batch(polygon,state,witnesses,next); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected && topology(state,chain)==original && queue.size()==1 && queue.next_batch()->angle==at(0),
                "hidden split witness changed/consumed the before-state");
    }
    // The exact upper bound on generation capacity is inclusive.
    const auto last=plan_interior_split_batch(polygon,state,{visible},std::numeric_limits<InstanceId>::max()-1);
    require(last.rewrites.front().incoming.back().id==std::numeric_limits<InstanceId>::max(),
            "valid final generation was rejected or wrapped");
    const auto plan=plan_interior_split_batch(polygon,state,{visible},next);
    queue.apply(plan.angle,plan.rewrites);
    require(queue.empty() && topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1024)),
            "visible split retry failed after rejecting a hidden witness");
}

void adjacent_splits_and_hole_entries() {
    const std::vector<Polygon> originals{
        {{{-10,-20},{3,-2},{10,-20},{10,10},{6,7},{-10,10},
           {-3,5},{-10,4},{-3,3},{-10,-1},{1,1},{-10,-2},{1,-1}},{}},
        {{{-10,-10},{1,0},{10,-10},{10,10},{2,7},{-11,10}},
          {{{-6,6},{-3,5},{-6,4},{-3,3},{-6,2},{-3,1},{-7,0},{-7,6.5}}}}
    };
    for (std::size_t fixture=0;fixture<originals.size();++fixture) {
        const auto polygon=reflected_polygon(originals[fixture]);
        (void)projectmir::detail::normalized_polygon(polygon);
        auto ref=[&](VertexRef vertex) { return reflected_vertex(polygon,vertex); };
        const auto source=ref({0,4}); const ChainKey chain{source,false};
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
        std::vector<InteriorStepEvent> witnesses;
        if (fixture==0) {
            witnesses.push_back({chain,find_step(state,chain,ref({0,10}),ref({0,6})),at(0),InteriorEventKind::split,ref({0,8}),{}});
            witnesses.push_back({chain,find_step(state,chain,ref({0,1}),ref({0,10})),at(0),InteriorEventKind::split,ref({0,12}),{}});
        } else {
            const auto step=find_step(state,chain,ref({0,1}),ref({1,1}));
            witnesses.push_back({chain,step,at(0),InteriorEventKind::split,ref({1,3}),{}});
            witnesses.push_back({chain,step,at(0),InteriorEventKind::split,ref({1,5}),{}});
        }
        const auto plan=plan_interior_split_batch(polygon,state,witnesses,next);
        std::reverse(witnesses.begin(),witnesses.end());
        require(same_rewrites(plan.rewrites,plan_interior_split_batch(polygon,state,witnesses,next).rewrites),
                "adjacent/hole split depends on witness ordering");
        state.apply(plan.angle,plan.rewrites);
        require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1024)),
                "adjacent/hole split differs from exact after geometry");
    }
}

void convex_and_collinear_split_entries() {
    for (bool tiny:{false,true}) for (std::size_t shift:{0u,7u}) {
        // The first entry is convex and the second lies inside a straight
        // boundary chain. Both must be retained as extremal vertices. The
        // closing/bottom edges avoid unrelated endpoint events at angle zero.
        Polygon polygon{{{-10,-12},{10,-10},{10,10},{4,5},{-10,10},{-3,3},
            {-2,1},{tiny ? std::nextafter(-2.0,0.0) : 0.0,1},{2,1},{3,0},{-10,0}}, {}};
        const auto n=polygon.outer.size();
        std::rotate(polygon.outer.begin(),polygon.outer.begin()+shift,polygon.outer.end());
        auto ref=[&](std::size_t i) { return VertexRef{0,(i+n-shift)%n}; };
        auto edge=[&](std::size_t i) { return EdgeRef{0,(i+n-shift)%n}; };
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto source=ref(3); const ChainKey chain{source,false};
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before_zero()),next)}},before_zero());
        const auto step=find_step(state,chain,ref(5),ref(8));
        require(state.step(step).oblique==edge(5),"convex split fixture lost its inherited oblique");
        const auto plan=plan_interior_split_batch(polygon,state,
            {{chain,step,at(0),InteriorEventKind::split,ref(7),{}},
             {chain,step,at(0),InteriorEventKind::split,ref(6),{}}},next);
        const auto& incoming=plan.rewrites.front().incoming;
        require(incoming.size()==3 && incoming[0].last==Endpoint::at_vertex(ref(6)) &&
                incoming[1].last==Endpoint::at_vertex(ref(7)) && incoming[0].oblique==edge(5) &&
                incoming[1].oblique==edge(6) && incoming[2].oblique==edge(7),
                "split sorted by reference ID, coalesced nearby vertices or omitted an incident oblique");
        state.apply(plan.angle,plan.rewrites);
        require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(1)/1024)),
                "convex/collinear split differs from exact after geometry");
    }
}

void irrational_oblique_event_and_rejections() {
    const Polygon polygon{{{2,-2},{20,-20},{20,20},{3,8},{-10,20},{-2,2},{-4,0},{0,-3}}, {}};
    const VertexRef source{0,3}; const ChainKey chain{source,false};
    const auto before=at(ExactRational(1)/3);
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,source,false,before),next)}},before);
    const auto step=find_step(state,chain,{0,5},{0,0});
    require(state.step(step).oblique==EdgeRef{0,6},"irrational fixture lost its before oblique");
    // Independent world-line equation: 3*H.x+4*H.y=-12.
    // H=(-2+4t+2t²,-2-4t+2t²)/(1+t²), giving 26t²-4t-2=0.
    const auto angle=EventAngle::at(0,0,AlgebraicRoot::quadratic(26,-4,-2,RootBranch::upper));
    const InteriorStepEvent event{chain,step,angle,InteriorEventKind::oblique_disappears,{},EdgeRef{0,6}};
    const auto original=topology(state,chain);
    for (unsigned invalid=0;invalid<3;++invalid) {
        auto bad=event;
        if (invalid==0) bad.angle=before; // Not a root.
        if (invalid==1) bad.kind=InteriorEventKind::oblique_appears; // Wrong direction/support.
        if (invalid==2) bad.edge=EdgeRef{0,5}; // Wrong finite edge.
        bool rejected=false;
        try { (void)plan_interior_step_event(polygon,state,bad,state.next_generation()); }
        catch (const UnresolvedStepEvent&) { rejected=true; }
        require(rejected && topology(state,chain)==original,"invalid geometric certificate changed state");
    }
    const auto plan=plan_interior_step_event(polygon,state,event,state.next_generation());
    state.apply(angle,{plan});
    require(topology(state,chain)==oracle(polygon,source,false,at(ExactRational(3)/8)),
            "irrational local event differs from exact after geometry");
}

void verify_split_and_dual_merge(const Polygon& original,VertexRef source,VertexRef a,
    VertexRef b,VertexRef v,std::optional<EdgeRef> old,std::optional<EdgeRef> upper,
    std::optional<EdgeRef> lower) {
    // Reflection swaps the axes and reverses rotation: the dual of a split
    // is a merge with the two steps in reverse order. Reverse ring winding
    // as well, preserving the shell/hole domain-side convention.
    for (bool dual:{false,true}) for (bool right:{false,true}) for (bool rotated:{false,true})
      for (int scale_exponent:{-20,0,20}) {
        Polygon polygon=original;
        auto ring_size=[&](std::size_t id) { return id==0 ? polygon.outer.size() : polygon.holes.at(id-1).size(); };
        auto vertex=[&](VertexRef ref) { return dual ? VertexRef{ref.ring,ring_size(ref.ring)-1-ref.vertex} : ref; };
        auto edge=[&](std::optional<EdgeRef> ref) -> std::optional<EdgeRef> {
            if (!ref || !dual) return ref;
            const auto n=ring_size(ref->ring);
            return EdgeRef{ref->ring,(2*n-2-ref->edge)%n};
        };
        auto transform=[&](projectmir::Ring& ring) {
            for (auto& p:ring) {
                if (dual) std::swap(p.x,p.y);
                if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
                if (right) p={-p.y,p.x};
                p={std::ldexp(p.x,scale_exponent)+1048576,
                   std::ldexp(p.y,scale_exponent)-262144};
            }
            if (dual) std::reverse(ring.begin(),ring.end());
        };
        transform(polygon.outer); for (auto& hole:polygon.holes) transform(hole);
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto u=vertex(source),first=vertex(dual ? b : a),last=vertex(dual ? a : b),middle=vertex(v);
        const ChainKey chain{u,right};
        const auto angle=rotated ? at(ExactRational(4)/3) : at(0);
        const auto before=rotated ? at(ExactRational(4)/3-ExactRational(1)/1024) : before_zero();
        const auto after=rotated ? at(ExactRational(4)/3+ExactRational(1)/1024) : at(ExactRational(1)/1024);
        InstanceId next=1;
        MovingStaircaseState state({{chain,instantiate_steps(oracle(polygon,u,right,before),next)}},before);
        const auto step=find_step(state,chain,first,dual ? middle : last);
        require(state.step(step).oblique==edge(dual ? lower : old),"event fixture has wrong before support");
        if (dual) require(state.step(*state.successor(step)).oblique==edge(upper),"dual merge has wrong lower support");
        const auto event=InteriorStepEvent{chain,step,angle,
            dual ? InteriorEventKind::merge : InteriorEventKind::split,
            dual ? std::nullopt : std::optional<VertexRef>(middle),{}};
        const auto plan=plan_interior_step_event(polygon,state,event,state.next_generation());
        if (dual) require(same_rewrites({plan},plan_interior_merge_batch(polygon,state,{event},state.next_generation()).rewrites),
                          "merge-run planner changed an isolated merge's incident supports");
        else require(same_rewrites({plan},plan_interior_split_batch(polygon,state,{event},state.next_generation()).rewrites),
                     "split-run planner changed an isolated split's incident supports");
        require(plan.incoming.front().oblique==edge(dual ? old : upper),"wrong new upper/merged oblique");
        if (!dual) require(plan.incoming.back().oblique==edge(lower),"split omitted or misplaced lower oblique");
        const auto changed=state.apply(angle,{plan});
        require(changed.work.old_steps_visited==(dual ? 2u : 1u) &&
                changed.work.new_steps_validated==(dual ? 1u : 2u),"interior event was not a constant-size rewrite");
        require(topology(state,chain)==oracle(polygon,u,right,after),"local split/dual merge differs from exact geometry");
    }
}

void incident_oblique_branches() {
    // An upward reflex notch: the new lower child lies partly on edge 1.
    verify_split_and_dual_merge(
        {{{-10,-10},{0,0},{0.5,-10},{1,0},{10,-10},{3,2},{10,10},{2,4},{-10,10},{-3,1}},{}},
        {0,7},{0,9},{0,3},{0,1},std::nullopt,std::nullopt,EdgeRef{0,1});
    // A convex extremal vertex (not a reflex tip) entering a boundary chain.
    // The upper old oblique survives and a different lower oblique appears.
    verify_split_and_dual_merge(
        {{{-10,-10},{2,1},{10,-10},{10,10},{4,5},{-10,10},{-3,3},{0,1},{1,0.5}},{}},
        {0,4},{0,6},{0,1},{0,7},EdgeRef{0,6},EdgeRef{0,6},EdgeRef{0,7});
    // The same entry from a clockwise hole. Edge IDs must keep their ring.
    verify_split_and_dual_merge(
        {{{-10,-20},{1,0},{10,-20},{3,2},{10,10},{2,4},{-10,10},{-3,1}},
          {{{0,0},{0.25,-1},{-0.25,-1}}}},
        {0,5},{0,7},{0,1},{1,0},std::nullopt,std::nullopt,EdgeRef{1,0});
}

void exact_one_sided_signs() {
    using interior_detail::side_sign;
    require(side_sign({0,1,0},at(0),false)==-1 && side_sign({0,1,0},at(0),true)==1,
            "directed cut does not have correct one-sided signs");
    require(side_sign({1,-2,1},at(1),false)==1 && side_sign({1,-2,1},at(1),true)==1,
            "double root incorrectly flips sign");
    require(side_sign({},at(0),false)==0 && side_sign({},at(0),true)==0,"persistent equality is not zero");
    const auto root=EventAngle::at(0,0,AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require(side_sign({-2,0,1},root,false)==-1 && side_sign({-2,0,1},root,true)==1,
            "irrational one-sided sign was rounded");
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<512);
    require(side_sign({-1,1,0},at(1+tiny),false)==1,"close distinct incidence was treated as a root");
}
}
int main() {
    try {
        for (bool right:{false,true}) for (bool transformed:{false,true}) for (bool collapsing:{false,true})
            merge_fixture(right,transformed,collapsing);
        split_inherits_oblique(); oblique_creation_and_removal(); unresolved_compound_is_explicit();
        compound_merge_runs();
        double_chain_merge_batch_and_rejections(); long_merge_run_is_output_sensitive();
        adjacent_runs_and_hole_run();
        compound_split_runs(); double_chain_split_batch_and_rejections();
        long_split_run_is_output_sensitive(); hidden_split_witness_is_rejected(); adjacent_splits_and_hole_entries();
        convex_and_collinear_split_entries();
        irrational_oblique_event_and_rejections();
        incident_oblique_branches(); exact_one_sided_signs();
        std::cout<<"local geometric staircase event tests passed\n";
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
