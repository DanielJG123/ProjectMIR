#include "../src/autonomous_staircase_sweep.hpp"
#include "../src/source_active_intervals.hpp"
#include "../src/exact_event_catalogue.hpp" // Test-only overgenerating audit partition.
#include "../src/algebraic_staircase.hpp" // Closed-event oracle, never the moving update.
#include "../src/internal.hpp" // Validate fixtures, not event discovery.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
using projectmir::paper::EdgeRef;
using projectmir::paper::VertexRef;
constexpr VertexRef source{0,6};
const ChainKey left_chain{source,false},right_chain{source,true};

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
template<class Exception,class F> void rejects(F&& f,const char* message) {
    try { f(); }
    catch (const Exception&) { return; }
    throw std::runtime_error(message);
}
EventAngle at(ExactRational t) {
    return EventAngle::at(0,0,AlgebraicRoot::rational(std::move(t)));
}
EventAngle start() { return EventAngle::at(-1,3,AlgebraicRoot::rational(1000)); }
EventAngle finish() { return at(ExactRational(6)/25); }
bool has_open_root(germ_detail::Polynomial polynomial,const AlgebraicRoot& lower,
                   const std::optional<AlgebraicRoot>& upper) {
    germ_detail::trim(polynomial);
    if (polynomial.empty()) return true;
    for (const auto& root:AlgebraicRoot::real_roots(std::move(polynomial)))
        if (lower<root && (!upper || root<*upper)) return true;
    return false;
}
std::array<EventAngle,3> event_angles() { return {at(0),at(ExactRational(2)/21),at(ExactRational(3)/13)}; }
std::string angle_string(const std::optional<EventAngle>& angle) {
    if (!angle) return "none";
    std::ostringstream out;
    out<<angle->lap()<<':'<<angle->quadrant()<<':';
    if (angle->coordinate().is_rational()) out<<angle->coordinate().rational_value();
    else {
        out<<"root(";
        for (const auto& coefficient:angle->coordinate().polynomial()) out<<coefficient<<',';
        const auto bounds=angle->coordinate().bounds();
        out<<" in "<<bounds.first<<','<<bounds.second<<')';
    }
    return out.str();
}
Polygon fixture() {
    // Point 4 has x=31/4: both opposite-chain feet meet edge 4, while the
    // changing chain has two endpoint events followed by an interior event.
    return {{{-10,-10},{0,3},{3,-10},{5,1},{7.75,-10},{12,14},{8,8},{2,12},{-2,4}}, {}};
}
Polygon transformed_fixture(int quarters) {
    auto polygon=fixture();
    for (auto& p:polygon.outer) {
        for (int i=0;i<quarters;++i) p={-p.y,p.x};
        p={std::ldexp(p.x,-3)+1024,std::ldexp(p.y,-3)-512};
    }
    return polygon;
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
std::set<EventAngle> gap_partition(const Polygon&,VertexRef,const MovingStaircaseState&,const EventAngle&);
void check_closed_patches(const Polygon& polygon,VertexRef u,const EventAngle& angle,
                          const std::vector<ClosedStaircasePatch>& patches) {
    require(!patches.empty(),"missing exact closed-event frontier");
    std::map<bool,AlgebraicStaircase> snapshots;
    auto on_segment=[](const AlgebraicPoint& p,const AlgebraicPoint& a,const AlgebraicPoint& b) {
        return a.x<=p.x && p.x<=b.x && b.y<=p.y && p.y<=a.y &&
            (p.x-a.x)*(b.y-a.y)==(p.y-a.y)*(b.x-a.x);
    };
    for (const auto& patch:patches) {
        require(patch.chain.source==u && !patch.before_steps.empty() && !patch.nodes.empty(),"invalid closed patch identity");
        auto found=snapshots.find(patch.chain.right);
        if (found==snapshots.end()) found=snapshots.emplace(patch.chain.right,
            algebraic_staircase(polygon,u,patch.chain.right ? angle.shifted_quarters(1) : angle)).first;
        const auto& expected=found->second.nodes;
        const auto& a=patch.nodes.front().point; const auto& b=patch.nodes.back().point;
        for (const auto& node:patch.nodes) {
            bool on=false;
            for (std::size_t i=1;i<expected.size();++i) on=on || on_segment(node.point,expected[i-1].point,expected[i].point);
            if (expected.size()==1) on=on_segment(node.point,expected.front().point,expected.front().point);
            require(on,"local closed-event patch leaves the exact full frontier");
        }
        // All aligned vertex contacts in the patch must survive, not merely
        // the vertices defining its two neighboring open topologies.
        for (const auto& node:expected) if (node.polygon_vertex &&
            a.x<=node.point.x && node.point.x<=b.x && b.y<=node.point.y && node.point.y<=a.y) {
            require(std::any_of(patch.nodes.begin(),patch.nodes.end(),[&](const auto& actual) {
                return actual.polygon_vertex==node.polygon_vertex && actual.point.x==node.point.x &&
                       actual.point.y==node.point.y && actual.is_tip==node.is_tip;
            }),"closed patch omitted an aligned/event-only vertex contact");
        }
        for (std::size_t i=1;i<patch.nodes.size();++i) {
            const AlgebraicPoint midpoint{(patch.nodes[i-1].point.x+patch.nodes[i].point.x)/2,
                (patch.nodes[i-1].point.y+patch.nodes[i].point.y)/2};
            bool on=false;
            for (std::size_t j=1;j<expected.size();++j) on=on || on_segment(midpoint,expected[j-1].point,expected[j].point);
            require(on,"closed patch skipped an intervening frontier link");
        }
    }
}
void check_closed_ray_contacts(const Polygon& polygon,VertexRef u,const EventAngle& angle,
                               const std::vector<SweepRayContact>& contacts) {
    using namespace projectmir::detail::event_geometry;
    const ExactDomain domain(polygon);
    const auto origin=exact(polygon.outer.at(u.vertex));
    std::set<std::pair<bool,RayFootKind>> seen;
    for (const auto& contact:contacts) {
        require(contact.chain.source==u && contact.geometry.angle==angle &&
                seen.emplace(contact.chain.right,contact.foot).second,
                "closed ray metadata has a wrong owner/time or a duplicated local role");
        const auto local=contact.chain.right ? angle.shifted_quarters(1) : angle;
        require(local.coordinate().is_rational(),"source/vertex contact has a nonrational alignment");
        const auto t=local.coordinate().rational_value();
        const auto direction=quarter_coordinates(contact.foot==RayFootKind::left ? ExactPoint{-1,-t} :
            ExactPoint{t,-1},(4-local.quadrant())%4);
        const auto expected=domain.first_exit(origin,direction);
        require(contact.geometry.at.point==expected.point && contact.geometry.at.parameter==expected.parameter &&
                contact.geometry.at.incident_edges==expected.incident_edges,
                "sweep trace replaced the closed ray by a one-sided limiting foot");
        std::vector<VertexRef> vertices;
        for (std::size_t i=0;i<polygon.outer.size();++i) {
            if (i==u.vertex) continue;
            const auto offset=difference(exact(polygon.outer[i]),origin);
            if (cross(offset,direction)!=0) continue;
            const ExactRational distance=direction.x!=0 ? ExactRational(offset.x/direction.x) :
                ExactRational(offset.y/direction.y);
            if (distance>0 && distance<=expected.parameter) vertices.push_back({0,i});
        }
        require(vertices==contact.geometry.vertices,"sweep trace lost an intermediate tangent or boundary-overlap vertex");
    }
    // Check that every visible aligned vertex has its local ray record, even
    // when the before/after ray owners happen to agree.
    if (!angle.coordinate().is_rational()) { require(contacts.empty(),"irrational source alignment"); return; }
    for (bool right:{false,true}) for (auto foot:{RayFootKind::left,RayFootKind::down}) {
        const auto local=right ? angle.shifted_quarters(1) : angle;
        const auto t=local.coordinate().rational_value();
        const auto direction=quarter_coordinates(foot==RayFootKind::left ? ExactPoint{-1,-t} :
            ExactPoint{t,-1},(4-local.quadrant())%4);
        for (std::size_t i=0;i<polygon.outer.size();++i) {
            if (i==u.vertex) continue;
            const auto offset=difference(exact(polygon.outer[i]),origin);
            if (cross(offset,direction)!=0) continue;
            const ExactRational distance=direction.x!=0 ? ExactRational(offset.x/direction.x) :
                ExactRational(offset.y/direction.y);
            if (distance>0 && distance<=domain.first_exit(origin,direction).parameter)
                require(seen.count({right,foot})==1,"visible source-ray event absent from trace");
        }
    }
}

// A critical angle strictly before the queue's next event may be irrelevant,
// but must not hide a new finite frontier incidence. Unlike an open-cell
// topology comparison, this detects contacts whose lifetime is a singleton.
void check_no_unreported_contact(const Polygon& polygon,VertexRef u,const MovingStaircaseState& state,
                                 const EventAngle& angle,const SourceRayIndex& left,const SourceRayIndex& down) {
    auto missed=[&](const char* kind,std::size_t feature) {
        throw std::runtime_error(std::string("unscheduled closed ")+kind+" "+std::to_string(feature)+
                                 " at "+angle_string(angle));
    };
    // Independent of the visible-pair index: actual opposite extremal vertices
    // must have their horizontal crossing represented in the merged queue.
    std::array<std::vector<std::pair<VertexRef,AlgebraicPoint>>,2> tips;
    for (bool right:{false,true}) for (const auto id:ids(state,{u,right})) {
        const auto endpoint=state.step(id).first;
        if (endpoint.kind!=EndpointKind::vertex) continue;
        tips[right].push_back({endpoint.vertex,algebraic_local_point(polygon.outer[endpoint.vertex.vertex],angle)});
    }
    for (const auto& a:tips[0]) for (const auto& b:tips[1])
        if (a.second.y==b.second.y) missed("opposite-tip alignment",a.first.vertex);
    for (bool right:{false,true}) {
        const auto local=right ? angle.shifted_quarters(1) : angle;
        const auto origin=algebraic_local_point(polygon.outer[u.vertex],local);
        const auto l=*left.side_at(angle,false,right).edge,d=*down.side_at(angle,false,right).edge;
        auto endpoint=[&](Endpoint e) {
            if (e.kind==EndpointKind::vertex) return algebraic_local_point(polygon.outer[e.vertex.vertex],local);
            return compound_detail::foot_limit(polygon,u,e==Endpoint::left() ? l : d,local,e==Endpoint::left());
        };
        for (const auto id:ids(state,{u,right})) {
            const auto& step=state.step(id);
            const auto a=endpoint(step.first),b=endpoint(step.last);
            for (std::size_t i=0;i<polygon.outer.size();++i) {
                const VertexRef v{0,i};
                if (v==u || step.first==Endpoint::at_vertex(v) || step.last==Endpoint::at_vertex(v)) continue;
                const auto p=algebraic_local_point(polygon.outer[i],local);
                if (a.x<=p.x && p.x<=b.x && b.y<=p.y && p.y<=a.y && p.x<origin.x && p.y<origin.y &&
                    algebraic_rectangle_contained(polygon,{local,p.x,origin.x,p.y,origin.y})) missed("vertex",i);
            }
            const AlgebraicPoint h{a.x,b.y};
            if (!(h.x<origin.x && h.y<origin.y && a.x<b.x && b.y<a.y)) continue;
            for (std::size_t i=0;i<polygon.outer.size();++i) {
                const auto p=algebraic_local_point(polygon.outer[i],local);
                const auto q=algebraic_local_point(polygon.outer[(i+1)%polygon.outer.size()],local);
                if (std::min(p.x,q.x)<=h.x && h.x<=std::max(p.x,q.x) &&
                    std::min(p.y,q.y)<=h.y && h.y<=std::max(p.y,q.y) &&
                    (q.x-p.x)*(h.y-p.y)==(q.y-p.y)*(h.x-p.x) &&
                    algebraic_rectangle_contained(polygon,{local,h.x,origin.x,h.y,origin.y})) missed("hinge/edge",i);
            }
        }
    }
}
std::vector<StepTopology> snapshot(const Polygon& polygon,bool right,const EventAngle& angle) {
    const auto local=right ? angle.shifted_quarters(1) : angle;
    return step_topology(exact_staircase(polygon,source,local.quadrant(),local.coordinate().rational_value()));
}
std::vector<StepTopology> expected_left(unsigned stage) {
    const auto l=Endpoint::left(),a=Endpoint::at_vertex({0,1}),b=Endpoint::at_vertex({0,3}),d=Endpoint::down();
    if (stage==1) return {{l,b,EdgeRef{0,1}},{b,d,EdgeRef{0,3}}};
    return {{l,a,std::nullopt},{a,b,stage==3 ? std::nullopt : std::optional<EdgeRef>{{0,1}}},
            {b,d,EdgeRef{0,3}}};
}
std::vector<StepTopology> expected_right() { return {{Endpoint::left(),Endpoint::down(),EdgeRef{0,4}}}; }
auto queue_snapshot(const LiveQueueStatistics& s) {
    return std::make_tuple(s.scheduled,s.cancelled,s.popped,s.stale,s.peak_size,s.dependency_links,s.dependency_visits);
}
void assert_topology(const AutonomousStaircaseSweep& sweep,const Polygon& polygon,
                     const EventAngle& sample,unsigned stage) {
    require(topology(sweep.state(),left_chain)==expected_left(stage),"unexpected explicit left-chain topology");
    require(topology(sweep.state(),right_chain)==expected_right(),"unchanged right chain lost its shared-edge oblique");
    for (bool right:{false,true})
        require(topology(sweep.state(),{source,right})==snapshot(polygon,right,sample),
                "locally maintained chain differs from a full rational-cell snapshot");
}
void append_step(std::ostream& out,const StepSpec& s) {
    out<<s.id<<':'<<static_cast<int>(s.first.kind)<<':'<<s.first.vertex.vertex<<':'
       <<static_cast<int>(s.last.kind)<<':'<<s.last.vertex.vertex<<':'
       <<(s.oblique ? static_cast<int>(s.oblique->edge) : -1)<<';';
}
std::string trace_signature(const std::vector<AutonomousSweepTrace>& trace) {
    // Times are checked separately against transformed exact analytic roots.
    std::ostringstream out;
    for (const auto& record:trace) {
        out<<'[';
        for (const auto& event:record.events) out<<event.index()<<',';
        for (const auto& old:record.retired) append_step(out,old);
        for (const auto& rewrite:record.rewrites) {
            out<<static_cast<int>(rewrite.kind)<<':'<<rewrite.chain.right<<':';
            for (const auto id:rewrite.outgoing) out<<id<<',';
            out<<'>';
            for (const auto& next:rewrite.incoming) append_step(out,next);
        }
        out<<']';
    }
    return out.str();
}

std::string three_events(const Polygon& polygon,int quarters) {
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto begin=start().shifted_quarters(quarters),end=finish().shifted_quarters(quarters);
    AutonomousStaircaseSweep sweep(polygon,source,begin,end);
    require(!sweep.finished() && sweep.trace().empty() && sweep.work().initial_frontier_builds==2,
            "autonomous sweep must initialize exactly two frontiers and no event history");
    assert_topology(sweep,polygon,begin,0);
    const auto right_id=sweep.state().front(right_chain),last_id=sweep.state().back(left_chain);
    const auto* right_address=&sweep.state().step(right_id);
    const auto* last_address=&sweep.state().step(last_id);
    auto fresh=sweep.state().next_generation();
    auto discoveries=sweep.work().discoveries;
    std::set<std::array<std::size_t,4>> prepared_pairs;
    std::set<std::array<std::size_t,2>> prepared_vertices;
    auto observe_pair=[&](const StepSpec& step) {
        if (step.first.kind!=EndpointKind::vertex || step.last.kind!=EndpointKind::vertex) return;
        const auto a=step.first.vertex,b=step.last.vertex;
        prepared_pairs.insert({a.ring,a.vertex,b.ring,b.vertex});
        prepared_vertices.insert({a.ring,a.vertex}); prepared_vertices.insert({b.ring,b.vertex});
    };
    for (const auto chain:{left_chain,right_chain})
        for (std::optional<InstanceId> id=sweep.state().front(chain);id;id=sweep.state().successor(*id))
            observe_pair(sweep.state().step(*id));
    InstanceId next_owner=sweep.state().front(left_chain);
    const std::array<ExactRational,3> samples{ExactRational(1)/100,ExactRational(1)/10,ExactRational(47)/200};
    const auto angles=event_angles();
    const std::array<std::size_t,3> old_counts{2,1,1},new_counts{1,2,1};
    for (unsigned i=0;i<angles.size();++i) {
        const auto angle=angles[i].shifted_quarters(quarters);
        if (sweep.next_angle()!=angle)
            throw std::runtime_error("automatic event "+std::to_string(i)+" expected "+angle_string(angle)+
                                     ", found "+angle_string(sweep.next_angle()));
        require(sweep.advance(),"pending automatic event was not processed");
        require(sweep.trace().size()==i+1 && sweep.state().position()==angle,
                "event trace and committed angular position disagree");
        const auto& record=sweep.trace().back();
        require(record.angle==angle && record.events.size()==1 && record.rewrites.size()==1,
                "isolated event unexpectedly required extra witnesses or rewrites");
        const auto& rewrite=record.rewrites.front();
        for (const auto& step:rewrite.incoming) observe_pair(step);
        require(sweep.work().fixed_step_indices==prepared_pairs.size() &&
                sweep.work().visibility_regions==prepared_vertices.size(),
                "replacement generations rebuilt an existing fixed-pair map or visibility region");
        require(rewrite.outgoing.size()==old_counts[i] && rewrite.incoming.size()==new_counts[i] &&
                record.retired.size()==old_counts[i],"automatic event replaced the wrong local step range");
        if (i<2) {
            const auto* event=std::get_if<EndpointVertexEvent>(&record.events.front());
            require(event && event->step==next_owner && event->vertex==VertexRef{0,1} &&
                    event->kind==(i==0 ? EndpointVertexKind::loss : EndpointVertexKind::entry),
                    "lost/reentered vertex must be automatically rediscovered on its new live owner");
        } else {
            const auto* event=std::get_if<InteriorStepEvent>(&record.events.front());
            require(event && event->step==next_owner && event->kind==InteriorEventKind::oblique_disappears,
                    "fresh interior step did not discover its subsequent oblique disappearance");
        }
        for (const auto& old:record.retired)
            require(!sweep.state().live(old.id),"retired step generation remained live");
        for (const auto& next:rewrite.incoming)
            require(next.id==fresh++ && sweep.state().live(next.id),"replacement generations were reused or skipped");
        next_owner=rewrite.incoming.back().id;
        require(sweep.state().next_generation()==fresh && sweep.work().discoveries>discoveries,
                "a splice failed to prepare replacement-step discoveries before committing");
        discoveries=sweep.work().discoveries;
        require(sweep.state().live(right_id) && &sweep.state().step(right_id)==right_address &&
                sweep.state().live(last_id) && &sweep.state().step(last_id)==last_address,
                "local automatic changes rebuilt an unaffected chain or suffix step");
        assert_topology(sweep,polygon,at(samples[i]).shifted_quarters(quarters),i+1);
    }
    require(!sweep.next_angle() && !sweep.finished(),"sweep queued an irrelevant event beyond its requested end");
    require(!sweep.advance() && sweep.finished() && sweep.state().position()==end,
            "sweep failed to close its requested event-free final cell");
    const auto stats=queue_snapshot(sweep.queue_statistics());
    require(!sweep.advance() && sweep.trace().size()==3 && sweep.state().next_generation()==fresh &&
            queue_snapshot(sweep.queue_statistics())==stats,"finished sweep changed state on a repeated advance");
    require(sweep.work().initial_frontier_builds==2 && sweep.work().batches==3 &&
            sweep.work().retired_steps==4 && sweep.work().created_steps==4 && sweep.work().helper_builds==0,
            "ordinary three-event evolution rebuilt frontiers or reported incorrect local work");
    require(sweep.queue_statistics().stale==0,"automatic rescheduling left stale event dependencies");
    require(!prepared_pairs.empty() && sweep.work().fixed_step_moments_tested>0,
            "fixed-pair cache regression did not exercise ordered event queries");
    return trace_signature(sweep.trace());
}

void exact_cell_audit() {
    const auto polygon=fixture();
    const auto begin=start(),end=at(ExactRational(3)/10);
    std::set<EventAngle> partition{begin,end};
    auto add=[&](EventAngle local,bool right) {
        if (right) local=local.shifted_quarters(-1);
        for (int lap=-1;lap<=1;++lap) {
            const auto global=local.shifted_quarters(4*lap);
            if (begin<global && global<end) partition.insert(global);
        }
    };
    // Full main snapshots, not the shift planner; shared frontier builder.
    // The broad catalogue is TEST-ONLY. Supplement it with the quadratic
    // moving-foot incidences that a vertex-pair catalogue alone does not audit.
    const ExactEventCatalogue catalogue(polygon);
    for (const auto& moment:catalogue.moments()) for (bool right:{false,true}) add(moment.angle,right);
    for (const auto foot:{RayFootKind::left,RayFootKind::down}) {
        const SourceRayIndex rays(polygon,source,foot);
        for (const auto& moment:rays.moments()) for (bool right:{false,true}) add(moment.angle,right);
        for (std::size_t edge=0;edge<polygon.outer.size();++edge) {
            const FixedSupportEndpointIndex index(polygon,source,{0,edge},foot);
            for (const auto& moment:index.moments()) for (bool right:{false,true}) add(moment.angle,right);
        }
    }
    require(partition.size()>20,"audit partition accidentally became a handful of handpicked probes");
    for (const auto& angle:event_angles()) require(partition.count(angle)==1,"audit partition missed an analytic change");
    require(partition.count(at(ExactRational(1)/4))==1,"audit partition missed the non-foot-edge alignment");
    AutonomousStaircaseSweep sweep(polygon,source,begin,end);
    std::size_t cells=0;
    for (auto first=partition.begin(),last=std::next(first);last!=partition.end();++first,++last) {
        const auto sample=EventAngle::at(first->lap(),first->quadrant(),
                                        AlgebraicRoot::rational(rational_chart_between(*first,*last)));
        while (sweep.next_angle() && *sweep.next_angle()<sample)
            require(sweep.advance(),"automatic queue stopped before an audit cell");
        for (bool right:{false,true})
            require(topology(sweep.state(),{source,right})==snapshot(polygon,right,sample),
                    "automatic topology differs inside a catalogue/endpoint/source-ray audit cell");
        ++cells;
    }
    require(cells+1==partition.size() && sweep.trace().size()==4 && !sweep.advance(),
            "audit did not cover every cell or automatic search processed extra events");
}

void non_foot_oblique_is_updated_locally() {
    const auto polygon=fixture();
    AutonomousStaircaseSweep sweep(polygon,source,start(),at(ExactRational(3)/10));
    for (unsigned i=0;i<3;++i) require(sweep.advance(),"supported prefix failed before non-foot oblique event");
    const auto event_angle=at(ExactRational(1)/4);
    require(sweep.next_angle()==event_angle,"non-foot-edge endpoint oblique loss at t=1/4 was silently skipped");
    const auto before=snapshot(polygon,false,at(ExactRational(6)/25));
    const auto after=snapshot(polygon,false,at(ExactRational(13)/50));
    require(before.back().oblique==EdgeRef{0,3} && !after.back().oblique && before!=after,
            "endpoint alignment fixture no longer has a real topology change");
    const auto fresh=sweep.state().next_generation();
    const auto l_ids=ids(sweep.state(),left_chain),r_ids=ids(sweep.state(),right_chain);
    std::vector<const StepSpec*> addresses;
    for (const auto id:l_ids) addresses.push_back(&sweep.state().step(id));
    require(sweep.advance() && sweep.trace().size()==4,"previously unsupported endpoint alignment did not advance");
    const auto& record=sweep.trace().back();
    require(record.events.size()==1 && record.rewrites.size()==1,"isolated endpoint alignment has extra witnesses");
    const auto* event=std::get_if<EndpointStepEvent>(&record.events.front());
    require(event && event->step==l_ids.back() && event->kind==EndpointEventKind::down_oblique_disappears &&
            event->foot_edge==EdgeRef{0,4} && event->oblique_edge==EdgeRef{0,3},
            "endpoint oblique event conflated the foot and oblique supports");
    require(record.rewrites.front().outgoing==std::vector<InstanceId>{l_ids.back()} &&
            record.rewrites.front().incoming.size()==1 && sweep.state().next_generation()==fresh+1 &&
            sweep.state().back(left_chain)==fresh && topology(sweep.state(),left_chain)==after &&
            ids(sweep.state(),right_chain)==r_ids,"endpoint alignment did not replace exactly one step");
    for (std::size_t i=0;i+1<l_ids.size();++i)
        require(&sweep.state().step(l_ids[i])==addresses[i],"endpoint alignment rebuilt an unaffected prefix");
    require(!sweep.next_angle() && !sweep.advance() && sweep.finished() &&
            sweep.work().initial_frontier_builds==2 && sweep.work().batches==4 &&
            sweep.work().retired_steps==5 && sweep.work().created_steps==5 && sweep.work().helper_builds==0,
            "four-event interval required a frontier rebuild or failed to finish");
}

void reflected_right_chain_sequence() {
    auto polygon=fixture();
    for (auto& p:polygon.outer) p.x=-p.x;
    std::reverse(polygon.outer.begin(),polygon.outer.end());
    (void)projectmir::detail::normalized_polygon(polygon);
    // Reflection x -> -x reverses time and winding. In the right chain's
    // quarter-turned local chart it maps (X,Y) -> (Y,X), exchanging feet and
    // reversing the step order. Original vertex i -> 8-i; edge i -> (16-i)%9.
    const VertexRef reflected_source{0,2};
    const ChainKey moving{reflected_source,true},fixed{reflected_source,false};
    auto negative=[](ExactRational positive_t) {
        return EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(1)/positive_t));
    };
    const auto begin=negative(ExactRational(6)/25),end=at(ExactRational(1)/1000);
    const std::array<EventAngle,3> angles{negative(ExactRational(3)/13),negative(ExactRational(2)/21),at(0)};
    const std::array<EventAngle,3> samples{negative(ExactRational(1)/5),negative(ExactRational(1)/100),at(ExactRational(1)/2000)};
    const auto l=Endpoint::left(),a=Endpoint::at_vertex({0,5}),b=Endpoint::at_vertex({0,7}),d=Endpoint::down();
    const std::vector<StepTopology> original{{l,a,EdgeRef{0,4}},{a,b,std::nullopt},{b,d,std::nullopt}};
    const std::array<std::vector<StepTopology>,3> expected{{
        {{l,a,EdgeRef{0,4}},{a,b,EdgeRef{0,6}},{b,d,std::nullopt}},
        {{l,a,EdgeRef{0,4}},{a,d,EdgeRef{0,6}}},
        {{l,a,EdgeRef{0,4}},{a,b,EdgeRef{0,6}},{b,d,std::nullopt}}}};
    const std::vector<StepTopology> fixed_topology{{l,d,EdgeRef{0,3}}};
    auto full_snapshot=[&](bool right,const EventAngle& angle) {
        const auto local=right ? angle.shifted_quarters(1) : angle;
        return step_topology(exact_staircase(polygon,reflected_source,local.quadrant(),local.coordinate().rational_value()));
    };
    require(full_snapshot(true,begin)==original && full_snapshot(false,begin)==fixed_topology,
            "reflection did not produce the intended right-chain initial geometry");
    AutonomousStaircaseSweep sweep(polygon,reflected_source,begin,end);
    const auto stable_left=sweep.state().front(fixed),stable_prefix=sweep.state().front(moving);
    const auto* left_address=&sweep.state().step(stable_left);
    const auto* prefix_address=&sweep.state().step(stable_prefix);
    const auto initial_ids=ids(sweep.state(),moving);
    auto fresh=sweep.state().next_generation();
    InstanceId endpoint_owner=initial_ids.back();
    for (std::size_t i=0;i<angles.size();++i) {
        require(sweep.next_angle()==angles[i] && sweep.advance(),"reflected right-chain event was missed or misordered");
        const auto& record=sweep.trace().back();
        require(record.events.size()==1 && record.rewrites.size()==1,"reflected isolated event acquired extra witnesses");
        const auto& rewrite=record.rewrites.front();
        require(rewrite.chain.right && rewrite.chain.source==reflected_source,
                "reflected event was attributed to the wrong directed chain");
        if (i==0) {
            const auto* event=std::get_if<InteriorStepEvent>(&record.events.front());
            require(event && event->kind==InteriorEventKind::oblique_appears && event->step==initial_ids[1] &&
                    event->edge==EdgeRef{0,6},"horizontal-axis collapse reversal did not create the expected oblique");
        } else {
            const auto* event=std::get_if<EndpointVertexEvent>(&record.events.front());
            require(event && event->step==endpoint_owner && event->foot==RayFootKind::down &&
                    event->vertex==VertexRef{0,7} && event->kind==(i==1 ? EndpointVertexKind::loss : EndpointVertexKind::entry),
                    "reflected loss/entry was not discovered on the down-foot owner");
            endpoint_owner=rewrite.incoming.back().id;
        }
        for (const auto& step:rewrite.incoming) require(step.id==fresh++,"right-chain replacement reused a generation");
        require(topology(sweep.state(),moving)==expected[i] && full_snapshot(true,samples[i])==expected[i] &&
                topology(sweep.state(),fixed)==fixed_topology && full_snapshot(false,samples[i])==fixed_topology,
                "reflected right-chain result differs from its explicit topology or full snapshot");
        require(&sweep.state().step(stable_left)==left_address && &sweep.state().step(stable_prefix)==prefix_address,
                "right-chain events rebuilt an untouched left chain or right prefix");
    }
    require(!sweep.advance() && sweep.finished() && sweep.state().position()==end && sweep.trace().size()==3 &&
            sweep.work().initial_frontier_builds==2 && sweep.work().retired_steps==4 && sweep.work().created_steps==4 &&
            sweep.work().helper_builds==0 && sweep.queue_statistics().stale==0,
            "reflected three-event sequence did not finish with local work and live certificate ownership");
}

void continuous_ray_handoff_is_discovered() {
    // Integration check for the R-CONT category. Its 192-variant local
    // branch coverage lives in test_continuous_ray_events, not this trace.
    for (bool reflected:{false,true}) for (int quarters:{0,1}) {
        auto polygon=fixture();
        const VertexRef u=reflected ? VertexRef{0,2} : source;
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
        }
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        auto negative=[](ExactRational t) { return EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(1)/t)); };
        const auto begin=(reflected ? negative(ExactRational(41)/100) : at(ExactRational(39)/100)).shifted_quarters(quarters);
        const auto end=(reflected ? negative(ExactRational(39)/100) : at(ExactRational(41)/100)).shifted_quarters(quarters);
        const auto angle=(reflected ? negative(ExactRational(2)/5) : at(ExactRational(2)/5)).shifted_quarters(quarters);
        const ChainKey moving{u,reflected},fixed{u,!reflected};
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const auto old_ids=ids(sweep.state(),moving),fixed_ids=ids(sweep.state(),fixed);
        const auto generation=sweep.state().next_generation();
        const auto owner=reflected ? old_ids.back() : old_ids.front();
        const auto unchanged=reflected ? old_ids.front() : old_ids.back();
        const auto* address=&sweep.state().step(unchanged);
        require(sweep.next_angle()==angle && sweep.advance(),"continuous ray handoff was not automatically scheduled");
        const auto& record=sweep.trace().back();
        require(record.events.size()==1 && record.rewrites.size()==1 &&
                (reflected ? std::holds_alternative<DownRayShiftEvent>(record.events.front()) :
                             std::holds_alternative<LeftRayShiftEvent>(record.events.front())),
                "continuous support handoff has wrong ray/chain ownership");
        require(record.rewrites.front().outgoing==std::vector<InstanceId>{owner} &&
                record.rewrites.front().incoming.size()==1 &&
                record.rewrites.front().incoming.front().id==generation &&
                &sweep.state().step(unchanged)==address && ids(sweep.state(),fixed)==fixed_ids,
                "continuous handoff disturbed an unaffected step or the opposite chain");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                        local.quadrant(),local.coordinate().rational_value())),
                    "continuous handoff differs from the complete exact after frontier");
        }
        require(!sweep.next_angle() && !sweep.advance() && sweep.finished() && sweep.trace().size()==1 &&
                sweep.work().initial_frontier_builds==2 && sweep.work().helper_builds==0 &&
                sweep.work().retired_steps==1 && sweep.work().created_steps==1 && sweep.queue_statistics().stale==0,
                "continuous handoff failed to replace its certificate locally");
    }
}

void guarded_discovery_passes_irrelevant_line_roots() {
    // Previously rejected while preparing the t=2/5 replacement because a
    // supporting-line root existed somewhere ahead. It is not a finite visible
    // hinge event. Run the whole interval, not a fresh restart at each event.
    const auto polygon=fixture();
    const auto end=at(1);
    AutonomousStaircaseSweep sweep(polygon,source,start(),end);
    const auto untouched=sweep.state().front(right_chain);
    const auto* address=&sweep.state().step(untouched);
    while (sweep.advance()) {
        require(sweep.trace().size()<=8,"guarded discovery added spurious line-root events");
        const auto from=sweep.state().position(),to=sweep.next_angle().value_or(end);
        const auto sample=EventAngle::at(from.lap(),from.quadrant(),
            AlgebraicRoot::rational(rational_chart_between(from,to)));
        for (bool right:{false,true})
            require(topology(sweep.state(),{source,right})==snapshot(polygon,right,sample),
                    "extended sweep differs from its exact open-cell geometry");
        require(&sweep.state().step(untouched)==address,"extended sweep rebuilt the opposite chain");
    }
    require(sweep.finished() && sweep.trace().size()==8 && sweep.trace()[4].angle==at(ExactRational(2)/5) &&
            sweep.trace()[5].angle==EventAngle::at(0,0,AlgebraicRoot::quadratic(
                570,-621,163,RootBranch::lower)) &&
            sweep.trace()[6].angle==at(ExactRational(5)/8) &&
            sweep.trace()[7].angle==EventAngle::at(0,0,AlgebraicRoot::quadratic(
                570,-621,163,RootBranch::upper)) &&
            sweep.work().initial_frontier_builds==2 && sweep.work().helper_builds==0,
            "finite-root filtering did not preserve the continuous ray and next vertex-loss events");
}

void actual_cubic_endpoint_event_is_processed() {
    constexpr double epsilon=1.0/16;
    // Keep the opposite chain on a shared-edge triangle, so this test targets
    // the cubic endpoint lifetime independently of general two-foot discovery.
    const Polygon polygon{{{-10,-10},{-2,-10},{-1,0},{-.5,-10},{10,15},{9,16},{2,15},
                           {0,10},{-2,15},{-4,15},{-6,5},{-6,1+epsilon},{-4,-1+epsilon}}, {}};
    const VertexRef cubic_source{0,7};
    (void)projectmir::detail::normalized_polygon(polygon);
    const ExactRational low=ExactRational(1)/1000,high=ExactRational(1)/50;
    const auto before=step_topology(exact_staircase(polygon,cubic_source,0,low));
    const auto after=step_topology(exact_staircase(polygon,cubic_source,0,high));
    require(before.front()==StepTopology{Endpoint::left(),Endpoint::at_vertex({0,2}),EdgeRef{0,11}} &&
            after.front()==StepTopology{Endpoint::left(),Endpoint::at_vertex({0,2}),std::nullopt},
            "cubic fixture does not exhibit the genuine third-edge oblique disappearance");
    const SourceRayIndex rays(polygon,cubic_source,RayFootKind::left);
    require(rays.side_at(at(low),true).edge==EdgeRef{0,9} && rays.side_at(at(high),false).edge==EdgeRef{0,9},
            "cubic fixture changed its source-foot support instead of its third-edge oblique");
    // Analytic derivation, independent of the production equation constructor:
    // support 9 is y=5x+35 and u=(0,10), so the local left foot has
    // X=(-25+50t-35t^2)/(5-t). Vertex 2 has Y=t. Substitution of (X,t)
    // in transformed edge 11 (world x+y+5-epsilon=0), clearing (5-t), gives -P(t)/16,
    // where P=5-401t-539t^2+623t^3. This is a real finite-edge event, not
    // merely a root on an irrelevant supporting-line extension.
    auto polynomial=[](const ExactRational& t)->ExactRational { return 5-401*t-539*t*t+623*t*t*t; };
    require(polynomial(low)>0 && polynomial(high)<0 && has_open_root(
                {5,-401,-539,623},AlgebraicRoot::rational(low),AlgebraicRoot::rational(high)),
            "analytic moving-foot incidence no longer has its cubic root in the requested interval");
    // Reflection reverses time and changes left-foot disappearance into
    // right-chain down-foot appearance. Rotation/scale must preserve keys,
    // generations and local updates, not merely produce a similar picture.
    for (bool reflected:{false,true}) for (int quarters:{0,1}) for (int exponent:{0,-3}) {
        auto transformed=polygon;
        const VertexRef u{0,reflected ? polygon.outer.size()-1-cubic_source.vertex : cubic_source.vertex};
        if (reflected) {
            for (auto& p:transformed.outer) p.x=-p.x;
            std::reverse(transformed.outer.begin(),transformed.outer.end());
        }
        for (auto& p:transformed.outer) {
            for (int i=0;i<quarters;++i) p={-p.y,p.x};
            p={std::ldexp(p.x,exponent)+1024,std::ldexp(p.y,exponent)-512};
        }
        auto negative=[](ExactRational t) { return EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(1)/t)); };
        const auto begin=(reflected ? negative(high) : at(low)).shifted_quarters(quarters);
        const auto end=(reflected ? negative(low) : at(high)).shifted_quarters(quarters);
        AutonomousStaircaseSweep sweep(transformed,u,begin,end);
        const ChainKey moving{u,reflected},fixed{u,!reflected};
        const auto fixed_ids=ids(sweep.state(),fixed);
        const auto owner=reflected ? sweep.state().back(moving) : sweep.state().front(moving);
        const auto survivor=reflected ? sweep.state().front(moving) : sweep.state().back(moving);
        const auto* address=&sweep.state().step(survivor);
        const auto next=sweep.next_angle();
        require(next && next->coordinate().is_polynomial() &&
                next->coordinate().sign_at(reflected ? AlgebraicRoot::Polynomial{623,-539,-401,5} :
                                                       AlgebraicRoot::Polynomial{5,-401,-539,623})==0 &&
                begin<*next && *next<end,"genuine cubic hinge event was not scheduled at its exact root");
        const auto partition=gap_partition(transformed,u,sweep.state(),end);
        require(partition.count(*next)==1,"unfiltered audit omitted a genuine cubic event");
        const auto following=std::next(partition.find(*next));
        require(following!=partition.end(),"cubic audit has no after cell");
        const auto probe=EventAngle::at(next->lap(),next->quadrant(),
            AlgebraicRoot::rational(rational_chart_between(*next,*following)));
        const auto probe_local=reflected ? probe.shifted_quarters(1) : probe;
        require(topology(sweep.state(),moving)!=step_topology(exact_staircase(transformed,u,
            probe_local.quadrant(),probe_local.coordinate().rational_value())),
            "audit failed to detect deliberately unadvanced cubic topology");
        require(sweep.advance() && sweep.trace().size()==1,"cubic hinge event was not processed");
        check_closed_patches(transformed,u,*next,sweep.trace().back().closed);
        const auto& record=sweep.trace().back();
        const auto* event=std::get_if<EndpointStepEvent>(&record.events.front());
        require(event && event->kind==(reflected ? EndpointEventKind::down_oblique_appears :
                                                  EndpointEventKind::left_oblique_disappears) &&
                record.rewrites.size()==1 && record.rewrites[0].outgoing==std::vector<InstanceId>{owner} &&
                record.rewrites[0].incoming.size()==1 &&
                record.rewrites[0].incoming[0].oblique.has_value()==reflected &&
                &sweep.state().step(survivor)==address && ids(sweep.state(),fixed)==fixed_ids,
                "cubic hinge update was not local or selected the wrong support/side");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(transformed,u,
                        local.quadrant(),local.coordinate().rational_value())),
                    "maintained cubic after-frontier disagrees with exact snapshot");
        }
        require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2 &&
                sweep.work().helper_builds==0 && sweep.work().retired_steps==1 && sweep.work().created_steps==1,
                "cubic update failed to reschedule/finish or rebuilt a staircase");
    }
}

void reflected_complete_interval() {
    // Reverse the whole eight-event interval. This forces the ordinary loss
    // that removes the last tip and creates a two-foot step, before the next
    // outward down-ray jump creates a tip again. No restart between events.
    for (int quarters:{0,1}) {
        auto polygon=fixture();
        for (auto& p:polygon.outer) p.x=-p.x;
        std::reverse(polygon.outer.begin(),polygon.outer.end());
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        const VertexRef u{0,2};
        const ChainKey fixed{u,false},moving{u,true};
        const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1)).shifted_quarters(quarters);
        const auto end=at(ExactRational(1)/1000).shifted_quarters(quarters);
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const auto id=sweep.state().front(fixed);
        const auto* address=&sweep.state().step(id);
        while (sweep.advance()) {
            require(sweep.trace().size()<=8,"reversed interval acquired spurious events");
            const auto from=sweep.state().position(),to=sweep.next_angle().value_or(end);
            const auto sample=EventAngle::at(from.lap(),from.quadrant(),
                AlgebraicRoot::rational(rational_chart_between(from,to)));
            for (bool right:{false,true}) {
                const auto local=right ? sample.shifted_quarters(1) : sample;
                require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                    local.quadrant(),local.coordinate().rational_value())),"reversed interval differs from exact geometry");
            }
            require(&sweep.state().step(id)==address,"reversed interval rebuilt the unaffected chain");
        }
        require(sweep.finished() && sweep.trace().size()==8 && sweep.work().initial_frontier_builds==2 &&
                sweep.work().helper_builds==0,"reversed interval did not finish with local updates");
        require(topology(sweep.state(),moving).size()==3,"reversed interval lost its final three steps");
    }
}

void two_foot_support_change() {
    constexpr double epsilon=1.0/16;
    const Polygon original{{{-10,-20},{45,-15},{45,20},{2,15},{0,10},{-2,15},{-4,15},{-6,5},
                             {-6,-4+epsilon},{-4,-6+epsilon},{-8,-9},{40,15},{43,14},{43,-12}}, {}};
    (void)projectmir::detail::normalized_polygon(original);
    // Independently derived in the unnormalized rotating chart:
    // L.x=(-25+50t-35t^2)/(5-t), D.y=(-5+5t-15t^2)/(1+t/2).
    // Edge 8 has world equation x+y+10-epsilon=0. Substituting the
    // moving hinge gives (1+t)L.x+(1-t)D.y+(10-epsilon)(1+t^2)=0.
    // Clearing denominators has factor (1+t^2), which is positive on R.
    // After its cancellation the true event equation is quadratic:
    const AlgebraicRoot::Polynomial equation{-10,2637,-1199};
    for (bool reflected:{false,true}) for (int quarters:{0,1}) {
        auto polygon=original;
        const VertexRef u{0,reflected ? 9u : 4u};
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
        }
        for (auto& p:polygon.outer) {
            for (int i=0;i<quarters;++i) p={-p.y,p.x};
            p={p.x/8+1024,p.y/8-512};
        }
        auto negative=[](ExactRational t) { return EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(1)/t)); };
        const auto low=ExactRational(1)/1000,high=ExactRational(1)/100;
        const auto begin=(reflected ? negative(high) : at(low)).shifted_quarters(quarters);
        const auto end=(reflected ? negative(low) : at(high)).shifted_quarters(quarters);
        const ChainKey moving{u,reflected},fixed{u,!reflected};
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        require(topology(sweep.state(),moving).size()==1,"support-change fixture is not a two-foot step");
        const auto untouched=sweep.state().front(fixed),owner=sweep.state().front(moving);
        const auto* address=&sweep.state().step(untouched);
        const auto next=sweep.next_angle();
        auto polynomial=equation;
        if (reflected) std::reverse(polynomial.begin(),polynomial.end());
        if (!next || next->coordinate().polynomial().size()!=3 || next->coordinate().sign_at(polynomial)!=0) {
            std::ostringstream error;
            error<<"two-foot hinge key mismatch: reflected="<<reflected<<", quarters="<<quarters<<", actual=";
            if (next) for (const auto& c:next->coordinate().polynomial()) error<<c<<',';
            else error<<"none";
            throw std::runtime_error(error.str());
        }
        require(sweep.advance() && sweep.trace().size()==1,"two-foot support change was not processed");
        const auto& record=sweep.trace().front();
        const auto* event=std::get_if<TwoFootStepEvent>(&record.events.front());
        require(event && event->kind==(reflected ? TwoFootEventKind::oblique_appears : TwoFootEventKind::oblique_disappears) &&
                event->oblique==EdgeRef{0,reflected ? 4u : 8u} &&
                record.rewrites.front().outgoing==std::vector<InstanceId>{owner} &&
                record.rewrites.front().incoming.size()==1 &&
                record.rewrites.front().incoming.front().oblique.has_value()==reflected &&
                &sweep.state().step(untouched)==address,"two-foot event selected wrong support or rebuilt its other chain");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"two-foot after-state differs from full exact geometry");
        }
        require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2 &&
                sweep.work().retired_steps==1 && sweep.work().created_steps==1 && sweep.work().helper_builds==0,
                "two-foot event did not replace its certificate and finish locally");
    }
}

void two_foot_left_entry_and_down_loss() {
    const Polygon original{{{-10,-10},{0,3},{3,-10},{14,14},{8,8},{4,12},{-4,4}}, {}};
    (void)projectmir::detail::normalized_polygon(original);
    for (bool reflected:{false,true}) for (int quarters:{0,1}) {
        auto polygon=original;
        const VertexRef u{0,reflected ? 2u : 4u};
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
        }
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        const auto begin=start().shifted_quarters(quarters),end=at(ExactRational(1)/1000).shifted_quarters(quarters);
        const auto angle=at(0).shifted_quarters(quarters);
        const ChainKey moving{u,reflected},fixed{u,!reflected};
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const auto before=topology(sweep.state(),moving);
        require(before.size()==(reflected ? 2u : 1u),"left-entry fixture has wrong initial tip count");
        const auto untouched=sweep.state().front(fixed);
        const auto* address=&sweep.state().step(untouched);
        if (reflected) {
            const auto initial_ids=ids(sweep.state(),moving);
            const SourceRayIndex down(polygon,u,RayFootKind::down);
            const auto support=down.side_at(angle,true,true).edge;
            // Losing the last tip requires an independently certified opposite
            // foot. Reject a missing certificate without changing live state.
            rejects<UnresolvedStepEvent>([&] { (void)plan_endpoint_vertex_event(polygon,sweep.state(),
                {moving,initial_ids.back(),angle,RayFootKind::down,EndpointVertexKind::loss,*support,{0,5}},
                sweep.state().next_generation()); },"last-tip loss accepted an uncertified opposite foot");
            require(ids(sweep.state(),moving)==initial_ids && topology(sweep.state(),moving)==before &&
                    sweep.next_angle()==angle,"rejected last-tip loss changed the pending state");
        }
        require(sweep.next_angle()==angle && sweep.advance(),"left-entry/down-loss event was not discovered");
        const auto& record=sweep.trace().front();
        require(record.rewrites.size()==1 && record.rewrites.front().outgoing.size()==(reflected ? 2u : 1u) &&
                record.rewrites.front().incoming.size()==(reflected ? 1u : 2u) &&
                record.rewrites.front().incoming.back().oblique==EdgeRef{0,reflected ? 4u : 1u} &&
                &sweep.state().step(untouched)==address,"left-entry/down-loss lost its oblique or rebuilt the other chain");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"left-entry/down-loss differs from full exact geometry");
        }
        require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2 &&
                sweep.work().helper_builds==0,"left-entry/down-loss failed to replace its event slots locally");
    }
}

void terminal_merge_is_discovered() {
    const Polygon original{{{-10,-20},{45,-15},{45,20},{10,15},{8,8},{2,15},{-10,15},
                             {-12,6},{2,5},{1,0},{2,1},{3,-8},{40,10},{43,9},{43,-12}}, {}};
    (void)projectmir::detail::normalized_polygon(original);
    const VertexRef u{0,4};
    for (int quarters:{0,1,3}) {
        auto polygon=original;
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        const auto begin=start().shifted_quarters(quarters),end=at(ExactRational(1)/1000).shifted_quarters(quarters);
        const ChainKey moving{u,false},fixed{u,true};
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const auto first=sweep.state().front(moving),last=sweep.state().back(moving),other=sweep.state().front(fixed);
        const auto* first_address=&sweep.state().step(first);
        const auto* other_address=&sweep.state().step(other);
        require(topology(sweep.state(),moving).size()==3 &&
                sweep.state().step(last).first==Endpoint::at_vertex({0,10}),"terminal-merge fixture lost its last tip");
        require(sweep.next_angle()==at(0).shifted_quarters(quarters) && sweep.advance(),"terminal merge was not discovered");
        const auto& record=sweep.trace().front();
        require(record.rewrites.size()==1 && record.rewrites.front().outgoing.size()==2 &&
                record.rewrites.front().outgoing.back()==last && record.rewrites.front().incoming.size()==1 &&
                record.rewrites.front().incoming.front().oblique==EdgeRef{0,10} &&
                &sweep.state().step(first)==first_address && &sweep.state().step(other)==other_address,
                "terminal merge lost its retained oblique or rebuilt a neighboring step");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"terminal merge differs from exact geometry");
        }
        require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2 &&
                sweep.work().retired_steps==2 && sweep.work().created_steps==1,
                "terminal merge did not replace its certificates locally");
    }
}

void horizontal_endpoint_split_is_discovered() {
    for (bool oblique:{false,true}) for (int quarters:{0,1,3}) {
        Polygon polygon{{{-10,-10},{-2,-10},{-1,0},{-.5,-10},{10,15},{2,15},{0,10},
                         {-2,15},{-4,10.25},{-6,9.75},{-6,oblique ? 1.0 : -1.0},{-4.5,0},{-4,-5}}, {}};
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto begin=start().shifted_quarters(quarters),end=at(ExactRational(1)/1000).shifted_quarters(quarters);
        const auto event_angle=at(0).shifted_quarters(quarters);
        AutonomousStaircaseSweep sweep(polygon,source,begin,end);
        const auto owner=sweep.state().front(left_chain),survivor=sweep.state().back(left_chain);
        const auto* survivor_address=&sweep.state().step(survivor);
        const auto generation=sweep.state().next_generation();
        const auto right_ids=ids(sweep.state(),right_chain);
        require(sweep.next_angle()==event_angle && sweep.advance(),"horizontal first-step split was not discovered");
        const auto& record=sweep.trace().back();
        require(record.events.size()==1 && record.rewrites.size()==1,"horizontal endpoint split has extra witnesses");
        const auto* event=std::get_if<EndpointSplitEvent>(&record.events.front());
        require(event && event->step==owner && event->foot_edge==EdgeRef{0,8} && event->vertex==VertexRef{0,11},
                "horizontal split was mistaken for a secondary-ray entry or source-ray event");
        const auto& incoming=record.rewrites.front().incoming;
        require(incoming.size()==2 && incoming[0].id==generation && incoming[1].id==generation+1 &&
                incoming[0].oblique==(oblique ? std::optional<EdgeRef>(EdgeRef{0,10}) : std::nullopt) &&
                incoming[1].oblique==EdgeRef{0,11},"horizontal endpoint split misclassified its children");
        require(topology(sweep.state(),left_chain)==snapshot(polygon,false,end) &&
                topology(sweep.state(),right_chain)==snapshot(polygon,true,end) &&
                ids(sweep.state(),right_chain)==right_ids && &sweep.state().step(survivor)==survivor_address,
                "horizontal split differs from exact geometry or rebuilt an unaffected step");
        require(!sweep.next_angle() && !sweep.advance() && sweep.finished() && sweep.trace().size()==1 &&
                sweep.work().initial_frontier_builds==2 && sweep.work().retired_steps==1 &&
                sweep.work().created_steps==2 && sweep.work().helper_builds==0,
                "horizontal first-step split did not complete with local work");
    }
}

void endpoint_corner_at_cut_is_not_skipped() {
    const Polygon polygon{{{-10,-10},{-2,-10},{-1,0},{-0.5,-10},{10,15},{2,15},{0,10},
                           {-2,15},{-4,10.25},{-6,9.75},{-6,1},{-5,0},{-4,-5}}, {}};
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto begin=start(),end=at(ExactRational(1)/1000),event=at(0);
    const auto l=Endpoint::left(),b=Endpoint::at_vertex({0,2}),v=Endpoint::at_vertex({0,11}),d=Endpoint::down();
    const std::vector<StepTopology> before{{l,b,std::nullopt},{b,d,EdgeRef{0,2}}};
    const std::vector<StepTopology> after{{l,v,EdgeRef{0,10}},{v,b,EdgeRef{0,11}},{b,d,EdgeRef{0,2}}};
    const std::vector<StepTopology> opposite{{l,d,EdgeRef{0,3}}};
    require(snapshot(polygon,false,begin)==before && snapshot(polygon,false,end)==after &&
            snapshot(polygon,true,begin)==opposite && snapshot(polygon,true,end)==opposite,
            "corner fixture does not exhibit a genuine new tip with stable opposite chain");
    // At zero, L=(-5,10), b=(-1,0), so the hinge (L.X,b.Y) equals v11.
    // Both strict entry inequalities are equalities at this compound event;
    // open-root counts also exclude zero as a quadrant boundary. Its incident
    // finite edges must retain the contact, even when zero is the requested end.
    for (const auto& stop:{end,event}) {
        AutonomousStaircaseSweep sweep(polygon,source,begin,stop);
        require(sweep.next_angle()==event,"hinge/vertex contact at a cut or closed end was silently skipped");
        const auto generation=sweep.state().next_generation();
        const auto left_ids=ids(sweep.state(),left_chain),right_ids=ids(sweep.state(),right_chain);
        const auto* survivor=&sweep.state().step(left_ids.back());
        require(sweep.advance() && sweep.state().position()==event &&
                topology(sweep.state(),left_chain)==after && topology(sweep.state(),right_chain)==opposite,
                "corner entry did not produce both analytic oblique children");
        const auto& record=sweep.trace().back();
        require(record.events.size()==1 && std::holds_alternative<StepVertexContactEvent>(record.events.front()) &&
                record.rewrites.size()==1 && record.retired.size()==1 &&
                record.rewrites.front().incoming.size()==2 && sweep.state().next_generation()==generation+2,
                "corner witnesses were duplicated or applied sequentially");
        require(ids(sweep.state(),right_chain)==right_ids && &sweep.state().step(left_ids.back())==survivor &&
                sweep.work().initial_frontier_builds==2,"corner entry rebuilt unaffected geometry");
        require(!sweep.advance() && sweep.finished(),"corner entry failed to close its interval");
    }
}

void nonincident_alignment_is_applied_atomically() {
    const Polygon polygon{{{-10,-10},{-2,-10},{-1,0},{-.5,-10},{10,15},{2,15},{0,10},
                           {-2,15},{-4,11},{-6,9},{-5,7},{-5,-1},{-4,-5}}, {}};
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto begin=start(),end=at(ExactRational(1)/1000),event=at(0);
    const auto before=snapshot(polygon,false,begin),after=snapshot(polygon,false,end);
    require(after.size()==before.size()+1 && after.front().last==Endpoint::at_vertex({0,10}),
            "nonincident alignment fixture lacks its simultaneous vertex entry");
    AutonomousStaircaseSweep sweep(polygon,source,begin,end);
    const auto original_ids=ids(sweep.state(),left_chain);
    const auto* retained=&sweep.state().step(original_ids.back());
    require(sweep.next_angle()==event && sweep.advance(),"aligned support/vertex batch was not committed");
    require(topology(sweep.state(),left_chain)==after,"aligned compound lost its entering vertex");
    require(sweep.trace().back().rewrites.size()==1 && sweep.trace().back().rewrites.front().incoming.size()==2,
            "aligned compound has unexpected rewrite counts");
    require(sweep.state().live(original_ids.back()) && &sweep.state().step(original_ids.back())==retained,
            "aligned compound replaced an unaffected step");
    require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2,
            "aligned compound was replayed or reconstructed the chain");
}

void endpoint_tangency_is_a_contact_only_batch() {
    auto polygon=fixture();
    polygon.outer[1].y=4;
    (void)projectmir::detail::normalized_polygon(polygon);
    const auto begin=start(),end=at(ExactRational(1)/1000),event=at(0);
    // Support 7 is y=2x+8, u=(8,8), v1=(0,4). In the local chart,
    // foot.X-v1.X=-20t^2/(2-t): the vertex remains a tip on both open
    // sides, but the double-root contact must not disappear from the trace.
    const FixedSupportEndpointIndex index(polygon,source,{0,7},RayFootKind::left);
    const auto contact=index.at_angle(event);
    require(contact && std::any_of(contact->witnesses.begin(),contact->witnesses.end(),[](const auto& w) {
        return w.vertex==VertexRef{0,1} && w.kind==EndpointIncidenceKind::touch;
    }),"tangency fixture lost its exact secondary-ray double root");
    const auto before=snapshot(polygon,false,begin),after=snapshot(polygon,false,end);
    require(before==after && before.front().last==Endpoint::at_vertex({0,1}),
            "tangent endpoint must be retained on both open sides");
    AutonomousStaircaseSweep sweep(polygon,source,begin,end);
    const auto left_ids=ids(sweep.state(),left_chain),right_ids=ids(sweep.state(),right_chain);
    const auto generation=sweep.state().next_generation();
    std::vector<const StepSpec*> addresses;
    for (const auto id:left_ids) addresses.push_back(&sweep.state().step(id));
    require(sweep.next_angle()==event && sweep.advance(),"retained-endpoint touch was silently skipped");
    require(sweep.trace().size()==1 && sweep.trace().front().events.size()==1 &&
            sweep.trace().front().retired.empty() && sweep.trace().front().rewrites.empty(),
            "tangency changed interval topology instead of recording a contact-only batch");
    const auto* witness=std::get_if<SweepContact>(&sweep.trace().front().events.front());
    require(witness && !witness->unresolved && witness->angle==event,
            "tangency batch was not a supported explicit contact");
    require(witness->vertex==VertexRef{0,1} && witness->edge==EdgeRef{0,7} &&
            witness->foot==RayFootKind::left && sweep.trace().front().rays.empty(),
            "secondary-ray tangency lost its defining vertex, support edge or local foot role");
    check_closed_patches(polygon,source,event,sweep.trace().front().closed);
    require(sweep.trace().front().closed.size()==1 &&
            sweep.trace().front().closed.front().before_steps==std::vector<InstanceId>{left_ids.front()},
            "contact-only event reconstructed an untouched range");
    require(topology(sweep.state(),left_chain)==before && ids(sweep.state(),left_chain)==left_ids &&
            ids(sweep.state(),right_chain)==right_ids && sweep.state().next_generation()==generation,
            "contact-only batch replaced live steps or consumed generations");
    for (std::size_t i=0;i<left_ids.size();++i)
        require(&sweep.state().step(left_ids[i])==addresses[i],"contact-only batch invalidated a stable step address");
    require(!sweep.next_angle() && !sweep.advance() && sweep.finished() && sweep.state().position()==end &&
            sweep.work().initial_frontier_builds==2 && sweep.work().batches==1 && sweep.work().retired_steps==0 &&
            sweep.work().created_steps==0 && sweep.work().helper_builds==0 && sweep.queue_statistics().stale==0,
            "tangent contact was replayed or unnecessarily rebuilt a frontier");
}

void source_activation_lifecycle() {
    const Polygon original{{{-5,-4},{6,-3},{5,5},{1,4},{0,0},{-2,5},{-6,3}}, {}};
    const VertexRef u{0,4};
    (void)projectmir::detail::normalized_polygon(original);
    for (int quarters:{0,1,3}) {
        auto polygon=original;
        for (auto& p:polygon.outer) {
            for (int i=0;i<quarters;++i) p={-p.y,p.x};
            p={p.x/8+1024,p.y/8-512};
        }
        const auto begin=at(0).shifted_quarters(quarters),end=begin.shifted_quarters(4);
        const auto intervals=source_active_intervals(polygon,u,begin,end);
        require(intervals.size()==2 && intervals[0].begin==begin && intervals[1].end==end &&
                intervals[0].end==at(4).shifted_quarters(quarters) &&
                intervals[1].begin==EventAngle::at(0,3,AlgebraicRoot::rational(ExactRational(2)/5)).shifted_quarters(quarters) &&
                !intervals[0].starts_at_activation && intervals[0].ends_at_deactivation &&
                intervals[1].starts_at_activation && !intervals[1].ends_at_deactivation,
                "full-turn source activation intervals disagree with the incident-edge angles");
        const auto whole=source_active_intervals(polygon,u,intervals[0].end,intervals[0].end.shifted_quarters(4));
        require(whole.size()==1 && whole[0].begin==intervals[1].begin &&
                whole[0].end==intervals[0].end.shifted_quarters(4) &&
                whole[0].starts_at_activation && whole[0].ends_at_deactivation,
                "unclipped source tangent interval was split or lost a lifecycle boundary");
        auto ranges=intervals;
        ranges.push_back(whole.front());
        for (const auto& interval:ranges) {
            AutonomousStaircaseSweep sweep(polygon,u,interval.begin,interval.end,{true,interval.ends_at_deactivation});
            check_closed_ray_contacts(polygon,u,interval.begin,sweep.ray_contacts_at(interval.begin));
            check_closed_ray_contacts(polygon,u,interval.end,sweep.ray_contacts_at(interval.end));
            check_closed_patches(polygon,u,interval.begin,sweep.initial_closed());
            unsigned events=0;
            for (;;) {
                const auto from=sweep.state().position(),to=sweep.next_angle().value_or(interval.end);
                if (from<to) {
                    const auto sample=EventAngle::at(from.lap(),from.quadrant(),
                        AlgebraicRoot::rational(rational_chart_between(from,to)));
                    for (bool right:{false,true}) {
                        const auto local=right ? sample.shifted_quarters(1) : sample;
                        require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                            local.quadrant(),local.coordinate().rational_value())),
                            "active-interval frontier disagrees with exact open-cell geometry");
                    }
                }
                try { if (!sweep.advance()) break; }
                catch (const UnresolvedStepEvent& error) {
                    throw std::runtime_error(std::string(error.what())+" at lifecycle key "+
                        angle_string(sweep.next_angle())+", after "+std::to_string(events)+" events");
                }
                require(++events<100,"active-interval sweep replayed an event");
            }
            require(sweep.finished() && sweep.state().position()==interval.end &&
                    sweep.work().initial_frontier_builds==2,
                    "activation lifecycle failed to close or reconstructed an active chain");
            check_closed_patches(polygon,u,interval.end,sweep.terminal_closed());
            require(sweep.work().boundary_frontier_builds==4,"closed lifecycle geometry was rebuilt between boundaries");
            if (interval.ends_at_deactivation)
                require(!sweep.next_angle() && (sweep.trace().empty() || sweep.trace().back().angle<interval.end),
                        "deactivation tried to construct an inactive right-limit staircase");
        }
        const auto gap=source_active_intervals(polygon,u,intervals[0].end,intervals[1].begin);
        require(gap.empty(),"inactive source sector produced a maintained double staircase");
        const auto invalid=EventAngle::at(0,1,AlgebraicRoot::rational(ExactRational(1)/2)).shifted_quarters(quarters);
        const SourceRayIndex left(polygon,u,RayFootKind::left),down(polygon,u,RayFootKind::down);
        for (bool right:{false,true}) for (const auto* rays:{&left,&down})
            require(rays->side_at(invalid,true,right).active,"invalid-sector fixture does not have positive axis rays");
        require(!source_locally_supports_rectangle(polygon,u,invalid,true),
                "positive axis rays were mistaken for a locally supported rectangle");
        rejects<UnresolvedStepEvent>([&] { AutonomousStaircaseSweep rejected(polygon,u,invalid,
            EventAngle::at(0,1,AlgebraicRoot::rational(ExactRational(3)/4)).shifted_quarters(quarters),{true,false}); },
            "double staircase initialized in the excluded local wedge");
    }
}

void simultaneous_step_batches() {
    // Whole source sweeps, not hand-scheduled planner calls. Reflection
    // reverses time and exchanges the two directed chains: merge runs become
    // simultaneous entries. Counts exercise transitive overlap in a batch.
    for (std::size_t count:{3u,6u}) for (bool reflect:{false,true}) for (int quarter:{0,1}) {
        const double height=2.0*count-1;
        Polygon polygon{{{-10,-10},{1,0},{10,-10},{10,height+5},{2,height+2},{-11,height+5}}, {}};
        for (std::size_t i=0;i<count;++i) {
            polygon.outer.push_back({-3,height-2*i});
            if (i+1<count) polygon.outer.push_back({-10,height-2*i-1});
        }
        VertexRef u{0,4};
        if (reflect) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
            u.vertex=polygon.outer.size()-1-u.vertex;
        }
        for (auto& p:polygon.outer) {
            if (quarter) p={-p.y,p.x};
            p={p.x/8+1024,p.y/8-512};
        }
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto begin=start().shifted_quarters(quarter),end=at(ExactRational(1)/1000).shifted_quarters(quarter);
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        require(sweep.next_angle()==at(0).shifted_quarters(quarter),"simultaneous run lost its exact event time");
        std::map<InstanceId,const StepSpec*> addresses;
        for (bool right:{false,true}) for (const auto id:ids(sweep.state(),{u,right}))
            addresses.emplace(id,&sweep.state().step(id));
        require(sweep.advance(),"simultaneous run was not applied");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"simultaneous run differs from exact after topology");
        }
        std::set<InstanceId> retired;
        for (const auto& step:sweep.trace().back().retired) retired.insert(step.id);
        std::size_t preserved=0;
        for (const auto& entry:addresses) if (!retired.count(entry.first)) {
            require(sweep.state().live(entry.first) && &sweep.state().step(entry.first)==entry.second,
                    "simultaneous batch replaced an unaffected step");
            ++preserved;
        }
        require(preserved>0 && sweep.work().initial_frontier_builds==2,
                "simultaneous batch reconstructed every step");
        require(sweep.trace().back().events.size()>=count-1 && !sweep.advance() && sweep.finished(),
                "run witnesses were lost or replayed after the atomic update");
    }

    // (a,b) merges exactly when (b,c) splits at v. Sequentially applying
    // either certificate would retire a dependency needed by the other.
    const Polygon polygon{{{-10,-10},{2,1},{10,-10},{10,10},{4,7},{-11,10},
                           {-3,5},{-10,4},{-3,3},{-10,2},{0,1},{-1,0},{-10,-1}}, {}};
    (void)projectmir::detail::normalized_polygon(polygon);
    const VertexRef u{0,4}; const ChainKey chain{u,false};
    const auto end=at(ExactRational(1)/1000);
    AutonomousStaircaseSweep sweep(polygon,u,start(),end);
    const auto owner=sweep.state().step_from_vertex(chain,{0,6});
    require(owner && sweep.state().successor(*owner),"mixed fixture lacks its two-step before range");
    CompoundStepWitness range{chain,{*owner,*sweep.state().successor(*owner)},{},{}};
    const auto generation=sweep.state().next_generation();
    const auto scanned=compound_detail::complete_boundary_patch(polygon,sweep.state(),range,at(0),{},{});
    require(scanned==polygon.outer.size() && range.complete_boundary_features,
            "stable compound boundary query was incomplete");
    // With no supplied incidence vertex/edge list, the bounded query must
    // still recover the entering tip and its finite support. This verifies
    // that update geometry does not rely on every simultaneous certificate.
    const auto prepared=plan_compound_step_event(polygon,sweep.state(),range,at(0),{},{},generation);
    require(prepared && prepared->incoming.size()==2 &&
            prepared->incoming.front().last==Endpoint::at_vertex({0,10}) &&
            prepared->incoming.front().oblique==EdgeRef{0,9} &&
            sweep.state().next_generation()==generation,
            "witness-independent compound patch lost a support or changed live state");
    require(sweep.next_angle()==at(0) && sweep.advance(),"mixed merge/split was not committed");
    require(topology(sweep.state(),chain)==step_topology(exact_staircase(polygon,u,0,ExactRational(1)/1000)),
            "mixed merge/split disagrees with exact after geometry");
    const auto& record=sweep.trace().back();
    const auto change=std::find_if(record.rewrites.begin(),record.rewrites.end(),[](const auto& rewrite) {
        return !rewrite.chain.right && rewrite.incoming.front().first==Endpoint::at_vertex({0,6});
    });
    require(record.events.size()>=2 && change!=record.rewrites.end() && change->outgoing.size()==2 &&
            change->incoming.size()==2 && change->kind==TransitionKind::compound,
            "overlapping changes did not become one bounded rewrite");
    const auto& children=change->incoming;
    require(children.front().first==Endpoint::at_vertex({0,6}) && children.front().last==Endpoint::at_vertex({0,10}) &&
            children.front().oblique==EdgeRef{0,9} && children.back().last==Endpoint::at_vertex({0,1}),
            "mixed event failed its hand-derived extremal/support result");
    require(!sweep.advance() && sweep.finished() && sweep.work().initial_frontier_builds==2,
            "mixed event rebuilt a staircase or failed to close");
}

void changing_range_closure() {
    // Seed deliberately too-small ranges around a simultaneous merge/split.
    // The independent after snapshot decides which old anchors survive. A
    // reflected fixture exercises loss of the opposite range endpoint.
    const Polygon base{{{-10,-10},{2,1},{10,-10},{10,10},{4,7},{-11,10},
                        {-3,5},{-10,4},{-3,3},{-10,2},{0,1},{-1,0},{-10,-1}}, {}};
    std::size_t expanded=0;
    for (bool reflected:{false,true}) for (bool rotated:{false,true}) {
        auto polygon=base;
        VertexRef u{0,4};
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
            u.vertex=polygon.outer.size()-1-u.vertex;
        }
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            p={p.x/8+1024,p.y/8-512};
        }
        const auto event=rotated ? at(ExactRational(4)/3) : at(0);
        const auto begin=rotated ? at(ExactRational(4)/3-ExactRational(1)/10000) : start();
        const auto end=rotated ? at(ExactRational(4)/3+ExactRational(1)/10000) : at(ExactRational(1)/1000);
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const ChainKey chain{u,reflected};
        const auto before=ids(sweep.state(),chain);
        const auto local=chain.right ? end.shifted_quarters(1) : end;
        const auto after=step_topology(exact_staircase(polygon,u,local.quadrant(),local.coordinate().rational_value()));
        auto survives=[&](Endpoint e) {
            return e.kind!=EndpointKind::vertex || std::any_of(after.begin(),after.end(),[&](const auto& s) {
                return s.first==e || s.last==e;
            });
        };
        for (std::size_t seed=0;seed<before.size();++seed) {
            std::size_t first=seed,last=seed;
            while (!survives(sweep.state().step(before[first]).first)) {
                require(first>0,"snapshot has a lost foot endpoint"); --first;
            }
            while (!survives(sweep.state().step(before[last]).last)) {
                require(last+1<before.size(),"snapshot has a lost terminal foot"); ++last;
            }
            CompoundStepWitness range{chain,{before[seed]},{},{}};
            std::size_t tests=0;
            const auto added=compound_detail::close_changing_range(polygon,sweep.state(),range,event,tests);
            require(range.outgoing==std::vector<InstanceId>(before.begin()+first,before.begin()+last+1) &&
                    added==last-first,"range closure disagrees with independent surviving extrema");
            require(compound_detail::close_changing_range(polygon,sweep.state(),range,event,tests)==0,
                    "changing range did not reach a fixed point");
            expanded+=added;
        }
        require(ids(sweep.state(),chain)==before && sweep.next_angle()==event,
                "range closure mutated live topology or consumed the event");
    }
    require(expanded>=4,"range closure did not exercise either endpoint loss");
}

void compound_symmetries_and_failed_plans() {
    const Polygon base{{{-10,-10},{-2,-10},{-1,0},{-.5,-10},{10,15},{2,15},{0,10},
                        {-2,15},{-4,10.25},{-6,9.75},{-6,1},{-5,0},{-4,-5}}, {}};
    // Reverse time through reflection, exchange both directed chain roles,
    // move the event away from a chart cut, and scale/translate exactly.
    for (bool reflected:{false,true}) for (bool rotated:{false,true}) {
        auto polygon=base;
        VertexRef u=source;
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
            u.vertex=polygon.outer.size()-1-u.vertex;
        }
        for (auto& p:polygon.outer) {
            if (rotated) p={3*p.x-4*p.y,4*p.x+3*p.y};
            p={p.x/8+1024,p.y/8-512};
        }
        const auto angle=rotated ? at(ExactRational(4)/3) : at(0);
        const auto begin=rotated ? at(ExactRational(4)/3-ExactRational(1)/10000) : start();
        const auto end=rotated ? at(ExactRational(4)/3+ExactRational(1)/10000) : at(ExactRational(1)/1000);
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        require(sweep.next_angle()==angle,"transformed compound event has the wrong exact key");
        const auto old_ids=ids(sweep.state(),{u,reflected});
        const auto old_topology=topology(sweep.state(),{u,reflected});
        const auto fresh=sweep.state().next_generation();
        const auto queued=queue_snapshot(sweep.queue_statistics());
        // Invalid range and before-support witnesses must not consume any of
        // the live queue or alter the caller's immutable before-state.
        CompoundStepWitness bad{{u,reflected},{old_ids.front(),old_ids.front()},{},{}};
        rejects<std::invalid_argument>([&] {
            (void)plan_compound_step_event(polygon,sweep.state(),bad,angle,{},{},fresh);
        },"nonconsecutive compound range was accepted");
        require(ids(sweep.state(),{u,reflected})==old_ids && topology(sweep.state(),{u,reflected})==old_topology &&
                sweep.state().next_generation()==fresh && queue_snapshot(sweep.queue_statistics())==queued &&
                sweep.next_angle()==angle,"failed compound planning consumed state or certificates");
        require(sweep.advance(),"transformed compound event did not advance");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"compound time reversal lost a tip or oblique");
        }
        require(sweep.work().compound_patches==1 && sweep.work().compound_old_steps==(reflected ? 2u : 1u) &&
                sweep.work().compound_edges<=12 && sweep.work().initial_frontier_builds==2,
                "compound planning scanned beyond its bounded local feature neighborhood");
        require(sweep.work().step_patch_queries==1 && sweep.work().step_patch_edges_tested==polygon.outer.size(),
                "stable compound event did not query its complete boundary range exactly once");
        require(!sweep.advance() && sweep.finished(),"transformed compound event was replayed");
    }
}

void simultaneous_ray_batches() {
    auto verify=[](Polygon polygon,VertexRef u,bool reflected,int quarter) {
        if (reflected) {
            for (auto& p:polygon.outer) p.x=-p.x;
            std::reverse(polygon.outer.begin(),polygon.outer.end());
            u.vertex=polygon.outer.size()-1-u.vertex;
        }
        for (auto& p:polygon.outer) {
            for (int i=0;i<quarter;++i) p={-p.y,p.x};
            p={p.x/8+1024,p.y/8-512};
        }
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto begin=start().shifted_quarters(quarter),end=at(ExactRational(1)/1000).shifted_quarters(quarter);
        AutonomousStaircaseSweep sweep(polygon,u,begin,end);
        const auto angle=at(0).shifted_quarters(quarter);
        require(sweep.next_angle()==angle && sweep.advance(),"simultaneous ray batch did not advance atomically");
        for (bool right:{false,true}) {
            const auto local=right ? end.shifted_quarters(1) : end;
            require(topology(sweep.state(),{u,right})==step_topology(exact_staircase(polygon,u,
                local.quadrant(),local.coordinate().rational_value())),"simultaneous ray patch has wrong after geometry");
        }
        const auto& work=sweep.work();
        require(work.ray_patch_queries>0 && work.ray_patch_edges_tested==work.ray_patch_queries*polygon.outer.size() &&
                work.initial_frontier_builds==2,"ray compound did not account for its boundary queries");
        require(sweep.trace().back().events.size()>=2 && !sweep.advance() && sweep.finished(),
                "simultaneous rays lost witnesses or left an unprocessed same-time event");
    };
    // Two continuous owners change at q=(0,8) and v=(8,-2). The slope
    // choices independently remove a left tip, preserve an oblique and add
    // a down tip. Reflection exchanges chain roles and reverses the changes.
    for (bool tip:{false,true}) for (bool oblique:{false,true}) for (bool down_tip:{false,true})
      for (bool reflected:{false,true}) for (int quarter:{0,1}) {
        const Polygon polygon{{{oblique ? 2.0 : -2.0,-5},{8,-2},{12,down_tip ? -4.0 : 0.0},
                               {14,14},{8,8},{tip ? -2.0 : 2.0,12},{0,8}}, {}};
        verify(polygon,{0,4},reflected,quarter);
    }
    // Two discontinuous first-exit changes. The isolated ray kernels retain
    // their rejection tests; the autonomous planner supplies a complete
    // common range and the newly exposed boundary features instead.
    const Polygon jumps{{{-24,-20},{20,-21},{20,-4},{0,0},{20,4},{20,15},
                          {4,15},{0,10},{-8,15},{-15,10},{-20,15}}, {}};
    for (bool reflected:{false,true}) for (int quarter:{0,1}) verify(jumps,{0,7},reflected,quarter);
    // A flat boundary segment supplies two visible left-ray witnesses at the
    // same key. Treating vertex count >1 as an error used to stop this case.
    const Polygon aligned{{{-2,-5},{8,-2},{12,-4},{14,14},{8,8},{2,12},{0,8},{-4,8}}, {}};
    for (bool reflected:{false,true}) verify(aligned,{0,4},reflected,0);
}

// Deliberately independent of discover()'s visibility, support and entry/loss
// filters. Until the FIRST omitted change, the live endpoint formulas are the
// correct ones. Partition at every vertex ordering, endpoint/vertex crossing,
// hinge/edge incidence and support pole; testing every open cell therefore
// cannot jump over a short-lived topology and land back on the old topology.
// This is a test oracle, not a production event catalogue or a coverage proof
// for closed/event-only contacts. Static snapshots share the frontier primitive.
std::set<EventAngle> gap_partition(const Polygon& polygon,VertexRef u,
                                  const MovingStaircaseState& state,const EventAngle& end) {
    using namespace germ_detail;
    const auto begin=state.position();
    auto subtract=[](const Polynomial& a,const Polynomial& b) { return add(a,b,true); };
    std::set<EventAngle> result{begin,end};
    const SourceRayIndex left(polygon,u,RayFootKind::left),down(polygon,u,RayFootKind::down);
    auto insert=[&](EventAngle local,bool right) {
        if (right) local=local.shifted_quarters(-1);
        for (auto lap=begin.lap()-1;lap<=end.lap()+1;++lap) {
            const auto angle=local.shifted_quarters(4*lap);
            if (begin<angle && angle<end) result.insert(angle);
        }
    };
    for (bool right:{false,true}) {
        for (const auto* rays:{&left,&down})
            for (const auto& moment:rays->moments()) insert(moment.angle,right);
        const auto l=*left.side_at(begin,true,right).edge,d=*down.side_at(begin,true,right).edge;
        for (unsigned quadrant=0;quadrant<4;++quadrant) {
            insert(EventAngle::cut(0,quadrant),right);
            auto roots=[&](Polynomial polynomial) {
                trim(polynomial);
                if (polynomial.empty()) return; // Persistent equality has no isolated cut.
                for (const auto& root:AlgebraicRoot::real_roots(std::move(polynomial)))
                    if (root>=AlgebraicRoot::rational(0)) insert(EventAngle::at(0,quadrant,root),right);
            };
            struct Point { Polynomial x,y,w; };
            auto point=[](const endpoint_detail::ChartPoint& p) {
                return Point{{p.x.begin(),p.x.end()},{p.y.begin(),p.y.end()},{p.w.begin(),p.w.end()}};
            };
            std::vector<Point> vertices;
            for (const auto& v:polygon.outer) vertices.push_back(point(endpoint_detail::chart_point(v,quadrant)));
            for (std::size_t i=0;i<vertices.size();++i) for (std::size_t j=0;j<i;++j) {
                roots(subtract(vertices[i].x,vertices[j].x));
                roots(subtract(vertices[i].y,vertices[j].y));
            }
            const auto lf=point(endpoint_detail::foot_chart_point(polygon,u,l,quadrant,true));
            const auto df=point(endpoint_detail::foot_chart_point(polygon,u,d,quadrant,false));
            for (const auto& foot:{lf,df}) {
                roots(foot.w);
                for (const auto& v:vertices) {
                    roots(subtract(foot.x,multiply(v.x,foot.w)));
                    roots(subtract(foot.y,multiply(v.y,foot.w)));
                }
            }
            for (const auto id:ids(state,{u,right})) {
                const auto& step=state.step(id);
                const bool two_feet=step.first.kind==EndpointKind::left_foot && step.last.kind==EndpointKind::down_foot;
                const auto a=step.first.kind==EndpointKind::left_foot ? lf : vertices.at(step.first.vertex.vertex);
                const auto b=step.last.kind==EndpointKind::down_foot ? df : vertices.at(step.last.vertex.vertex);
                for (std::size_t i=0;i<vertices.size();++i) {
                    const auto& p=vertices[i]; const auto& q=vertices[(i+1)%vertices.size()];
                    const auto dx=subtract(q.x,p.x),dy=subtract(q.y,p.y);
                    const auto hx=subtract(a.x,multiply(p.x,a.w)),hy=subtract(b.y,multiply(p.y,b.w));
                    auto incidence=subtract(multiply(multiply(dx,hy),a.w),multiply(multiply(dy,hx),b.w));
                    if (two_feet) {
                        // Derive from homogeneous coordinates, independently of
                        // the production fixed-frame two-foot quadratic formula.
                        auto division=polynomial_detail::divide(std::move(incidence),{1,0,1});
                        require(division.second.empty(),"two-foot hinge did not cancel the rotation norm");
                        incidence=std::move(division.first);
                    }
                    roots(std::move(incidence));
                }
            }
        }
    }
    return result;
}

void all_source_interval_audit() {
    std::vector<Polygon> polygons{
        fixture(),
        {{{7,0},{2,2},{0,9},{-3,2},{-8,0},{-2,-3},{0,-7},{3,-2}},{}},
        {{{0,0},{6,0},{6,2},{10,2},{10,0},{16,0},{16,8},{10,8},{10,6},{6,6},{6,8},{0,8}},{}},
        {{{-10,-10},{2,1},{10,-10},{10,10},{4,7},{-11,10},
          {-3,5},{-10,4},{-3,3},{-10,2},{0,1},{-1,0},{-10,-1}},{}},
        {{{-24,-20},{20,-21},{20,-4},{0,0},{20,4},{20,15},
          {4,15},{0,10},{-8,15},{-15,10},{-20,15}},{}},
        {{{-2,-5},{8,-2},{12,-4},{14,14},{8,8},{2,12},{0,8},{-4,8}},{}},
        {{{0,0},{10,0},{10,10},{2,10},{2,4},{6,4},
          {6,6},{4,6},{4,8},{8,8},{8,2},{0,2}},{}},
    };
    // Shear the spiral without changing its topology: narrow occluded passages
    // then have oblique supports and unrelated ray/step event angles.
    const auto spiral=polygons.back();
    for (int shear:{1,3}) {
        auto skewed=spiral;
        for (auto& p:skewed.outer) p={p.x+shear*p.y,p.y+p.x/4};
        polygons.push_back(std::move(skewed));
    }
    // Deterministic integer-coordinate radial polygons. Distinct angular
    // sectors ensure simplicity; alternating radii exercise many reflex
    // sources without relying on a hand-selected event sequence.
    const std::vector<projectmir::Ring> directions{
        {{1,0},{1,1},{0,1},{-1,1},{-1,0},{-1,-1},{0,-1},{1,-1}},
        {{1,0},{2,1},{1,2},{0,1},{-1,2},{-2,1},{-1,0},{-2,-1},{-1,-2},{0,-1},{1,-2},{2,-1}}
    };
    std::uint32_t seed=20261022;
    for (const auto& ring:directions) for (unsigned variant=0;variant<4;++variant) {
        Polygon polygon;
        for (std::size_t i=0;i<ring.size();++i) {
            seed=1664525u*seed+1013904223u;
            const double radius=(i%2 ? 2 : 7)+(seed>>16)%4;
            polygon.outer.push_back({radius*ring[i].x,radius*ring[i].y});
        }
        polygons.push_back(std::move(polygon));
    }
    std::size_t sources=0,intervals=0,batches=0,cells=0,checks=0,repairs=0,expansions=0;
    for (std::size_t family=0;family<polygons.size();++family) {
        const auto& polygon=polygons[family];
        (void)projectmir::detail::normalized_polygon(polygon);
        for (std::size_t i=0;i<polygon.outer.size();++i) {
            const VertexRef u{0,i};
            const auto active=source_active_intervals(polygon,u,at(0),at(0).shifted_quarters(4));
            if (active.empty()) continue;
            const SourceRayIndex left(polygon,u,RayFootKind::left),down(polygon,u,RayFootKind::down);
            ++sources;
            for (const auto& interval:active) {
                ++intervals;
                std::optional<EventAngle> pending;
                try {
                    AutonomousStaircaseSweep sweep(polygon,u,interval.begin,interval.end,{true,interval.ends_at_deactivation});
                    unsigned count=0;
                    for (;;) {
                        pending=sweep.next_angle();
                        const auto from=sweep.state().position(),to=pending.value_or(interval.end);
                        if (from<to) {
                            const auto partition=gap_partition(polygon,u,sweep.state(),to);
                            for (auto a=partition.begin(),b=std::next(a);b!=partition.end();++a,++b) {
                                if (*a!=from) check_no_unreported_contact(polygon,u,sweep.state(),*a,left,down);
                                ++cells;
                                const auto sample=EventAngle::at(a->lap(),a->quadrant(),
                                    AlgebraicRoot::rational(rational_chart_between(*a,*b)));
                                for (bool right:{false,true}) {
                                    const auto local=right ? sample.shifted_quarters(1) : sample;
                                    const auto actual=topology(sweep.state(),{u,right});
                                    const auto expected=step_topology(exact_staircase(polygon,u,local.quadrant(),local.coordinate().rational_value()));
                                    if (actual!=expected) {
                                        std::ostringstream error;
                                        error<<"open-cell mismatch, right="<<right<<", from="<<angle_string(from)
                                             <<", sample="<<angle_string(sample)<<", batches="<<count<<"; actual ";
                                        for (const auto& s:actual) append_step(error,{0,s.first,s.last,s.oblique});
                                        error<<" expected ";
                                        for (const auto& s:expected) append_step(error,{0,s.first,s.last,s.oblique});
                                        throw std::runtime_error(error.str());
                                    }
                                }
                            }
                        }
                        if (!sweep.advance()) break;
                        const auto& record=sweep.trace().back();
                        check_closed_ray_contacts(polygon,u,record.angle,record.rays);
                        check_closed_patches(polygon,u,record.angle,record.closed);
                        for (const auto& event:record.events) if (const auto* contact=std::get_if<SweepContact>(&event)) {
                            require(!contact->unresolved,"committed an unresolved contact");
                            if (contact->repair) ++repairs;
                            if (!contact->vertex && !contact->edge)
                                require(contact->foot && std::any_of(record.rays.begin(),record.rays.end(),[&](const auto& ray) {
                                    return ray.chain.source==contact->chain.source && ray.chain.right==contact->chain.right &&
                                           ray.foot==*contact->foot;
                                }),"contact-only event has neither a feature nor closed ray geometry");
                        }
                        ++batches;
                        require(++count<200,"source sweep repeated an event");
                    }
                    require(sweep.finished() && sweep.work().initial_frontier_builds==2,
                            "source sweep reconstructed its full frontier or did not finish");
                    checks+=sweep.work().completeness_checks;
                    expansions+=sweep.work().range_expanded_steps;
                } catch (const std::exception& error) {
                    throw std::runtime_error("family "+std::to_string(family)+", source "+std::to_string(i)+
                        ", next "+angle_string(pending)+": "+error.what());
                }
            }
        }
    }
    require(sources>=10 && intervals>=sources && batches>=30,"all-source audit failed to exercise complete source lifecycles");
    require(cells>300,"root-partition audit collapsed to one sample per queued interval");
    require(checks>100 && expansions>0,"full-turn audit did not exercise validity certificates and range closure");
    std::cout<<"root-partition audit: "<<polygons.size()<<" polygons, "<<sources<<" reflex sources, "
             <<intervals<<" active intervals, "<<batches<<" batches, "<<cells<<" open cells, "
             <<checks<<" validity checks, "<<repairs<<" committed repair witnesses, "<<expansions<<" absorbed steps\n";
}

void collapsing_support_contact_regressions() {
    {
        const auto polygon=fixture(); const VertexRef u{0,3}; const ChainKey chain{u,true};
        auto angle=[](ExactRational t) { return EventAngle::at(0,2,AlgebraicRoot::rational(std::move(t))); };
        AutonomousStaircaseSweep sweep(polygon,u,angle(ExactRational(199)/100),angle(ExactRational(201)/100));
        const auto before=ids(sweep.state(),chain);
        require(before.size()==2 && sweep.state().step(before.front()).oblique==EdgeRef{0,7},
                "own-foot corner regression lacks its before oblique");
        // In the right chain's local chart at t=2, L=(-8,7), b1=(-3,6)
        // and vertex 8=(-8,6). The foot edge is vertical and its endpoint is
        // precisely the hinge. Vertex 8 remains hidden after the crossing.
        require(sweep.next_angle()==angle(2) && sweep.advance(),"own-foot support corner was not discovered");
        require(topology(sweep.state(),chain)==std::vector<StepTopology>{
            {Endpoint::left(),Endpoint::at_vertex({0,1}),{}},
            {Endpoint::at_vertex({0,1}),Endpoint::down(),EdgeRef{0,1}}} && sweep.state().live(before.back()),
            "own-foot corner failed its analytic after topology or changed the retained suffix");
        require(!sweep.advance() && sweep.finished(),"own-foot corner replayed its key");
    }
    {
        const Polygon polygon{{{7,0},{2,2},{0,9},{-3,2},{-8,0},{-2,-3},{0,-7},{3,-2}}, {}};
        const VertexRef u{0,1}; const ChainKey chain{u,true};
        auto angle=[](ExactRational t) { return EventAngle::at(0,3,AlgebraicRoot::rational(std::move(t))); };
        AutonomousStaircaseSweep sweep(polygon,u,angle(ExactRational(49)/100),angle(ExactRational(51)/100));
        const auto before=ids(sweep.state(),chain);
        require(before.size()==2 && sweep.state().step(before.back()).oblique==EdgeRef{0,5},
                "opposite support regression lacks its old oblique");
        // At t=1/2, edge 5 is vertical while the down-foot support, edge 7,
        // is horizontal. v7 enters at that same key as edge 5 disappears.
        require(sweep.next_angle()==angle(ExactRational(1)/2) && sweep.advance(),"opposite aligned supports were skipped");
        require(topology(sweep.state(),chain)==std::vector<StepTopology>{
            {Endpoint::left(),Endpoint::at_vertex({0,5}),EdgeRef{0,4}},
            {Endpoint::at_vertex({0,5}),Endpoint::at_vertex({0,7}),{}},
            {Endpoint::at_vertex({0,7}),Endpoint::down(),EdgeRef{0,7}}} && sweep.state().live(before.front()),
            "aligned oblique filtering lost the incoming tip/edge or replaced the prefix");
        const auto event=angle(ExactRational(1)/2);
        const SourceRayIndex left(polygon,u,RayFootKind::left),down(polygon,u,RayFootKind::down);
        const auto l=*left.side_at(event,true,true).edge,d=*down.side_at(event,true,true).edge;
        std::size_t edge_tests=0;
        ChainRewrite proposed{chain,TransitionKind::ray,{},
            {{1,Endpoint::at_vertex({0,5}),Endpoint::at_vertex({0,7}),{}},
             {2,Endpoint::at_vertex({0,7}),Endpoint::down(),EdgeRef{0,7}}}};
        require(compound_detail::ray_proposal_feasible(polygon,proposed,event,l,d,edge_tests) &&
                edge_tests==2*polygon.outer.size(),"exact ray validation rejected the analytically feasible step union");
        proposed.incoming={{1,Endpoint::at_vertex({0,5}),Endpoint::down(),{}}};
        require(!compound_detail::ray_proposal_feasible(polygon,proposed,event,l,d,edge_tests),
                "exact ray validation accepted a region containing the missed vertex/edge");
        require(!sweep.advance() && sweep.finished(),"aligned support batch replayed its key");
    }
}

void double_staircase_alignment_preserves_both_chains() {
    const Polygon original{{{-10,-10},{0,3},{3,-10},{16,-11},{10,3},{16,14},{8,8},{2,12},{-4,4}}, {}};
    // q=v1 and v=v4 have equal global height at theta=0. Each remains a
    // reflex tip on its own chain. f(q) changes even though neither staircase
    // changes topology. Quarter turns exercise directed chart boundaries.
    for (int quarters:{0,1,3}) {
        auto polygon=original;
        for (auto& p:polygon.outer) for (int i=0;i<quarters;++i) p={-p.y,p.x};
        (void)projectmir::detail::normalized_polygon(polygon);
        const auto begin=start().shifted_quarters(quarters),event=at(0).shifted_quarters(quarters),
                   end=at(ExactRational(1)/1000).shifted_quarters(quarters);
        AutonomousStaircaseSweep sweep(polygon,source,begin,end);
        const auto left_ids=ids(sweep.state(),left_chain),right_ids=ids(sweep.state(),right_chain);
        const auto generation=sweep.state().next_generation();
        std::size_t visits=0;
        const auto before=sweep.f({0,1},true,&visits);
        require(before && before->upper==Endpoint::at_vertex({0,4}) && before->upper_is_tip && visits<=8,
                "paper f(q) did not select the right tip before the alignment");
        require(sweep.next_angle()==event && sweep.advance(),"double-staircase event was skipped between local step events");
        const auto& record=sweep.trace().back();
        require(record.events.empty() && record.rewrites.empty() && record.retired.empty() && record.rays.empty() &&
                !record.alignments.empty() && record.closed.size()==2,
                "alignment-only event changed a staircase or lost its two closed contact ranges");
        require(std::any_of(record.alignments.begin(),record.alignments.end(),[](const auto& pair) {
            return pair.first==VertexRef{0,1} && pair.second==VertexRef{0,4};
        }),"double-staircase alignment lost the defining visible pair");
        require(ids(sweep.state(),left_chain)==left_ids && ids(sweep.state(),right_chain)==right_ids &&
                sweep.state().next_generation()==generation,"double event retired live steps or consumed generations");
        visits=0;
        const auto after=sweep.f({0,1},true,&visits),at_before=sweep.f({0,1},false);
        require(after && after->upper==Endpoint::down() && !after->upper_is_tip && at_before && at_before->upper==before->upper && visits<=8,
                "f(q) did not distinguish exact before/after alignment ownership");
        check_closed_patches(polygon,source,event,record.closed);
        require(!sweep.advance() && sweep.finished() && sweep.work().created_steps==0 &&
                sweep.work().retired_steps==0 && sweep.queue_statistics().stale==0,
                "double-staircase event replayed or disrupted a step certificate");
    }
    for (bool before_end:{false,true}) {
        AutonomousStaircaseSweep sweep(original,source,start(),at(0),{false,before_end});
        require(sweep.next_angle()==(before_end ? std::nullopt : std::optional<EventAngle>{at(0)}),
                "double event ignored the requested closed/open endpoint convention");
        if (!before_end) require(sweep.advance(),"double event exactly at a closed end was dropped");
        require(!sweep.advance() && sweep.finished() && sweep.trace().size()==(before_end ? 0u : 1u),
                "double event at the interval end was replayed or incorrectly included");
        check_closed_patches(original,source,at(0),sweep.terminal_closed());
    }
    // Retain the same pair when it coincides with the left tip's loss and
    // an unrelated bottom-edge alignment. The geometric before-state, pair
    // witnesses and closed contacts belong to ONE atomic event batch.
    const Polygon coincident{{{-10,-10},{0,3},{3,-10},{16,-10},{10,3},{16,14},{8,8},{2,12},{-2,4}}, {}};
    AutonomousStaircaseSweep sweep(coincident,source,start(),at(ExactRational(1)/1000));
    require(sweep.state().step_from_vertex(left_chain,{0,1}) && sweep.next_angle()==at(0) && sweep.advance(),
            "coincident tip loss and double event were not scheduled atomically");
    const auto& record=sweep.trace().back();
    require(!record.events.empty() && !record.rewrites.empty() && !sweep.state().step_from_vertex(left_chain,{0,1}) &&
            std::any_of(record.alignments.begin(),record.alignments.end(),[](const auto& pair) {
                return pair.first==VertexRef{0,1} && pair.second==VertexRef{0,4};
            }),"retiring tip's double-staircase witness was discarded or processed after its retirement");
    check_closed_patches(coincident,source,at(0),record.closed);
    require(!sweep.advance() && sweep.finished(),"coincident alignment was replayed as a second batch");

    // A convex polygon vertex can separate two oblique frontier links. It is
    // an extremal endpoint, but cannot supply a reflex side contact. Keep its
    // crossing in the queue and identify that distinction in the query result.
    const Polygon convex_upper{{{-10,-10},{0,3},{3,-10},{5,-11},{12,3},{16,14},{8,8},{2,12},{-4,4}}, {}};
    AutonomousStaircaseSweep convex(convex_upper,source,start(),at(ExactRational(1)/1000));
    const auto upper=convex.f({0,1});
    require(upper && upper->upper==Endpoint::at_vertex({0,4}) && !upper->upper_is_tip,
            "convex upper endpoint was incorrectly advertised as a reflex side contact");
    const auto convex_generation=convex.state().next_generation();
    require(convex.next_angle()==at(0) && convex.advance() && convex.trace().back().events.empty() &&
            convex.trace().back().rewrites.empty() && !convex.trace().back().alignments.empty(),
            "convex frontier endpoint crossing was dropped from the double-staircase queue");
    require(convex.f({0,1})->upper==Endpoint::down() && convex.state().next_generation()==convex_generation &&
            !convex.advance(),"convex endpoint alignment changed geometry or failed to advance the opposite step");
}

void closed_two_ray_extension_is_not_a_limit() {
    const Polygon polygon{{{-24,-20},{20,-21},{20,-4},{0,0},{20,4},{20,15},
                            {4,15},{0,10},{-8,15},{-15,10},{-20,15}}, {}};
    const VertexRef u{0,7};
    AutonomousStaircaseSweep sweep(polygon,u,start(),at(ExactRational(1)/1000));
    require(sweep.next_angle()==at(0) && sweep.advance(),"simultaneous tangent rays were not scheduled");
    const auto& record=sweep.trace().back();
    const auto patch=std::find_if(record.closed.begin(),record.closed.end(),[](const auto& item) { return !item.chain.right; });
    require(patch!=record.closed.end() && patch->first==Endpoint::left() && patch->last==Endpoint::down(),
            "two-ray event lost its connected closed frontier");
    // At theta=0 both rays continue past tangent reflex vertices. The left
    // ray exits edge 10 at (-144/7,10); the down ray exits edge 0 at (0,-226/11).
    // Before, the left ray stops near v9=(-15,10); after, the down ray stops
    // near v3=(0,0). Thus neither open limit admits the rectangle [-20,0] x
    // [-20,10], although that rectangle is feasible exactly at this event.
    require(patch->nodes.front().point.x==QuadraticValue(ExactRational(-144)/7) &&
            patch->nodes.front().point.y==10 && patch->nodes.back().point.x==0 &&
            patch->nodes.back().point.y==QuadraticValue(ExactRational(-226)/11),
            "closed frontier was approximated by one of its open-side limits");
    require(algebraic_rectangle_contained(polygon,{at(0),-20,0,-20,10}),
            "analytic event-only anchored rectangle is not feasible");
    const SourceRayIndex left(polygon,u,RayFootKind::left),down(polygon,u,RayFootKind::down);
    const auto l=left.at_angle(at(0)),d=down.at_angle(at(0));
    require(l && d && compound_detail::foot_limit(polygon,u,*l->before.edge,at(0),true).x==-15 &&
            compound_detail::foot_limit(polygon,u,*d->after.edge,at(0),false).y==0,
            "fixture does not exclude the rectangle from both limiting staircases");
    check_closed_patches(polygon,u,at(0),record.closed);
    require(!sweep.advance() && sweep.work().initial_frontier_builds==2 &&
            sweep.work().boundary_frontier_builds==4,"closed event rebuilt a full open staircase");
}

void initialization_and_interval_contract() {
    const auto polygon=fixture();
    rejects<std::invalid_argument>([&] { AutonomousStaircaseSweep s(polygon,source,start(),start()); },"empty interval accepted");
    rejects<std::invalid_argument>([&] { AutonomousStaircaseSweep s(polygon,source,finish(),start()); },"backwards interval accepted");
    rejects<std::invalid_argument>([&] { AutonomousStaircaseSweep s(polygon,source,start(),start().shifted_quarters(5)); },
                                   "more than one directed turn accepted");
    // sqrt(2)/100 is inside the interval but not a rational initial chart.
    const auto genuinely_irrational=EventAngle::at(0,0,AlgebraicRoot::quadratic(10000,0,-2,RootBranch::upper));
    rejects<std::invalid_argument>([&] { AutonomousStaircaseSweep s(polygon,source,genuinely_irrational,finish()); },
                                   "irrational initial orientation accepted by a rational-start implementation");
    const Polygon with_hole{{{-10,-10},{10,-10},{10,10},{-10,10}},{{{-2,-2},{-2,2},{2,2},{2,-2}}}};
    rejects<std::invalid_argument>([&] { AutonomousStaircaseSweep s(with_hole,{0,0},at(ExactRational(1)/100),finish()); },
                                   "hole input accepted outside the integration slice's declared scope");
    const Polygon square{{{0,0},{10,0},{10,10},{0,10}}, {}};
    rejects<UnresolvedStepEvent>([&] { AutonomousStaircaseSweep s(square,{0,0},at(0),finish()); },
                                "source-ray event accepted as a regular initial orientation");
    rejects<UnresolvedStepEvent>([&] { AutonomousStaircaseSweep s(square,{0,0},at(ExactRational(1)/100),finish()); },
                                "inactive directed staircase accepted at initialization");
    for (const auto& initial:{at(0),at(ExactRational(2)/21)})
        rejects<UnresolvedStepEvent>([&] { AutonomousStaircaseSweep s(polygon,source,initial,finish()); },
                                    "step-event angle accepted as a regular initial orientation");
    auto two_supports=polygon;
    two_supports.outer[4].x=10;
    const auto short_end=EventAngle::at(-1,3,AlgebraicRoot::rational(2000));
    AutonomousStaircaseSweep general_feet(two_supports,source,start(),short_end);
    require(!general_feet.advance() && general_feet.finished() &&
            topology(general_feet.state(),right_chain)==snapshot(two_supports,true,short_end),
            "general two-foot trajectory did not certify its event-free interval");

    const auto no_event_end=EventAngle::at(-1,3,AlgebraicRoot::rational(2000));
    AutonomousStaircaseSweep no_events(polygon,source,start(),no_event_end);
    const auto generations=no_events.state().next_generation();
    require(!no_events.next_angle() && !no_events.advance() && no_events.finished() && no_events.trace().empty() &&
            no_events.state().position()==no_event_end && no_events.state().next_generation()==generations &&
            no_events.work().initial_frontier_builds==2,"event-free interval rebuilt or changed the initialized topology");

    const auto exact_end=event_angles().back();
    AutonomousStaircaseSweep closed_end(polygon,source,start(),exact_end);
    for (unsigned i=0;i<3;++i) require(closed_end.advance(),"event exactly at end of requested interval was dropped");
    require(!closed_end.advance() && closed_end.finished() && closed_end.state().position()==exact_end &&
            topology(closed_end.state(),left_chain)==expected_left(3),"closed interval did not retain its final after-state");
}

void endpoint_root_absence_certificates() {
    auto root=[](ExactRational r) { return AlgebraicRoot::rational(std::move(r)); };
    const auto zero=root(0),one=root(1),two=root(2),three=root(3);
    require(has_open_root({},zero,one) && !has_open_root({1},zero,one),
            "persistent equality must remain unresolved; a nonzero constant has no roots");
    require(has_open_root({-1,1},zero,two) && !has_open_root({-1,1},zero,one) &&
            !has_open_root({-1,1},one,two),"open-root certificate included a boundary root or omitted an interior root");
    require(has_open_root({1,-2,1},zero,two) && !has_open_root({1,-2,1},zero,one) &&
            !has_open_root({1,-2,1},one,two),"even-multiplicity root was lost or counted at an interval endpoint");
    require(has_open_root({4,-12,13,-6,1},zero,three) &&
            !has_open_root({4,-12,13,-6,1},one,two) && has_open_root({4,-12,13,-6,1},one,three),
            "Sturm certificate mishandled multiple repeated roots");
    const auto sqrt2=AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper);
    const auto sqrt3=AlgebraicRoot::quadratic(1,0,-3,RootBranch::upper);
    require(!has_open_root({-2,0,1},zero,sqrt2) && !has_open_root({-2,0,1},sqrt2,two) &&
            has_open_root({-2,0,1},zero,sqrt3) && has_open_root({-3,2},sqrt2,sqrt3),
            "root-absence certificate rounded an algebraic interval boundary");
    require(has_open_root({-1,1,0,0},zero,std::nullopt) && !has_open_root({-1,1},one,std::nullopt) &&
            !has_open_root({-1,-1},zero,std::nullopt) && !has_open_root({0,0,1},zero,std::nullopt),
            "unbounded chart or trailing zero coefficients corrupted root counts");
    // Actual cubic obtained from a moving-foot/third-edge hinge incidence.
    // Its sign changes between 0 and 1/50, although neither endpoint is a
    // rational/quadratic event; the scheduler now represents the cubic itself.
    const germ_detail::Polynomial cubic{5,-401,-539,623};
    require(has_open_root(cubic,zero,root(ExactRational(1)/50)) &&
            !has_open_root(cubic,root(ExactRational(1)/50),root(ExactRational(3)/100)) &&
            has_open_root({-5,401,539,-623},zero,root(ExactRational(1)/50)),
            "genuine cubic event was silently excluded or root counting depended on polynomial sign");
}
} // namespace

int main() {
    std::string context;
    try {
        context="endpoint root-absence certificates"; endpoint_root_absence_certificates();
        context="three events and rescheduling";
        const auto signature=three_events(fixture(),0);
        context="determinism and transformed coordinates";
        require(three_events(fixture(),0)==signature,"identical input produced different event lifetime history");
        for (int quarter:{1,3})
            require(three_events(transformed_fixture(quarter),quarter)==signature,
                    "quarter rotation, exact scaling or translation changed the event lifetime history");
        context="reflected right-chain sequence"; reflected_right_chain_sequence();
        context="complete test-only cell partition"; exact_cell_audit();
        context="non-foot-edge endpoint oblique"; non_foot_oblique_is_updated_locally();
        context="continuous ray handoff discovery"; continuous_ray_handoff_is_discovered();
        context="finite versus supporting-line roots"; guarded_discovery_passes_irrelevant_line_roots();
        context="real cubic endpoint event"; actual_cubic_endpoint_event_is_processed();
        context="reversed complete interval"; reflected_complete_interval();
        context="two-foot support change"; two_foot_support_change();
        context="terminal merge"; terminal_merge_is_discovered();
        context="two-foot left entry/down loss"; two_foot_left_entry_and_down_loss();
        context="horizontal endpoint split discovery"; horizontal_endpoint_split_is_discovered();
        context="endpoint corner at a quadrant cut"; endpoint_corner_at_cut_is_not_skipped();
        context="nonincident compound alignment"; nonincident_alignment_is_applied_atomically();
        context="retained-endpoint tangency"; endpoint_tangency_is_a_contact_only_batch();
        context="initialization and interval contract"; initialization_and_interval_contract();
        context="source activation lifecycle"; source_activation_lifecycle();
        context="simultaneous step batches"; simultaneous_step_batches();
        context="changing range closure"; changing_range_closure();
        context="compound symmetries and rejection"; compound_symmetries_and_failed_plans();
        context="simultaneous ray batches"; simultaneous_ray_batches();
        context="all-source interval audit"; all_source_interval_audit();
        context="collapsing support contacts"; collapsing_support_contact_regressions();
        context="closed two-ray extension"; closed_two_ray_extension_is_not_a_limit();
        context="moving double-staircase alignment"; double_staircase_alignment_preserves_both_chains();
    } catch (const std::exception& error) {
        std::cerr<<"autonomous staircase sweep ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"autonomous staircase sweep integration tests passed\n";
}
