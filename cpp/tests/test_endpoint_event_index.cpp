#include "../src/endpoint_event_index.hpp"
#include "../src/exact_topology_sweep.hpp" // Independent snapshots, never used by the index.
#include "../src/internal.hpp" // Fixture validation only.
#include "../src/exact_visibility.hpp" // Direction keys for independent circle intersections.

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
const EndpointIndexWitness* witness(const std::optional<EndpointIndexMoment>& moment,VertexRef vertex) {
    if (moment) for (const auto& candidate:moment->witnesses)
        if (candidate.vertex==vertex) return &candidate;
    return nullptr;
}
struct Fixture {
    Polygon polygon;
    VertexRef source,vertex;
    EdgeRef support;
};
Fixture left_fixture(bool entry,bool hole=false) {
    if (hole) return {
        {{{-10,-10},{0,3},{3,-10},{5,1},{10,-10},{12,14},{8,8},{6,16},{-10,16}},
         {{{-6,12},{entry ? 4.0 : 2.0,12},{entry ? -4.0 : -2.0,4},{-6,4}}}},
        {0,6},{0,1},{1,1}};
    return {{{{-10,-10},{0,3},{3,-10},{5,1},{10,-10},{12,14},{8,8},
               {entry ? 4.0 : 2.0,12},{entry ? -4.0 : -2.0,4}},{}},
            {0,6},{0,1},{0,7}};
}
Fixture reflected(Fixture fixture) {
    const auto size=[&](std::size_t ring) {
        return ring==0 ? fixture.polygon.outer.size() : fixture.polygon.holes.at(ring-1).size();
    };
    for (auto* ref:{&fixture.source,&fixture.vertex}) ref->vertex=size(ref->ring)-1-ref->vertex;
    const auto n=size(fixture.support.ring);
    fixture.support.edge=(2*n-2-fixture.support.edge)%n;
    auto reflect=[](auto& ring) {
        for (auto& point:ring) std::swap(point.x,point.y);
        std::reverse(ring.begin(),ring.end());
    };
    reflect(fixture.polygon.outer);
    for (auto& ring:fixture.polygon.holes) reflect(ring);
    return fixture;
}
void rotate_for_right_chain(Fixture& fixture) {
    auto rotate=[](auto& ring) {
        for (auto& point:ring) point={-point.y,point.x};
    };
    rotate(fixture.polygon.outer);
    for (auto& ring:fixture.polygon.holes) rotate(ring);
}
std::vector<StepTopology> oracle(const Fixture& fixture,bool right,const EventAngle& angle) {
    return step_topology(exact_staircase(fixture.polygon,fixture.source,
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

void inspect_accounting(const FixedSupportEndpointIndex& index,std::size_t n) {
    const auto& work=index.work();
    require(work.vertices==n && work.equations==4*(n-1),
            "fixed-support construction did not visit precisely one equation per non-source vertex/chart");
    require(work.isolated_roots<=8*(n-1) &&
            work.isolated_roots==work.rejected_foot+work.rejected_quadrant+work.visibility_tests &&
            work.visibility_tests==work.rejected_visibility+work.retained_witnesses,
            "fixed-support build accounting does not partition the exact incidence roots");
    std::size_t retained=0;
    for (std::size_t i=0;i<index.moments().size();++i) {
        const auto& moment=index.moments()[i];
        require(moment.angle.lap()==0 && !moment.witnesses.empty(),"index stored a noncanonical or empty moment");
        if (i) require(index.moments()[i-1].angle<moment.angle,"index keys are not strictly ordered");
        retained+=moment.witnesses.size();
        for (std::size_t a=0;a<moment.witnesses.size();++a)
            for (std::size_t b=a+1;b<moment.witnesses.size();++b)
                require(moment.witnesses[a].vertex!=moment.witnesses[b].vertex,
                        "index duplicated a witness at an exact chart boundary");
    }
    require(retained==work.retained_witnesses && retained<=8*(n-1),
            "stored fixed-support incidences exceeded the linear root bound");
}

void verify_discovered_transition(Fixture fixture,bool down,bool entry,bool right,
                                  const EventAngle& before,const EventAngle& event,const EventAngle& after) {
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    const auto foot=down ? RayFootKind::down : RayFootKind::left;
    FixedSupportEndpointIndex index(fixture.polygon,fixture.source,fixture.support,foot);
    std::size_t vertices=fixture.polygon.outer.size();
    for (const auto& ring:fixture.polygon.holes) vertices+=ring.size();
    inspect_accounting(index,vertices);
    require(index.source()==fixture.source && index.foot_edge()==fixture.support && index.foot()==foot,
            "index did not retain its source/support identity");
    const auto moment=index.next_after(before,right);
    require(moment && moment->angle==event,"index missed the next known endpoint event");
    const auto* found=witness(moment,fixture.vertex);
    require(found && found->kind==(entry ? EndpointIncidenceKind::entry : EndpointIncidenceKind::loss),
            "index misclassified a known endpoint crossing");
    require(!found->source_ray_tie && !found->support_alignment,
            "isolated fixture was incorrectly marked as a mixed event");
    require(witness(index.at_angle(event,right),fixture.vertex),"same-time lookup lost the discovered witness");

    // The index supplies angle/vertex, not a topology certificate. The existing
    // local planner still validates the active foot-adjacent generation.
    const ChainKey chain{fixture.source,right};
    InstanceId next=1;
    MovingStaircaseState state({{chain,instantiate_steps(oracle(fixture,right,before),next)}},before);
    const auto adjacent=down ? state.back(chain) : state.front(chain);
    const auto survivor=down ? state.front(chain) : state.back(chain);
    require(adjacent!=survivor,"discovery fixture needs an unaffected step");
    const auto* survivor_address=&state.step(survivor);
    std::vector<InstanceId> dependencies{adjacent};
    if (!entry) {
        const auto neighbor=down ? state.predecessor(adjacent) : state.successor(adjacent);
        require(neighbor.has_value(),"discovered loss lacks an adjacent interior step");
        dependencies.push_back(*neighbor);
    }
    LiveCertificateQueue queue(state);
    queue.schedule({1,moment->angle,CertificateKind::step,chain,dependencies});
    queue.schedule({2,after,CertificateKind::step,chain,{survivor}});
    const auto plan=plan_endpoint_vertex_event(fixture.polygon,state,
        {chain,adjacent,moment->angle,foot,entry ? EndpointVertexKind::entry : EndpointVertexKind::loss,
         index.foot_edge(),found->vertex},state.next_generation());
    const auto update=queue.apply(moment->angle,{plan});
    require(update.work.old_steps_visited==(entry ? 1u : 2u) &&
            update.work.new_steps_validated==(entry ? 2u : 1u),
            "indexed endpoint event did not perform a strictly local update");
    require(&state.step(survivor)==survivor_address && queue.size()==1 && queue.contains(2),
            "indexed endpoint event changed unrelated state or a certificate");
    require(topology(state,chain)==oracle(fixture,right,after),
            "discovered endpoint update disagrees with an independent exact snapshot");
}

void known_transitions() {
    for (bool original_entry:{false,true}) for (bool hole:{false,true})
        for (bool down:{false,true}) for (bool right:{false,true}) {
            auto fixture=left_fixture(original_entry,hole);
            if (down) fixture=reflected(std::move(fixture));
            if (right) rotate_for_right_chain(fixture);
            verify_discovered_transition(std::move(fixture),down,original_entry!=down,right,
                                         before_zero(),at(0),at(ExactRational(1)/1024));
        }
    auto fixture=left_fixture(false);
    fixture.polygon.outer[1].x=-0.125;
    const auto event=EventAngle::at(0,0,AlgebraicRoot::quadratic(168,-15,-2,RootBranch::upper));
    verify_discovered_transition(std::move(fixture),false,true,false,
                                 at(ExactRational(4)/25),event,at(ExactRational(1)/6));
}

void exact_queries_and_ownership() {
    auto fixture=left_fixture(false);
    FixedSupportEndpointIndex index(fixture.polygon,fixture.source,fixture.support,RayFootKind::left);
    require(!index.moments().empty(),"query fixture produced no incidences");
    // The stored list owns its geometry-derived records; queries must not read
    // the polygon again or perform visibility/ray scans.
    fixture.polygon.outer.clear();
    const auto& moments=index.moments();
    std::size_t bound=2;
    for (std::size_t n=moments.size();n;n/=2) ++bound;
    EndpointIndexQueryWork work;
    for (bool right:{false,true}) for (std::int64_t lap:{-3,0,7})
        for (std::size_t i=0;i<moments.size();++i) {
            auto event=EventAngle::at(lap,moments[i].angle.quadrant(),moments[i].angle.coordinate());
            if (right) event=event.shifted_quarters(-1);
            auto comparisons=work.comparisons;
            const auto same=index.at_angle(event,right,&work);
            require(same && same->angle==event && same->witnesses.size()==moments[i].witnesses.size(),
                    "exact same-time lookup changed a directed angle or tied batch");
            require(work.comparisons-comparisons<=bound,"same-time query exceeded binary-search comparison bound");
            const auto j=(i+1)%moments.size();
            auto expected=EventAngle::at(lap+(j==0 ? 1 : 0),moments[j].angle.quadrant(),moments[j].angle.coordinate());
            if (right) expected=expected.shifted_quarters(-1);
            comparisons=work.comparisons;
            const auto next=index.next_after(event,right,&work);
            require(next && next->angle==expected && event<next->angle,
                    "strict successor failed at an exact key, right-chain cut or turn wrap");
            require(work.comparisons-comparisons<=bound,"successor query exceeded binary-search comparison bound");
        }
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<200);
    require(!index.at_angle(at(tiny)),"nearby but unequal rational angle was merged with a zero event");
    const auto before=EventAngle::at(-1,3,AlgebraicRoot::rational(1/tiny));
    require(index.next_after(before)->angle==at(0),"an arbitrarily close pre-cut query skipped the zero event");
    bool overflow=false;
    const auto& last=moments.back().angle;
    try { (void)index.next_after(EventAngle::at(std::numeric_limits<std::int64_t>::max(),last.quadrant(),last.coordinate())); }
    catch (const std::overflow_error&) { overflow=true; }
    require(overflow,"successor turn wrap silently overflowed a directed lap");
}

void ties_touches_and_mixed_markers() {
    const Polygon tied{{{-10,-10},{10,-10},{12,14},{8,8},{2,12},{-2,4},{0,3},{0,2},{0,1}}, {}};
    (void)projectmir::detail::normalized_polygon(tied);
    FixedSupportEndpointIndex tie_index(tied,{0,3},{0,4},RayFootKind::left);
    const auto tied_moment=tie_index.at_angle(at(0));
    require(tied_moment && tied_moment->witnesses.size()==3,"exactly simultaneous visible vertices were not batched");
    for (std::size_t i:{6u,7u,8u}) require(witness(tied_moment,{0,i}),"tie batch lost a distinct visible vertex");
    require(tie_index.next_after(before_zero())->witnesses.size()==3,"strict successor returned only part of a tie batch");

    auto tangent=left_fixture(false);
    tangent.polygon.outer[1].y=4;
    (void)projectmir::detail::normalized_polygon(tangent.polygon);
    FixedSupportEndpointIndex touch_index(tangent.polygon,tangent.source,tangent.support,RayFootKind::left);
    const auto touch=touch_index.at_angle(at(0));
    require(witness(touch,tangent.vertex) && witness(touch,tangent.vertex)->kind==EndpointIncidenceKind::touch,
            "an exact double root was discarded or mislabeled as entry/loss");

    auto aligned=left_fixture(false);
    aligned.polygon.outer[7]={0,12};
    aligned.polygon.outer[8]={0,4};
    (void)projectmir::detail::normalized_polygon(aligned.polygon);
    FixedSupportEndpointIndex alignment_index(aligned.polygon,aligned.source,aligned.support,RayFootKind::left);
    const auto alignment=alignment_index.at_angle(at(0));
    require(witness(alignment,aligned.vertex) && witness(alignment,aligned.vertex)->support_alignment,
            "secondary-ray/support alignment was discarded or not marked");

    auto ray=left_fixture(false);
    ray.polygon.holes={{{4,8},{3,9},{5,9}}}; // CW; only its tip touches the source ray.
    (void)projectmir::detail::normalized_polygon(ray.polygon);
    FixedSupportEndpointIndex ray_index(ray.polygon,ray.source,ray.support,RayFootKind::left);
    const auto ray_moment=ray_index.at_angle(at(0));
    const auto* found=witness(ray_moment,ray.vertex);
    require(found && found->source_ray_tie && !found->support_alignment,
            "root-visible source-ray tangency was dropped or certified as an isolated endpoint event");
    const projectmir::detail::event_geometry::ExactDomain domain(ray.polygon);
    const auto root_exit=domain.first_exit({8,8},{-1,0});
    const auto before_exit=domain.first_exit({8,8},{-1,ExactRational(1)/1024});
    const auto after_exit=domain.first_exit({8,8},{-1,-ExactRational(1)/1024});
    require(root_exit.point==projectmir::detail::event_geometry::ExactPoint{0,8} &&
            std::find(root_exit.incident_edges.begin(),root_exit.incident_edges.end(),ray.support)!=root_exit.incident_edges.end() &&
            std::find(before_exit.incident_edges.begin(),before_exit.incident_edges.end(),ray.support)==before_exit.incident_edges.end() &&
            std::find(after_exit.incident_edges.begin(),after_exit.incident_edges.end(),ray.support)!=after_exit.incident_edges.end(),
            "source-ray tangent fixture did not actually change its first-exit support");
    // The root rectangle is closed-domain contained, while the foot support
    // changes on one side of the root. This is deliberately NOT sent to the
    // isolated endpoint planner: discovery is not a stability certificate.
}

void visibility_and_enclosed_holes() {
    auto fixture=left_fixture(true);
    fixture.polygon.outer.insert(fixture.polygon.outer.begin()+1,{0,2});
    ++fixture.source.vertex;
    ++fixture.support.edge;
    (void)projectmir::detail::normalized_polygon(fixture.polygon);
    FixedSupportEndpointIndex hidden_index(fixture.polygon,fixture.source,fixture.support,RayFootKind::left);
    const auto visible=hidden_index.at_angle(at(0));
    require(witness(visible,{0,1}) && witness(visible,{0,2}) &&
            !algebraic_rectangle_contained(fixture.polygon,{at(0),0,8,2,8}),
            "closed secondary boundary overlap was incorrectly filtered by rectangle feasibility");
    auto blocked=left_fixture(true);
    blocked.polygon.holes={{{-1,5},{0,6},{1,5}}};
    (void)projectmir::detail::normalized_polygon(blocked.polygon);
    const FixedSupportEndpointIndex blocked_index(blocked.polygon,blocked.source,blocked.support,RayFootKind::left);
    require(!witness(blocked_index.at_angle(at(0)),blocked.vertex) && blocked_index.work().rejected_visibility>0,
            "secondary visibility looked through a hole and accepted later re-entry");

    auto holed=left_fixture(false);
    holed.polygon.holes={{{4,5},{3,6},{5,6}}}; // Wholly inside [0,8] x [3,8].
    (void)projectmir::detail::normalized_polygon(holed.polygon);
    FixedSupportEndpointIndex hole_index(holed.polygon,holed.source,holed.support,RayFootKind::left);
    require(witness(hole_index.at_angle(at(0)),holed.vertex) &&
            !algebraic_rectangle_contained(holed.polygon,{at(0),0,8,3,8}),
            "L must retain a visible nested ray even when the anchored rectangle encloses a hole");
}

void closed_foot_boundaries_and_parallel_supports() {
    const Polygon square{{{0,0},{8,0},{8,8},{0,8}}, {}};
    const SourceRayIndex rays(square,{0,2},RayFootKind::left);
    for (const EdgeRef edge:std::vector<EdgeRef>{{0,2},{0,3}}) {
        const FixedSupportEndpointIndex index(square,{0,2},edge,RayFootKind::left,&rays);
        const auto moment=index.at_angle(at(0));
        for (const VertexRef v:std::vector<VertexRef>{{0,0},{0,3}}) {
            const auto* contact=witness(moment,v);
            require(contact && contact->foot_boundary,"closed foot endpoint/parallel overlap contact lost");
        }
        require(index.work().source_ray_builds==0,"endpoint map rebuilt the supplied primary-ray stream");
        inspect_accounting(index,4);
    }
    // The primary ray extends past both limiting feet. A foot on the limiting
    // edge is not an AT-event owner; L must use the actual closed ray's exit.
    const Polygon holes{{{0,0},{12,0},{12,4},{12,12},{0,12}},
        {{{8,4},{7,6},{9,6}},{{4,4},{5,2},{3,2}}}};
    const FixedSupportEndpointIndex closed(holes,{0,2},{0,4},RayFootKind::left);
    require(witness(closed.at_angle(at(0)),{0,0}),"closed nested ray beyond both limiting feet lost");
    for (const EdgeRef edge:std::vector<EdgeRef>{{1,0},{1,2},{2,0},{2,2}}) {
        const FixedSupportEndpointIndex limiting(holes,{0,2},edge,RayFootKind::left);
        require(!limiting.at_angle(at(0)),"limiting ray support was mistaken for the closed first-exit edge");
    }
}

void independent_rational_circle_audit(const Polygon& polygon,VertexRef source) {
    namespace eg=projectmir::detail::event_geometry;
    const eg::ExactDomain domain(polygon);
    const auto u=eg::exact(interior_detail::vertex(polygon,source));
    for (bool down:{false,true}) for (std::size_t r=0;r<=polygon.holes.size();++r) {
        const auto& ring=interior_detail::ring(polygon,r);
        for (std::size_t i=0;i<ring.size();++i) {
            const auto p=eg::exact(ring[i]),q=eg::exact(ring[(i+1)%ring.size()]),d=eg::difference(q,p);
            const FixedSupportEndpointIndex index(polygon,source,{r,i},down ? RayFootKind::down : RayFootKind::left);
            inspect_accounting(index,index.work().vertices);
            for (std::size_t vr=0;vr<=polygon.holes.size();++vr) {
                const auto& vertices=interior_detail::ring(polygon,vr);
                for (std::size_t j=0;j<vertices.size();++j) {
                    const VertexRef ref{vr,j};
                    if (ref==source) continue;
                    const auto v=eg::exact(vertices[j]),a=eg::difference(p,u),b=eg::difference(p,v);
                    // Construct e intersect circle(uv) in WORLD segment
                    // parameter s, independently of the index's tan equations.
                    const EventEquation circle{a.x*b.x+a.y*b.y,
                        d.x*(a.x+b.x)+d.y*(a.y+b.y),d.x*d.x+d.y*d.y};
                    for (const auto& root:nonnegative_roots(circle).isolated) {
                        if (!root.is_rational() || root.rational_value()>1) continue;
                        const auto f=eg::along(p,d,root.rational_value());
                        if (f==u) continue;
                        if (!(domain.first_exit(u,eg::difference(f,u)).point==f)) continue;
                        auto angle=visibility_detail::direction_angle({ExactRational(f.x-u.x),ExactRational(f.y-u.y)});
                        if (down) angle=angle.shifted_quarters(-1);
                        angle=EventAngle::at(0,angle.quadrant(),angle.coordinate());
                        const auto secondary=quarter_coordinates(down ? eg::ExactPoint{-1,-angle.coordinate().rational_value()} :
                            eg::ExactPoint{angle.coordinate().rational_value(),-1},(4-angle.quadrant())%4);
                        const auto offset=eg::difference(v,f);
                        if (eg::cross(secondary,offset)!=0 || secondary.x*offset.x+secondary.y*offset.y<0) continue;
                        const bool expected=f==v || domain.first_exit(f,offset).parameter>=1;
                        require(static_cast<bool>(witness(index.at_angle(angle),ref))==expected,
                                "L root coverage disagrees with world-circle intersections and exact nested ray shooting");
                    }
                }
            }
            // Also reject false positives, rather than only testing discovery.
            for (const auto& moment:index.moments()) {
                if (!moment.angle.coordinate().is_rational()) continue;
                const auto t=moment.angle.coordinate().rational_value();
                const auto primary=quarter_coordinates(down ? eg::ExactPoint{t,-1} : eg::ExactPoint{-1,-t},
                                                        (4-moment.angle.quadrant())%4);
                const auto f=domain.first_exit(u,primary).point;
                require(eg::cross(eg::difference(f,p),d)==0 && std::min(p.x,q.x)<=f.x && f.x<=std::max(p.x,q.x) &&
                        std::min(p.y,q.y)<=f.y && f.y<=std::max(p.y,q.y),"L reports a hidden finite foot edge");
                for (const auto& item:moment.witnesses) {
                    const auto v=eg::exact(interior_detail::vertex(polygon,item.vertex));
                    require(v==f || domain.first_exit(f,eg::difference(v,f)).parameter>=1,"L reports a hidden secondary vertex");
                }
            }
        }
    }
}

void algebraic_segment_boundaries() {
    const Polygon hole{{{0,0},{10,0},{10,10},{0,10}},{{{4,4},{4,6},{6,6},{6,4}}}};
    require(algebraic_segment_contained(hole,at(0),{0,4},{10,4}) &&
            !algebraic_segment_contained(hole,at(0),{0,5},{10,5}),"segment boundary overlap or exit/re-entry failed");
    const auto radical=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require(algebraic_segment_contained(hole,at(0),{radical,4},{8,4}) &&
            !algebraic_segment_contained(hole,at(0),{radical,5},{8,5}),"irrational segment endpoints lost closed visibility");
    require(algebraic_segment_contained(hole,at(0),{4,4},{4,4}) &&
            !algebraic_segment_contained(hole,at(0),{5,5},{5,5}),"zero-length segment confused boundary with hole interior");
}

void empty_and_malformed() {
    const Polygon square{{{0,0},{8,0},{8,8},{0,8}}, {}};
    const Polygon elbow{{{0,0},{6,0},{6,2},{2,2},{2,6},{0,6}}, {}};
    FixedSupportEndpointIndex empty(elbow,{0,1},{0,4},RayFootKind::left);
    require(empty.moments().empty() && !empty.at_angle(at(0)) && !empty.next_after(at(0)),
            "empty fixed-support list invented an event");
    EndpointIndexQueryWork work;
    require(!empty.next_after(at(0),true,&work) && work.comparisons==0,
            "empty successor performed unnecessary comparisons");
    auto rejected=[&](const Polygon& polygon,VertexRef source,EdgeRef edge,RayFootKind foot) {
        bool invalid=false;
        try { (void)FixedSupportEndpointIndex(polygon,source,edge,foot); }
        catch (const std::invalid_argument&) { invalid=true; }
        require(invalid,"malformed fixed-support index input was accepted");
    };
    rejected(square,{0,2},{0,3},static_cast<RayFootKind>(99));
    auto malformed=square;
    malformed.outer[0]=malformed.outer[3];
    rejected(malformed,{0,2},{0,3},RayFootKind::left);
    malformed=square;
    malformed.outer[0]=malformed.outer[2];
    rejected(malformed,{0,2},{0,3},RayFootKind::left);
}
} // namespace

int main() {
    std::string context;
    try {
        context="discovery to local update"; known_transitions();
        context="exact periodic queries"; exact_queries_and_ownership();
        context="ties, touches and mixed flags"; ties_touches_and_mixed_markers();
        context="visibility and holes"; visibility_and_enclosed_holes();
        context="closed foot boundaries"; closed_foot_boundaries_and_parallel_supports();
        context="algebraic segment boundaries"; algebraic_segment_boundaries();
        context="independent full-turn circle audit";
        independent_rational_circle_audit(left_fixture(false).polygon,{0,6});
        independent_rational_circle_audit({{{0,0},{8,0},{8,8},{0,8}},{}},{0,2});
        independent_rational_circle_audit({{{0,0},{10,0},{10,10},{0,10}},{{{4,4},{4,6},{6,6},{6,4}}}},{1,0});
        context="empty and malformed inputs"; empty_and_malformed();
    } catch (const std::exception& error) {
        std::cerr<<"endpoint event index ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    return 0;
}
