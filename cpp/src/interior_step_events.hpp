#pragma once

// Local geometric part of Section 4.2 / Lemma 12. This is deliberately not a
// full sweep: C/L visibility witnesses, endpoint/ray events and mixed compound
// degeneracies must be supplied by the future discovery/planning layer.
#include "moving_staircase_state.hpp"
#include "algebraic_rectangle.hpp"
#include "event_equations.hpp"

namespace projectmir::detail::events {

enum class InteriorEventKind { merge, split, oblique_appears, oblique_disappears };
struct InteriorStepEvent {
    ChainKey chain;
    InstanceId step{};
    EventAngle angle; // global directed angle; right chain uses angle + pi/2
    InteriorEventKind kind{};
    std::optional<paper::VertexRef> vertex; // incoming extremal vertex for a split
    std::optional<paper::EdgeRef> edge;     // oblique support
    std::optional<paper::EdgeRef> down_edge{}; // certified support if a merge reaches D
};

class UnresolvedStepEvent : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

namespace interior_detail {
inline const Ring& ring(const Polygon& polygon,std::size_t id) {
    return id==0 ? polygon.outer : polygon.holes.at(id-1);
}
inline Point vertex(const Polygon& polygon,paper::VertexRef ref) {
    return ring(polygon,ref.ring).at(ref.vertex);
}
inline std::pair<Point,Point> edge(const Polygon& polygon,paper::EdgeRef ref) {
    const auto& r=ring(polygon,ref.ring);
    return {r.at(ref.edge),r.at((ref.edge+1)%r.size())};
}
inline void supported(bool condition,const char* message) {
    if (!condition) throw UnresolvedStepEvent(message);
}
// Sign in a sufficiently small open one-sided neighborhood, without choosing
// a numeric angle. At a root, the first nonzero Taylor coefficient decides.
// A directed quadrant cut uses the same analytic chart with t<0 on its left.
inline int side_sign(const EventEquation& equation,const EventAngle& angle,bool after) {
    const auto t=QuadraticValue::generator(angle.coordinate());
    const auto value=(QuadraticValue(equation.quadratic)*t+QuadraticValue(equation.linear))*t+
                      QuadraticValue(equation.constant);
    if (const int sign=value.sign()) return sign;
    const auto derivative=QuadraticValue(equation.linear)+2*QuadraticValue(equation.quadratic)*t;
    if (const int sign=derivative.sign()) return after ? sign : -sign;
    return equation.quadratic<0 ? -1 : equation.quadratic>0 ? 1 : 0;
}

// Whether one finite boundary edge supplies the full oblique of the step
// (a,b) immediately before/after the event. In local coordinates its directed
// edge must descend rightwards, both axis intersections must be on the finite
// edge, a and b must lie on its domain side, and H=(a.x,b.y) strictly outside.
// These conditions are all linear/quadratic signs; no first-exit scan is used.
inline bool supports_step_on_side(const Polygon& polygon,paper::VertexRef first,
    paper::VertexRef last,paper::EdgeRef support,const EventAngle& angle,bool after) {
    const auto a=event_geometry::exact(vertex(polygon,first));
    const auto b=event_geometry::exact(vertex(polygon,last));
    const auto endpoints=edge(polygon,support);
    const auto p=event_geometry::exact(endpoints.first),q=event_geometry::exact(endpoints.second);
    auto difference_sign=[&](const auto& from,const auto& to,bool horizontal) {
        return side_sign(vertex_alignment_equation(from,to,angle.quadrant(),horizontal),angle,after);
    };
    if (difference_sign(p,q,false)<=0 || difference_sign(p,q,true)>=0 ||
        difference_sign(p,a,false)<0 || difference_sign(a,q,false)<0 ||
        difference_sign(q,b,true)<0 || difference_sign(b,p,true)<0) return false;
    const auto direction=event_geometry::difference(q,p);
    if (event_geometry::cross(direction,event_geometry::difference(a,p))<0 ||
        event_geometry::cross(direction,event_geometry::difference(b,p))<0) return false;
    return side_sign(hinge_edge_equation(a,b,p,q,angle.quadrant()),angle,after)<0;
}

inline void add_support(std::vector<paper::EdgeRef>& supports,std::optional<paper::EdgeRef> edge) {
    if (edge && std::find(supports.begin(),supports.end(),*edge)==supports.end()) supports.push_back(*edge);
}
inline void add_incident_supports(const Polygon& polygon,paper::VertexRef vertex,
                                   std::vector<paper::EdgeRef>& supports) {
    const auto n=ring(polygon,vertex.ring).size();
    add_support(supports,paper::EdgeRef{vertex.ring,(vertex.vertex+n-1)%n});
    add_support(supports,paper::EdgeRef{vertex.ring,vertex.vertex});
}

// The affected old obliques and the entering/leaving vertex's two incident
// edges form a constant-size candidate set. For an isolated interior event,
// every changed support belongs to this set. Multiple compatible supports
// require a compound/visibility planner rather than an arbitrary choice.
inline std::optional<paper::EdgeRef> local_support_on_side(const Polygon& polygon,
    paper::VertexRef first,paper::VertexRef last,const std::vector<paper::EdgeRef>& candidates,
    const EventAngle& angle,bool after) {
    const auto a=event_geometry::exact(vertex(polygon,first));
    const auto b=event_geometry::exact(vertex(polygon,last));
    supported(side_sign(vertex_alignment_equation(a,b,angle.quadrant(),false),angle,after)>0 &&
              side_sign(vertex_alignment_equation(a,b,angle.quadrant(),true),angle,after)<0,
              "step is collapsed in the requested one-sided state");
    std::optional<paper::EdgeRef> result;
    for (const auto& edge:candidates) if (supports_step_on_side(polygon,first,last,edge,angle,after)) {
        supported(!result,"multiple local supports require a compound visibility planner");
        result=edge;
    }
    return result;
}

// Left endpoint of the horizontal part of a vertex-to-vertex step at the
// event. Entries before this point are hidden by its finite oblique support.
inline QuadraticValue horizontal_piece_begin(const Polygon& polygon,const StepSpec& step,
    const AlgebraicPoint& a,const AlgebraicPoint& b,const EventAngle& angle) {
    if (!step.oblique) return a.x;
    const auto endpoints=edge(polygon,*step.oblique);
    const auto p=algebraic_local_point(endpoints.first,angle);
    const auto q=algebraic_local_point(endpoints.second,angle);
    supported(p.x<=q.x && p.y>=q.y,"split has an invalid oriented oblique support");
    // At a simultaneous type change the closed oblique can be horizontal
    // or vertical. It remains part of the frontier: entries on it must not
    // be rejected just because its open-before slope has reached zero.
    if (p.y==q.y) {
        supported(p.y==b.y && p.x<=a.x && a.x<=q.x,"aligned split support misses the hinge");
        return a.x;
    }
    const auto begin=p.x+(b.y-p.y)*(q.x-p.x)/(q.y-p.y);
    supported(p.x<=begin && begin<=q.x,"split is beyond the finite oblique support");
    return begin;
}
}

// Precondition: the before-state is a geometrically valid one-sided frontier,
// and the event is isolated and visibility-certified by the event map. These
// local checks reject inconsistent witnesses but do not prove that no unseen
// event preceded this one. No polygon traversal or staircase rebuild occurs.
//
// Supported subset: isolated interior merges/splits (including incident
// oblique creation/collapse), and strict finite-edge hinge/oblique changes.
// Endpoint, ray and unresolved compound cases are never silently skipped.
inline ChainRewrite plan_interior_step_event(
    const Polygon& polygon,const MovingStaircaseState& state,
    const InteriorStepEvent& event,InstanceId first_generation) {
    using namespace interior_detail;
    switch (event.kind) {
        case InteriorEventKind::merge: case InteriorEventKind::split:
        case InteriorEventKind::oblique_appears: case InteriorEventKind::oblique_disappears: break;
        default: throw std::invalid_argument("unknown interior event kind");
    }
    engine_detail::require(!(event.angle<state.position()),"interior event is in the past");
    engine_detail::require(state.live(event.step),"interior event references retired step");
    const auto& owner=state.owner(event.step);
    engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"interior event has wrong chain");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    const auto& step=state.step(event.step);
    supported(step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::vertex,
              "ray-foot steps require endpoint/ray planners");
    const auto local_angle=event.chain.right ? event.angle.shifted_quarters(1) : event.angle;
    auto local=[&](paper::VertexRef v) { return algebraic_local_point(vertex(polygon,v),local_angle); };
    const auto a=local(step.first.vertex),b=local(step.last.vertex);
    ChainRewrite rewrite{event.chain,TransitionKind::compound,{step.id},{}};

    if (event.kind==InteriorEventKind::merge) {
        supported(a.x==b.x && a.y>b.y,"merge is not a directed vertical alignment");
        const auto next=state.successor(step.id);
        supported(next.has_value(),"merge has no lower step");
        const auto& lower=state.step(*next);
        supported(lower.last.kind==EndpointKind::vertex,"merge reaches an endpoint step");
        const auto c=local(lower.last.vertex);
        supported(c.x>a.x && c.y<b.y,"merge has a simultaneous lower-step collapse");
        std::vector<paper::EdgeRef> supports;
        add_support(supports,step.oblique); add_support(supports,lower.oblique);
        add_incident_supports(polygon,step.last.vertex,supports);
        supported(local_support_on_side(polygon,step.first.vertex,step.last.vertex,supports,local_angle,false)==step.oblique &&
                  local_support_on_side(polygon,lower.first.vertex,lower.last.vertex,supports,local_angle,false)==lower.oblique,
                  "merge witnesses disagree with the one-sided before supports");
        const auto support=local_support_on_side(polygon,step.first.vertex,lower.last.vertex,supports,local_angle,true);
        // d/dtheta (X_b-X_a)=Y_b-Y_a<0: b ceases to be on the frontier.
        rewrite.kind=TransitionKind::merge;
        rewrite.outgoing.push_back(lower.id);
        rewrite.incoming.push_back({first_generation,step.first,lower.last,support});
        return rewrite;
    }

    supported(a.x<b.x && a.y>b.y,"interior step is collapsed or oppositely directed");
    if (event.kind==InteriorEventKind::split) {
        engine_detail::require(first_generation<std::numeric_limits<InstanceId>::max(),
                               "split replacement generations exhausted");
        supported(event.vertex.has_value(),"split has no incoming vertex");
        const auto ref=*event.vertex;
        const auto v=local(ref);
        supported(a.x<v.x && v.x<b.x && v.y==b.y,"split is not a directed horizontal incidence");
        const auto horizontal_begin=horizontal_piece_begin(polygon,step,a,b,local_angle);
        supported(horizontal_begin<=v.x,"split vertex is hidden behind the current oblique");
        std::vector<paper::EdgeRef> supports;
        add_support(supports,step.oblique); add_incident_supports(polygon,ref,supports);
        supported(local_support_on_side(polygon,step.first.vertex,step.last.vertex,supports,local_angle,false)==step.oblique,
                  "split witnesses disagree with the one-sided before support");
        const auto upper=local_support_on_side(polygon,step.first.vertex,ref,supports,local_angle,true);
        const auto lower=local_support_on_side(polygon,ref,step.last.vertex,supports,local_angle,true);
        // d/dtheta (Y_v-Y_b)=X_b-X_v>0. Classify both children: an
        // incident descending edge can become a lower oblique immediately.
        rewrite.kind=TransitionKind::split;
        rewrite.incoming={{first_generation,step.first,Endpoint::at_vertex(ref),upper},
                          {first_generation+1,Endpoint::at_vertex(ref),step.last,lower}};
        return rewrite;
    }

    supported(event.edge.has_value(),"oblique event has no support edge");
    const auto endpoints=edge(polygon,*event.edge);
    const auto p=algebraic_local_point(endpoints.first,local_angle);
    const auto q=algebraic_local_point(endpoints.second,local_angle);
    const AlgebraicPoint hinge{a.x,b.y};
    const bool appears=event.kind==InteriorEventKind::oblique_appears;
    supported(appears ? !step.oblique : step.oblique==event.edge,"oblique event has wrong before support");
    // An incident oblique can flatten into the vertical/horizontal part of
    // the SAME step without a merge/split. Its hinge is then on an aligned
    // edge, rather than strictly inside a descending one. Exact side tests
    // distinguish appearance at a horizontal alignment from disappearance
    // at a vertical alignment, including directed quarter-turn cuts.
    const bool aligned=(p.x==q.x && p.x==hinge.x && q.y<p.y) ||
                       (p.y==q.y && p.y==hinge.y && p.x<q.x);
    if (aligned && p.x<=hinge.x && hinge.x<=q.x && q.y<=hinge.y && hinge.y<=p.y) {
        supported(supports_step_on_side(polygon,step.first.vertex,step.last.vertex,*event.edge,local_angle,false)==!appears &&
                  supports_step_on_side(polygon,step.first.vertex,step.last.vertex,*event.edge,local_angle,true)==appears,
                  "aligned oblique event has the wrong one-sided support change");
        rewrite.kind=TransitionKind::oblique;
        rewrite.incoming.push_back({first_generation,step.first,step.last,appears ? event.edge : std::nullopt});
        return rewrite;
    }
    supported(p.x<q.x && p.y>q.y && p.x<hinge.x && hinge.x<q.x &&
              q.y<hinge.y && hinge.y<p.y,
              "oblique event is not in the interior of a descending finite edge");
    const auto equation=hinge_edge_equation(event_geometry::exact(vertex(polygon,step.first.vertex)),
        event_geometry::exact(vertex(polygon,step.last.vertex)),event_geometry::exact(endpoints.first),
        event_geometry::exact(endpoints.second),local_angle.quadrant());
    const auto t=QuadraticValue::generator(local_angle.coordinate());
    supported((QuadraticValue(equation.quadratic)*t+QuadraticValue(equation.linear))*t+
                  QuadraticValue(equation.constant)==0,"hinge does not meet support line");
    const auto derivative=QuadraticValue(equation.linear)+2*QuadraticValue(equation.quadratic)*t;
    supported(appears ? derivative<0 : derivative>0,
              "oblique event has wrong crossing direction or is tangent");
    rewrite.kind=TransitionKind::oblique;
    rewrite.incoming.push_back({first_generation,step.first,step.last,
                               appears ? event.edge : std::nullopt});
    return rewrite;
}

struct InteriorMergeWork {
    std::size_t witnesses_checked{}, runs{}, steps_collected{}, neighbor_queries{}, support_tests{};
};
struct InteriorMergeBatch {
    EventAngle angle;
    std::vector<ChainRewrite> rewrites;
    InteriorMergeWork work;
};

// Resolve simultaneous interior vertical alignments from ONE before-state.
// A witness anywhere in a maximal aligned run discovers the same rewrite;
// duplicate witnesses do not retraverse that run. No intermediate pairwise
// staircase or intermediate step generations are produced; no ray shooting
// or reconstruction is used.
//
// As with the isolated kernel, the before-frontier must be geometrically valid
// and witnesses visibility-certified. The supplied witnesses must cover every
// changing run, and no split, hinge crossing or endpoint/ray event may
// interact with these runs at this angle. This is not a general mixed-event
// closure or a discovery mechanism. Unsupported cases leave caller state and
// its pending queue untouched (peek, plan, then apply).
//
// With m witnesses and k affected steps: O((m+k) log(n+m+k)) container work,
// O(m+k) exact geometric predicates and O(k) auxiliary storage. Arithmetic bit
// cost is separate. In particular, a k-step run is NOT reclassified against
// k candidate edges for each old step.
inline InteriorMergeBatch plan_interior_merge_batch(
    const Polygon& polygon,const MovingStaircaseState& state,
    const std::vector<InteriorStepEvent>& events,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(!events.empty(),"empty interior merge batch");
    const auto angle=events.front().angle;
    engine_detail::require(!(angle<state.position()),"interior merge batch is in the past");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    InteriorMergeBatch result{angle,{},{}};
    std::set<InstanceId> collected;
    for (const auto& event:events) {
        ++result.work.witnesses_checked;
        engine_detail::require(event.angle==angle,"interior merge batch contains different event times");
        supported(event.kind==InteriorEventKind::merge,"mixed events need a separate compound planner");
        engine_detail::require(state.live(event.step),"interior merge references retired step");
        const auto& owner=state.owner(event.step);
        engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"interior merge has wrong chain");
        const auto local_angle=event.chain.right ? angle.shifted_quarters(1) : angle;
        auto local=[&](paper::VertexRef ref) { return algebraic_local_point(vertex(polygon,ref),local_angle); };
        const auto& seed=state.step(event.step);
        supported(seed.first.kind==EndpointKind::vertex && seed.last.kind==EndpointKind::vertex,
                  "ray-foot steps require endpoint/ray planners");
        const auto a=local(seed.first.vertex),b=local(seed.last.vertex);
        supported(a.x==b.x && a.y>b.y,"merge is not a directed vertical alignment");
        if (collected.count(seed.id)) continue;

        // Locate the uppermost aligned pair even when the lowest certificate
        // arrived first. Stop at the immediate neighbor, not a chain endpoint.
        auto first=seed.id;
        for (;;) {
            ++result.work.neighbor_queries;
            const auto previous=state.predecessor(first);
            if (!previous) break;
            const auto& step=state.step(*previous);
            if (step.first.kind!=EndpointKind::vertex) break;
            const auto p=local(step.first.vertex);
            if (p.x!=a.x) break;
            supported(p.y>local(step.last.vertex).y,"aligned run is not strictly descending");
            first=*previous;
        }
        ChainRewrite rewrite{event.chain,TransitionKind::compound,{},{}};
        auto current=first;
        for (;;) {
            const auto& step=state.step(current);
            supported(step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::vertex,
                      "aligned merge run reaches an endpoint step");
            const auto p=local(step.first.vertex),q=local(step.last.vertex);
            supported(p.x==a.x && q.x>=p.x && p.y>q.y,
                      "merge run has an interacting nonvertical degeneracy");
            supported(collected.insert(current).second,"overlapping merge runs require a compound planner");
            rewrite.outgoing.push_back(current);
            ++result.work.steps_collected;
            if (q.x>p.x) break; // Include the lower surviving step in the rewrite.
            ++result.work.neighbor_queries;
            const auto next=state.successor(current);
            supported(next.has_value(),"aligned merge run has no lower step");
            current=*next;
        }

        // Validate each before support against a constant-size neighborhood.
        // Collect the union once; only the SINGLE resulting step is tested
        // against all these candidates. This remains output-sensitive for
        // long collinear runs, including incident oblique collapses.
        std::set<std::pair<std::size_t,std::size_t>> unique_supports;
        auto collect=[&](std::optional<paper::EdgeRef> support) {
            if (support) unique_supports.emplace(support->ring,support->edge);
        };
        const auto count=rewrite.outgoing.size();
        for (std::size_t i=0;i<count;++i) {
            const auto& step=state.step(rewrite.outgoing[i]);
            std::vector<paper::EdgeRef> nearby;
            add_support(nearby,step.oblique);
            collect(step.oblique);
            if (i>0) {
                add_support(nearby,state.step(rewrite.outgoing[i-1]).oblique);
                add_incident_supports(polygon,step.first.vertex,nearby);
            }
            if (i+1<count) {
                add_support(nearby,state.step(rewrite.outgoing[i+1]).oblique);
                add_incident_supports(polygon,step.last.vertex,nearby);
                std::vector<paper::EdgeRef> incident;
                add_incident_supports(polygon,step.last.vertex,incident);
                for (const auto& support:incident) collect(support);
            }
            result.work.support_tests+=nearby.size();
            supported(local_support_on_side(polygon,step.first.vertex,step.last.vertex,nearby,
                                            local_angle,false)==step.oblique,
                      "merge run witnesses disagree with the one-sided before supports");
        }
        std::vector<paper::EdgeRef> candidates;
        candidates.reserve(unique_supports.size());
        for (const auto& ref:unique_supports) candidates.push_back({ref.first,ref.second});
        const auto& upper=state.step(rewrite.outgoing.front());
        const auto& lower=state.step(rewrite.outgoing.back());
        result.work.support_tests+=candidates.size();
        const auto support=local_support_on_side(polygon,upper.first.vertex,lower.last.vertex,
                                                 candidates,local_angle,true);
        if (count==2) rewrite.kind=TransitionKind::merge;
        rewrite.incoming.push_back({0,upper.first,lower.last,support});
        result.rewrites.push_back(std::move(rewrite));
        ++result.work.runs;
    }
    // IDs and rewrite ordering must not depend on certificate arrival order.
    // Existing generation IDs are stable tie-breakers, not geometric keys.
    std::sort(result.rewrites.begin(),result.rewrites.end(),[](const auto& a,const auto& b) {
        if (a.chain<b.chain) return true;
        if (b.chain<a.chain) return false;
        return a.outgoing.front()<b.outgoing.front();
    });
    engine_detail::require(result.rewrites.size()-1<=std::numeric_limits<InstanceId>::max()-first_generation,
                           "merge replacement generations exhausted");
    for (std::size_t i=0;i<result.rewrites.size();++i)
        result.rewrites[i].incoming.front().id=first_generation+static_cast<InstanceId>(i);
    return result;
}

struct InteriorSplitWork {
    std::size_t witnesses_checked{}, steps_collected{}, vertices_checked{}, ordering_comparisons{};
    std::size_t support_tests{}, new_steps{};
};
struct InteriorSplitBatch {
    EventAngle angle;
    std::vector<ChainRewrite> rewrites;
    InteriorSplitWork work;
};

// Pure simultaneous horizontal entries: (a,b) -> (a,v1),...,(vk,b).
// Every witness names the SAME before-generation, never a tentative child.
// Unlike merge runs, entering vertices cannot be discovered by walking the
// existing frontier: the event map must supply ALL visible equal-angle entries.
// A single step certificate may therefore carry several geometric witnesses.
// This function does not search the polygon or prove witness completeness.
//
// Requires a valid before-frontier, visibility-certified horizontal incidences
// and no interacting merge, independent hinge crossing or endpoint/ray event.
// Both chains are planned from immutable before-state; commit via queue.apply.
// Unresolved geometry never consumes a pending event or allocates live IDs.
//
// For m witnesses and k unique entries: O((m+k) log(n+m+k)) container/sort work,
// O(k) support tests, O(k) auxiliary storage, apart from exact bit complexity.
inline InteriorSplitBatch plan_interior_split_batch(
    const Polygon& polygon,const MovingStaircaseState& state,
    const std::vector<InteriorStepEvent>& events,InstanceId first_generation) {
    using namespace interior_detail;
    engine_detail::require(!events.empty(),"empty interior split batch");
    const auto angle=events.front().angle;
    engine_detail::require(!(angle<state.position()),"interior split batch is in the past");
    engine_detail::require(first_generation>=state.next_generation(),"replacement generation is not fresh");
    using VertexKey=std::pair<std::size_t,std::size_t>;
    std::map<InstanceId,std::set<VertexKey>> entries;
    InteriorSplitBatch result{angle,{},{}};
    for (const auto& event:events) {
        ++result.work.witnesses_checked;
        engine_detail::require(event.angle==angle,"interior split batch contains different event times");
        supported(event.kind==InteriorEventKind::split,"mixed events need a separate compound planner");
        engine_detail::require(state.live(event.step),"interior split references retired step");
        const auto& owner=state.owner(event.step);
        engine_detail::require(!(owner<event.chain) && !(event.chain<owner),"interior split has wrong chain");
        supported(event.vertex.has_value(),"split has no incoming vertex");
        entries[event.step].emplace(event.vertex->ring,event.vertex->vertex);
    }
    for (const auto& group:entries) {
        ++result.work.steps_collected;
        const auto& step=state.step(group.first);
        const auto& chain=state.owner(step.id);
        const auto local_angle=chain.right ? angle.shifted_quarters(1) : angle;
        auto local=[&](paper::VertexRef ref) { return algebraic_local_point(vertex(polygon,ref),local_angle); };
        supported(step.first.kind==EndpointKind::vertex && step.last.kind==EndpointKind::vertex,
                  "ray-foot steps require endpoint/ray planners");
        const auto a=local(step.first.vertex),b=local(step.last.vertex);
        supported(a.x<b.x && a.y>b.y,"interior split step is collapsed or oppositely directed");
        const auto horizontal_begin=horizontal_piece_begin(polygon,step,a,b,local_angle);
        struct Entry { paper::VertexRef ref; QuadraticValue x; };
        std::vector<Entry> ordered;
        std::set<VertexKey> unique_supports; // Same two-index representation as EdgeRef.
        if (step.oblique) unique_supports.emplace(step.oblique->ring,step.oblique->edge);
        for (const auto& key:group.second) {
            const paper::VertexRef ref{key.first,key.second};
            const auto v=local(ref);
            ++result.work.vertices_checked;
            supported(a.x<v.x && v.x<b.x && v.y==b.y,"split is not a directed horizontal incidence");
            supported(horizontal_begin<=v.x,"split vertex is hidden behind the current oblique");
            ordered.push_back({ref,v.x});
            std::vector<paper::EdgeRef> incident;
            add_incident_supports(polygon,ref,incident);
            for (const auto& support:incident) unique_supports.emplace(support.ring,support.edge);
        }
        std::sort(ordered.begin(),ordered.end(),[&](const auto& x,const auto& y) {
            ++result.work.ordering_comparisons;
            return x.x<y.x;
        });
        for (std::size_t i=1;i<ordered.size();++i)
            supported(ordered[i-1].x<ordered[i].x,"distinct split vertices coincide at the event");

        // The ONE before step is checked against the complete incident union.
        // Children only need their entering endpoints' incident edges and the
        // old oblique: a new support must meet an entering endpoint, while an
        // unchanged support is inherited. Testing every child against the
        // entire union would unnecessarily make a k-entry split quadratic.
        std::vector<paper::EdgeRef> candidates;
        for (const auto& key:unique_supports) candidates.push_back({key.first,key.second});
        result.work.support_tests+=candidates.size();
        supported(local_support_on_side(polygon,step.first.vertex,step.last.vertex,candidates,
                                        local_angle,false)==step.oblique,
                  "split witnesses disagree with the one-sided before support");
        ChainRewrite rewrite{chain,ordered.size()==1 ? TransitionKind::split : TransitionKind::compound,{step.id},{}};
        for (std::size_t i=0;i<=ordered.size();++i) {
            const auto first=i==0 ? step.first : Endpoint::at_vertex(ordered[i-1].ref);
            const auto last=i==ordered.size() ? step.last : Endpoint::at_vertex(ordered[i].ref);
            std::vector<paper::EdgeRef> nearby;
            add_support(nearby,step.oblique);
            if (i>0) add_incident_supports(polygon,first.vertex,nearby);
            if (i<ordered.size()) add_incident_supports(polygon,last.vertex,nearby);
            result.work.support_tests+=nearby.size();
            const auto support=local_support_on_side(polygon,first.vertex,last.vertex,nearby,local_angle,true);
            rewrite.incoming.push_back({0,first,last,support});
            ++result.work.new_steps;
        }
        result.rewrites.push_back(std::move(rewrite));
    }
    std::sort(result.rewrites.begin(),result.rewrites.end(),[](const auto& a,const auto& b) {
        if (a.chain<b.chain) return true;
        if (b.chain<a.chain) return false;
        return a.outgoing.front()<b.outgoing.front();
    });
    engine_detail::require(result.work.new_steps-1<=std::numeric_limits<InstanceId>::max()-first_generation,
                           "split replacement generations exhausted");
    InstanceId offset=0;
    for (auto& rewrite:result.rewrites) for (auto& step:rewrite.incoming) step.id=first_generation+offset++;
    return result;
}
} // namespace projectmir::detail::events
