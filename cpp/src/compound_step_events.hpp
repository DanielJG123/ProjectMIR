#pragma once

#include "exact_staircase.hpp"
#include "ray_step_geometry.hpp"
#include "source_ray_events.hpp"

namespace projectmir::detail::events {

// A finite vertex incidence is one witness even when both incident edges or
// both secondary rays report it. Used for hinge/vertex coincidences and
// aligned-support entries. Stable source-ray ownership is certified separately.
struct StepVertexContactEvent {
    ChainKey chain;
    InstanceId step;
    EventAngle angle;
    paper::VertexRef vertex;
};

struct CompoundStepWitness {
    ChainKey chain;
    std::vector<InstanceId> outgoing;
    std::vector<paper::VertexRef> vertices;
    std::vector<paper::EdgeRef> edges;
    bool complete_boundary_features{};
};
struct CompoundStepWork {
    std::size_t old_steps{}, vertices{}, edges{};
};
struct CompoundRaySupport {
    paper::EdgeRef before,after;
    CompoundRaySupport(paper::EdgeRef edge) : before(edge),after(edge) {}
    CompoundRaySupport(paper::EdgeRef from,paper::EdgeRef to) : before(from),after(to) {}
};

// Geometry AT the event, separate from both open-neighborhood topologies.
// A closed ray may extend past either limiting foot; aligned vertices can be
// contacts only at this key. The patch does not acquire live step generations.
struct ClosedStaircasePatch {
    ChainKey chain;
    std::vector<InstanceId> before_steps;
    Endpoint first,last;
    std::vector<FrontierNode<AlgebraicPoint>> nodes;
};

namespace compound_detail {
// A polygon vertex v strictly southwest of u is on the staircase iff the
// closed rectangle uv is contained. Any strictly southwest enlargement puts
// v in the rectangle interior, which is impossible at a boundary vertex of a
// valid simple polygon. In the open after-neighborhood no edge is axis-aligned:
// containment is equivalent to absence of boundary in the OPEN rectangle,
// together with the source's certified inward lower half-plane.
inline bool vertex_remains_extremal(const Polygon& polygon,ChainKey chain,
    paper::VertexRef vertex,const EventAngle& angle,std::size_t& edge_tests) {
    using namespace ray_shift_detail;
    const auto local=chain.right ? angle.shifted_quarters(1) : angle;
    const auto u=local_point(interior_detail::vertex(polygon,chain.source),local);
    const auto v=local_point(interior_detail::vertex(polygon,vertex),local);
    if (!(v.x<u.x && v.y<u.y)) return false;
    auto clear=[&](const Ring& ring) {
        for (std::size_t i=0;i<ring.size();++i) {
            ++edge_tests;
            const auto p=local_point(ring[i],local),q=local_point(ring[(i+1)%ring.size()],local);
            EventGerm lo=0,hi=1;
            auto clip=[&](const EventGerm& zero,const EventGerm& one) {
                const auto delta=one-zero;
                if (delta==0) return zero>0;
                const auto root=-zero/delta;
                if (delta>0) lo=std::max(lo,root); else hi=std::min(hi,root);
                return lo<hi;
            };
            if (clip(p.x-v.x,q.x-v.x) && clip(u.x-p.x,u.x-q.x) &&
                clip(p.y-v.y,q.y-v.y) && clip(u.y-p.y,u.y-q.y)) return false;
        }
        return true;
    };
    if (!clear(polygon.outer)) return false;
    for (const auto& hole:polygon.holes) if (!clear(hole)) return false;
    return true;
}

// Close a seeded contiguous BEFORE range at surviving after-state extrema.
// Ray-foot endpoints are handled by their separately certified after owners.
// Each failed vertex absorbs one old step, so this terminates without an
// iteration limit. Call BEFORE grouping requests: expansions can overlap.
// This establishes stable patch anchors, not discovery of unseeded changes.
inline std::size_t close_changing_range(const Polygon& polygon,const MovingStaircaseState& state,
    CompoundStepWitness& witness,const EventAngle& angle,std::size_t& edge_tests) {
    engine_detail::require(!witness.outgoing.empty(),"empty changing range");
    for (std::size_t i=0;i<witness.outgoing.size();++i) {
        const auto id=witness.outgoing[i];
        engine_detail::require(state.live(id) && !(state.owner(id)<witness.chain) &&
            !(witness.chain<state.owner(id)),"changing range has a stale or foreign step");
        engine_detail::require(!i || state.successor(witness.outgoing[i-1])==id,
                              "changing range is disconnected");
    }
    auto first=witness.outgoing.front(),last=witness.outgoing.back();
    std::size_t added=0;
    while (state.step(first).first.kind==EndpointKind::vertex &&
           !vertex_remains_extremal(polygon,witness.chain,state.step(first).first.vertex,angle,edge_tests)) {
        const auto previous=state.predecessor(first);
        engine_detail::require(previous.has_value(),"lost upper extremum has no predecessor");
        first=*previous; ++added;
    }
    while (state.step(last).last.kind==EndpointKind::vertex &&
           !vertex_remains_extremal(polygon,witness.chain,state.step(last).last.vertex,angle,edge_tests)) {
        const auto next=state.successor(last);
        engine_detail::require(next.has_value(),"lost lower extremum has no successor");
        last=*next; ++added;
    }
    if (added) {
        witness.outgoing.clear();
        for (auto id=std::optional<InstanceId>{first};id;id=state.successor(*id)) {
            witness.outgoing.push_back(*id);
            if (*id==last) break;
        }
        witness.complete_boundary_features=false; // Re-query the expanded box.
    }
    return added;
}

// Verify an isolated ray proposal against every boundary edge in the exact
// after-neighborhood. For each step, the union of anchored rectangles is the
// source/hinge box, clipped by its oblique's interior half-plane when present.
// A boundary segment entering this OPEN convex region invalidates the step.
// This detects a coincident change suppressed by a fixed-owner event index;
// it does not build another staircase. Source tangent activity guarantees that
// the connected region near the source is on the polygon's interior side.
inline bool ray_proposal_feasible(const Polygon& polygon,const ChainRewrite& rewrite,
    const EventAngle& global,paper::EdgeRef left_edge,paper::EdgeRef down_edge,std::size_t& edge_tests) {
    using namespace interior_detail;
    using namespace ray_shift_detail;
    const auto angle=rewrite.chain.right ? global.shifted_quarters(1) : global;
    const auto u=local_point(vertex(polygon,rewrite.chain.source),angle);
    for (const auto& step:rewrite.incoming) {
        const auto a=step.first==Endpoint::left() ? moving_foot(polygon,rewrite.chain.source,left_edge,angle,true,true) :
            local_point(vertex(polygon,step.first.vertex),angle);
        const auto b=step.last==Endpoint::down() ? moving_foot(polygon,rewrite.chain.source,down_edge,angle,false,true) :
            local_point(vertex(polygon,step.last.vertex),angle);
        if (!(a.x<b.x && b.y<a.y && a.y<=u.y && b.x<=u.x)) return false;
        std::optional<std::pair<GermPoint,GermPoint>> support;
        if (step.oblique) {
            if (step_support(polygon,rewrite.chain.source,step.first,step.last,left_edge,down_edge,
                             {*step.oblique},angle,true)!=step.oblique) return false;
            const auto endpoints=edge(polygon,*step.oblique);
            support=std::make_pair(local_point(endpoints.first,angle),local_point(endpoints.second,angle));
        }
        auto penetrates=[&](Point first,Point last) {
            ++edge_tests;
            const auto p=local_point(first,angle),q=local_point(last,angle);
            EventGerm lo=0,hi=1;
            auto clip=[&](EventGerm at_zero,EventGerm at_one) {
                const auto delta=at_one-at_zero;
                if (delta==0) return at_zero>0;
                const auto root=-at_zero/delta;
                if (delta>0) lo=std::max(lo,root); else hi=std::min(hi,root);
                return lo<hi;
            };
            if (!clip(p.x-a.x,q.x-a.x) || !clip(u.x-p.x,u.x-q.x) ||
                !clip(p.y-b.y,q.y-b.y) || !clip(u.y-p.y,u.y-q.y)) return false;
            if (support) {
                const auto& c=support->first; const auto& d=support->second;
                auto side=[&](const GermPoint& point) { return (d.x-c.x)*(point.y-c.y)-(d.y-c.y)*(point.x-c.x); };
                if (!clip(side(p),side(q))) return false;
            }
            return lo<hi;
        };
        auto scan=[&](const Ring& ring) {
            for (std::size_t i=0;i<ring.size();++i) if (penetrates(ring[i],ring[(i+1)%ring.size()])) return false;
            return true;
        };
        if (!scan(polygon.outer)) return false;
        for (const auto& hole:polygon.holes) if (!scan(hole)) return false;
    }
    return true;
}

inline AlgebraicPoint foot_limit(const Polygon& polygon,paper::VertexRef source,
    paper::EdgeRef support,const EventAngle& angle,bool left) {
    using namespace interior_detail;
    const auto u=algebraic_local_point(vertex(polygon,source),angle);
    const auto segment=edge(polygon,support);
    const auto a=algebraic_local_point(segment.first,angle),b=algebraic_local_point(segment.second,angle);
    const auto denominator=left ? b.y-a.y : b.x-a.x;
    supported(denominator!=0,"compound ray has a singular limiting support");
    const auto s=(left ? u.y-a.y : u.x-a.x)/denominator;
    supported(0<=s && s<=1,"compound ray limit lies outside its finite edge");
    return {a.x+s*(b.x-a.x),a.y+s*(b.y-a.y)};
}

// Query all boundary features meeting the CLOSED union bounding box of the
// affected before/after range. A ray jump can expose distant boundary; stable
// compound events can have additional simultaneous incidences not present in
// the first certificates. Including touching boxes is essential:
// an edge can enter the open after-range immediately at the event. False
// positives are harmless; the local envelope discards hidden features.
// This is a linear polygon query, not a whole-staircase reconstruction.
inline std::size_t complete_boundary_patch(const Polygon& polygon,const MovingStaircaseState& state,
    CompoundStepWitness& witness,const EventAngle& angle,
    std::optional<CompoundRaySupport> left,std::optional<CompoundRaySupport> down) {
    using namespace interior_detail;
    const auto local=witness.chain.right ? angle.shifted_quarters(1) : angle;
    auto point=[&](Endpoint e,bool after) {
        if (e.kind==EndpointKind::vertex) return algebraic_local_point(vertex(polygon,e.vertex),local);
        const bool is_left=e.kind==EndpointKind::left_foot;
        const auto& support=is_left ? left : down;
        supported(support.has_value(),"ray patch has an uncertified foot");
        return foot_limit(polygon,witness.chain.source,after ? support->after : support->before,local,is_left);
    };
    const auto first=state.step(witness.outgoing.front()).first,last=state.step(witness.outgoing.back()).last;
    const auto a=point(first,false),b=point(last,false),c=point(first,true),d=point(last,true);
    const auto xmin=std::min(a.x,c.x),xmax=std::max(b.x,d.x),ymin=std::min(b.y,d.y),ymax=std::max(a.y,c.y);
    std::size_t tested=0;
    auto scan=[&](const Ring& ring,std::size_t r) {
        for (std::size_t i=0;i<ring.size();++i) {
            ++tested;
            const auto p=algebraic_local_point(ring[i],local),q=algebraic_local_point(ring[(i+1)%ring.size()],local);
            if (std::max(p.x,q.x)<xmin || xmax<std::min(p.x,q.x) ||
                std::max(p.y,q.y)<ymin || ymax<std::min(p.y,q.y)) continue;
            witness.edges.push_back({r,i});
        }
    };
    scan(polygon.outer,0);
    for (std::size_t r=0;r<polygon.holes.size();++r) scan(polygon.holes[r],r+1);
    witness.complete_boundary_features=true;
    return tested;
}
} // namespace compound_detail

// Materialize only a connected affected range at the exact event. Boundary
// features are queried in its CLOSED box, including isolated touches. This
// is intentionally a linear feature query plus a quadratic local envelope,
// not reconstruction of either full source staircase at every event.
inline ClosedStaircasePatch closed_staircase_patch(const Polygon& polygon,
    const MovingStaircaseState& state,ChainKey chain,const std::vector<InstanceId>& range,
    const EventAngle& angle,const SourceRayIndex& left,const SourceRayIndex& down,
    std::size_t& edge_tests) {
    using namespace interior_detail;
    supported(!range.empty(),"empty closed staircase range");
    for (std::size_t i=0;i<range.size();++i) {
        supported(state.live(range[i]) && !(state.owner(range[i])<chain) && !(chain<state.owner(range[i])),
                  "closed patch has a stale or foreign step");
        supported(!i || state.successor(range[i-1])==range[i],"disconnected closed patch");
    }
    const auto local=chain.right ? angle.shifted_quarters(1) : angle;
    auto endpoint=[&](Endpoint e)->AlgebraicPoint {
        if (e.kind==EndpointKind::vertex) return algebraic_local_point(vertex(polygon,e.vertex),local);
        const bool is_left=e==Endpoint::left();
        const auto& index=is_left ? left : down;
        if (const auto* ray=index.closed_ray_at(angle,chain.right)) {
            const auto p=quarter_coordinates(ray->point,local.quadrant());
            const auto t=QuadraticValue::generator(local.coordinate());
            return {QuadraticValue(p.x)+t*QuadraticValue(p.y),QuadraticValue(p.y)-t*QuadraticValue(p.x)};
        }
        const auto owner=index.side_at(angle,false,chain.right);
        supported(owner.active && owner.edge,"closed patch has no source-foot owner");
        return compound_detail::foot_limit(polygon,chain.source,*owner.edge,local,is_left);
    };
    ClosedStaircasePatch patch{chain,range,state.step(range.front()).first,state.step(range.back()).last,{}};
    const auto a=endpoint(patch.first),b=endpoint(patch.last);
    supported(a.x<=b.x && b.y<=a.y,"closed patch endpoints are out of order");
    std::vector<FrontierVertex<AlgebraicPoint>> vertices;
    std::vector<FrontierEdge<AlgebraicPoint>> edges;
    auto scan=[&](const Ring& ring,std::size_t r) {
        std::set<std::size_t> needed;
        std::vector<AlgebraicPoint> local_vertices;
        local_vertices.reserve(ring.size());
        for (const auto p:ring) local_vertices.push_back(algebraic_local_point(p,local));
        for (std::size_t i=0;i<ring.size();++i) {
            ++edge_tests;
            const auto& p=local_vertices[i]; const auto& q=local_vertices[(i+1)%ring.size()];
            if (std::max(p.x,q.x)<a.x || b.x<std::min(p.x,q.x) ||
                std::max(p.y,q.y)<b.y || a.y<std::min(p.y,q.y)) continue;
            edges.push_back({p,q,{r,i}});
            needed.insert(i); needed.insert((i+1)%ring.size());
        }
        for (const auto i:needed) {
            const auto p=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
            const auto q=event_geometry::exact(ring[i]),s=event_geometry::exact(ring[(i+1)%ring.size()]);
            const bool tip=event_geometry::cross(event_geometry::difference(q,p),event_geometry::difference(s,q))<0;
            vertices.push_back({local_vertices[i],{r,i},tip});
        }
    };
    scan(polygon.outer,0);
    for (std::size_t r=0;r<polygon.holes.size();++r) scan(polygon.holes[r],r+1);
    patch.nodes=staircase_frontier(AlgebraicPoint{b.x,a.y},a,b,vertices,edges);
    return patch;
}

// Resolve ONE connected change from a common before-state.
// The caller supplies the complete changing range and incidence witnesses.
// Only old obliques, witness edges and edges incident to affected vertices
// are read. Neither the polygon nor the remaining staircase is traversed.
//
// Locality: with fixed ray owners, a boundary feature separated from the old
// frontier cannot enter its infinitesimal neighborhood. A new support must
// therefore be an old support or meet an incidence witness at this event.
// A ray jump does not satisfy this premise: complete_boundary_patch must first
// query every boundary feature in the range's before/after bounding box. The
// autonomous driver also uses this query for stable compound ranges, removing
// dependence on certificates enumerating every coincident support witness.
// Reconstructing this bounded patch in the exact germ field handles overlapping
// merges/splits/support changes without imposing an order on equal-time events.
// Ordinary isolated events continue to use their specialized kernels.
// This exceptional patch construction is O(k^2) geometric work for k supplied
// features; it does not claim the paper's general-position update bound.
inline std::optional<ChainRewrite> plan_compound_step_event(const Polygon& polygon,
    const MovingStaircaseState& state,const CompoundStepWitness& witness,
    const EventAngle& angle,std::optional<CompoundRaySupport> left_edge,
    std::optional<CompoundRaySupport> down_edge,InstanceId generation,CompoundStepWork* work=nullptr) {
    using namespace interior_detail;
    using namespace ray_shift_detail;
    engine_detail::require(!witness.outgoing.empty(),"empty compound step range");
    engine_detail::require(!(angle<state.position()) && generation>=state.next_generation(),
                           "compound step has stale time or generations");
    std::set<std::pair<std::size_t,std::size_t>> supports,points;
    auto add_edge=[&](paper::EdgeRef ref) { supports.emplace(ref.ring,ref.edge); };
    auto add_vertex=[&](paper::VertexRef ref) {
        points.emplace(ref.ring,ref.vertex);
        const auto n=ring(polygon,ref.ring).size();
        add_edge({ref.ring,ref.vertex}); add_edge({ref.ring,(ref.vertex+n-1)%n});
    };
    std::vector<StepTopology> expected;
    for (std::size_t i=0;i<witness.outgoing.size();++i) {
        const auto id=witness.outgoing[i];
        engine_detail::require(state.live(id) && !(state.owner(id)<witness.chain) &&
                               !(witness.chain<state.owner(id)),"compound step has wrong owner");
        engine_detail::require(i==0 || state.successor(witness.outgoing[i-1])==id,
                               "compound step range is not consecutive");
        const auto& step=state.step(id);
        expected.push_back({step.first,step.last,step.oblique});
        if (step.oblique) add_edge(*step.oblique);
        if (step.first.kind==EndpointKind::vertex) add_vertex(step.first.vertex);
        if (step.last.kind==EndpointKind::vertex) add_vertex(step.last.vertex);
    }
    for (const auto ref:witness.vertices) add_vertex(ref);
    for (const auto ref:witness.edges) add_edge(ref);
    const auto first=expected.front().first,last=expected.back().last;
    supported(first.kind!=EndpointKind::left_foot || left_edge.has_value(),"compound step needs a stable left ray");
    supported(last.kind!=EndpointKind::down_foot || down_edge.has_value(),"compound step needs a stable down ray");
    if (first.kind==EndpointKind::left_foot) { add_edge(left_edge->before); add_edge(left_edge->after); }
    if (last.kind==EndpointKind::down_foot) { add_edge(down_edge->before); add_edge(down_edge->after); }
    const bool ownership_changed=(first==Endpoint::left() && left_edge->before!=left_edge->after) ||
                                 (last==Endpoint::down() && down_edge->before!=down_edge->after);
    supported(!ownership_changed || witness.complete_boundary_features,
              "changed ray ownership requires a complete patch feature query");
    // A collapsing oblique can expose its endpoint and the OTHER incident
    // edge at the same instant. Include that neighborhood once (not a walk
    // around the polygon); otherwise an aligned support could lose its next
    // oblique even though its new tip was correctly retained.
    const auto old_supports=supports;
    for (const auto& ref:old_supports) {
        add_vertex({ref.first,ref.second});
        add_vertex({ref.first,(ref.second+1)%ring(polygon,ref.first).size()});
    }
    for (const auto& ref:supports) {
        points.emplace(ref.first,ref.second);
        points.emplace(ref.first,(ref.second+1)%ring(polygon,ref.first).size());
    }
    const auto local=witness.chain.right ? angle.shifted_quarters(1) : angle;
    auto patch=[&](bool after) {
        auto endpoint=[&](Endpoint value) {
            if (value.kind==EndpointKind::vertex) return local_point(vertex(polygon,value.vertex),local,after);
            const bool left=value.kind==EndpointKind::left_foot;
            const auto& support=left ? *left_edge : *down_edge;
            return moving_foot(polygon,witness.chain.source,after ? support.after : support.before,local,left,after);
        };
        const auto a=endpoint(first),b=endpoint(last);
        supported(a.x<b.x && b.y<a.y,"compound step loses an outer endpoint; enlarge the changing range");
        std::vector<FrontierVertex<GermPoint>> vertices;
        std::vector<FrontierEdge<GermPoint>> edges;
        for (const auto& ref:points) {
            const paper::VertexRef v{ref.first,ref.second};
            vertices.push_back({local_point(vertex(polygon,v),local,after),v,false});
        }
        for (const auto& ref:supports) {
            const paper::EdgeRef e{ref.first,ref.second};
            const auto segment=edge(polygon,e);
            edges.push_back({local_point(segment.first,local,after),local_point(segment.second,local,after),e});
        }
        struct Patch { std::vector<FrontierNode<GermPoint>> nodes; };
        const Patch geometry{staircase_frontier(GermPoint{b.x,a.y},a,b,vertices,edges)};
        auto result=step_topology(geometry);
        result.front().first=first; result.back().last=last;
        return result;
    };
    supported(patch(false)==expected,"compound witnesses do not reproduce the affected before-state");
    const auto after=patch(true);
    if (work) *work={witness.outgoing.size(),points.size(),supports.size()};
    ChainRewrite rewrite{witness.chain,TransitionKind::compound,witness.outgoing,{}};
    if (after==expected && !ownership_changed) return std::nullopt;
    engine_detail::require(after.size()<=std::numeric_limits<InstanceId>::max()-generation,
                           "compound step generations exhausted");
    for (const auto& step:after) rewrite.incoming.push_back({generation++,step.first,step.last,step.oblique});
    return rewrite;
}
} // namespace projectmir::detail::events
