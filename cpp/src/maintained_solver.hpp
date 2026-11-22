#pragma once

// One exact A--F reduction. The maintained consumers discover B1/B2/C/D/E;
// B3 and F keep their separate journal procedures. No enumerator fallback.
#include "maintained_families.hpp"
#include "exact_b3.hpp"
#include "paper_f.hpp"

namespace projectmir::detail::events {
struct MaintainedCandidate {
    AlgebraicRectangle rectangle;
    QuadraticValue area;
    TypeMask types;
    std::vector<RectangleContact> contacts; // points filled on public conversion
};
struct ExactMaintainedResult {
    std::optional<MaintainedCandidate> best;
    std::array<std::vector<MaintainedCandidate>,6> candidates;
    std::array<std::size_t,6> matching{};
    SearchStatistics statistics;
};

inline void validate_maintained_scope(const Polygon& polygon) {
    if (!polygon.holes.empty())
        throw std::invalid_argument("the exact solver requires a hole-free polygon");
    if (polygon.outer.size()<3) throw std::invalid_argument("the exact solver requires a polygon");
    // Non-adjacent collinear vertices are accepted. The paper's analysis assumes
    // general position, so for such input completeness is supported by tests
    // against an independent search rather than by the paper's proof.
}

inline std::array<AlgebraicPoint,4> maintained_world_corners(const AlgebraicRectangle& r) {
    return {b2_detail::world_point({r.left,r.bottom},r.angle),
            b2_detail::world_point({r.right,r.bottom},r.angle),
            b2_detail::world_point({r.right,r.top},r.angle),
            b2_detail::world_point({r.left,r.top},r.angle)};
}

// A cyclically canonical key in WORLD coordinates, independent of the chart,
// producer, lap, or side chosen as the first side. No tolerance buckets.
inline std::array<QuadraticValue,8> maintained_geometry_key(const AlgebraicRectangle& r) {
    const auto points=maintained_world_corners(r);
    std::size_t first=0;
    for (std::size_t i=1;i<4;++i)
        if (points[i].x<points[first].x || (points[i].x==points[first].x && points[i].y<points[first].y)) first=i;
    std::array<QuadraticValue,8> key;
    for (std::size_t i=0;i<4;++i) {key[2*i]=points[(first+i)%4].x;key[2*i+1]=points[(first+i)%4].y;}
    return key;
}

inline MaintainedCandidate classify_maintained_candidate(const Polygon& polygon,const AlgebraicRectangle& r) {
    MaintainedCandidate out{r,r.area(),{}, {}};
    ContactSignature signature;
    const auto n=polygon.outer.size();
    std::vector<AlgebraicPoint> vertices;
    std::vector<bool> convex,reflex;
    for (std::size_t i=0;i<n;++i) {
        vertices.push_back(algebraic_local_point(polygon.outer[i],r.angle));
        const auto a=event_geometry::exact(polygon.outer[(i+n-1)%n]);
        const auto b=event_geometry::exact(polygon.outer[i]),c=event_geometry::exact(polygon.outer[(i+1)%n]);
        const auto turn=event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b));
        convex.push_back(turn>0);reflex.push_back(turn<0);
    }
    const std::array<AlgebraicPoint,4> corners{{{r.left,r.bottom},{r.right,r.bottom},{r.right,r.top},{r.left,r.top}}};
    for (std::size_t k=0;k<4;++k) {
        const auto& p=corners[k];bool at_convex=false;
        for (std::size_t i=0;i<n;++i) if (convex[i] && p.x==vertices[i].x && p.y==vertices[i].y) {
            signature.corner[k]=signature.corner_at_convex_vertex[k]=true;at_convex=true;
            out.contacts.push_back({ContactKind::corner_at_convex_vertex,k,0,i,{}});
        }
        for (std::size_t i=0;i<n;++i) {
            const auto& a=vertices[i];const auto& b=vertices[(i+1)%n];
            if ((b.x-a.x)*(p.y-a.y)==(b.y-a.y)*(p.x-a.x) &&
                std::min(a.x,b.x)<=p.x && p.x<=std::max(a.x,b.x) &&
                std::min(a.y,b.y)<=p.y && p.y<=std::max(a.y,b.y)) {
                signature.corner[k]=true;
                if (!at_convex) out.contacts.push_back({ContactKind::corner_on_boundary,k,0,i,{}});
            }
        }
    }
    for (std::size_t i=0;i<n;++i) if (reflex[i]) {
        const auto& p=vertices[i];
        const std::array<bool,4> incidence{{p.y==r.bottom && r.left<p.x && p.x<r.right,
            p.x==r.right && r.bottom<p.y && p.y<r.top,
            p.y==r.top && r.left<p.x && p.x<r.right,
            p.x==r.left && r.bottom<p.y && p.y<r.top}};
        for (std::size_t k=0;k<4;++k) if (incidence[k]) {
            signature.side[k]=true;
            out.contacts.push_back({ContactKind::side_at_reflex_vertex,k,0,i,polygon.outer[i]});
        }
    }
    for (unsigned k=0;k<6;++k) out.types[k]=matches(static_cast<RectangleType>(k),signature);
    // Lemma 4: a Type-A LMR is a square. Conservative non-square candidates
    // from another family must not acquire A merely from two corner witnesses.
    out.types[0]=out.types[0] && r.right-r.left==r.top-r.bottom;
    return out;
}

template<class Visitor>
void visit_exact_type_a(const Polygon& polygon,Visitor&& visitor) {
    std::vector<event_geometry::ExactPoint> vertices;
    std::vector<std::size_t> convex;
    for (const auto p:polygon.outer) vertices.push_back(event_geometry::exact(p));
    const auto n=vertices.size();
    for (std::size_t i=0;i<n;++i)
        if (event_geometry::cross(event_geometry::difference(vertices[i],vertices[(i+n-1)%n]),
                                  event_geometry::difference(vertices[(i+1)%n],vertices[i]))>0) convex.push_back(i);
    for (std::size_t i=0;i<convex.size();++i) for (std::size_t j=i+1;j<convex.size();++j) {
        const auto a=vertices[convex[i]],c=vertices[convex[j]];
        const event_geometry::ExactPoint m{(a.x+c.x)/2,(a.y+c.y)/2},d{(c.x-a.x)/2,(c.y-a.y)/2};
        const event_geometry::ExactPoint b{m.x+d.y,m.y-d.x};
        const auto direction=event_geometry::difference(b,a);
        unsigned quadrant=0;
        for (;quadrant<4;++quadrant) {const auto v=quarter_coordinates(direction,quadrant);if (v.x>0 && v.y>=0) break;}
        if (quadrant==4) throw std::logic_error("nonzero square side lacks a directed chart");
        const auto v=quarter_coordinates(direction,quadrant);const ExactRational t=v.y/v.x;
        const auto angle=EventAngle::at(0,quadrant,AlgebraicRoot::rational(t));
        auto local=[&](const auto& world) {const auto p=quarter_coordinates(world,quadrant);return AlgebraicPoint{ExactRational(p.x+t*p.y),ExactRational(p.y-t*p.x)};};
        const auto pa=local(a),pc=local(c);
        const AlgebraicRectangle r{angle,std::min(pa.x,pc.x),std::max(pa.x,pc.x),std::min(pa.y,pc.y),std::max(pa.y,pc.y)};
        if (candidate_contained(polygon,r)) visitor(r);
    }
}

// Every requested B--F class keeps the complete producer dependency closure.
// This intentionally includes E3 for D/F and C/D/E boundary owners for B.
// Future type-specific pruning must prove this closure, not filter producers
// using their names. Filtering is only on exact realized contacts at this sink.
inline ExactMaintainedResult solve_maintained(const Polygon& polygon,const TypeMask& selected,
    bool collect=false,const EventAngle& begin=EventAngle::begin()) {
    validate_maintained_scope(polygon);
    ExactMaintainedResult result;
    result.statistics.vertex_count=polygon.outer.size();
    for (std::size_t i=0;i<polygon.outer.size();++i)
        if (paper_reflex(polygon,{0,i})) ++result.statistics.reflex_vertex_count;
        else ++result.statistics.convex_vertex_count;
    std::array<std::set<std::array<QuadraticValue,8>>,6> seen;
    auto accept=[&](const AlgebraicRectangle& r) {
        ++result.statistics.candidate_tests;
        auto candidate=classify_maintained_candidate(polygon,r);
        ++result.statistics.feasible_candidates;++result.statistics.contact_signature_evaluations;
        bool requested=false;
        for (unsigned i=0;i<6;++i) {
            candidate.types[i]=candidate.types[i] && selected[i];
            if (candidate.types[i]) {requested=true;++result.matching[i];++result.statistics.matching_candidates;}
        }
        if (!requested) return;
        if (!result.best || result.best->area<candidate.area) result.best=candidate;
        else if (result.best->area==candidate.area) {
            const auto first=[](const TypeMask& types){return std::find(types.begin(),types.end(),true)-types.begin();};
            if (first(candidate.types)<first(result.best->types)) result.best=candidate;
        }
        if (collect) {
            const auto key=maintained_geometry_key(r);
            for (unsigned i=0;i<6;++i) if (candidate.types[i] && seen[i].insert(key).second)
                result.candidates[i].push_back(candidate);
        }
    };
    // A maximum over all types may discard candidates strictly below any
    // contained rectangle. Inspection and type-restricted maxima may not.
    AreaIncumbent incumbent;
    std::optional<ScopedAreaIncumbent> pruning;
    if (!collect && std::all_of(selected.begin(),selected.end(),[](bool v){return v;})) pruning.emplace(incumbent);
    if (selected[0]) visit_exact_type_a(polygon,accept);
    if (std::any_of(selected.begin()+1,selected.end(),[](bool v){return v;})) {
        const auto families=maintained_family_candidates(polygon,begin);
        result.statistics.event_count=families.topology_batches+families.external_batches;
        result.statistics.staircase_snapshots=families.initial_frontier_builds;
        for (const auto& c:families.b1.candidates) accept(c.rectangle);
        for (const auto& c:families.b2.candidates) accept(c.rectangle);
        for (const auto& c:families.cde.candidates) accept(c.rectangle);
        visit_exact_b3_candidates(polygon,[&](const auto& c){accept(c.rectangle);},begin);
        const auto f=paper_f_candidates(polygon,begin);
        for (const auto& c:f.candidates) accept(c.rectangle);
    }
    for (auto& bucket:result.candidates) {
        std::stable_sort(bucket.begin(),bucket.end(),[](const auto& a,const auto& b){return b.area<a.area;});
        result.statistics.unique_candidates+=bucket.size();
    }
    if (!result.best && std::all_of(selected.begin(),selected.end(),[](bool v){return v;}))
        throw std::runtime_error("the exact A--F search produced no classified rectangle");
    return result;
}
} // namespace projectmir::detail::events
