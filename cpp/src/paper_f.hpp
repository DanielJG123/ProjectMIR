#pragma once

// Journal Section 7: independent aligned-pair/triplet loss procedure. It uses
// all vertices, including convex ones, and never invokes a double staircase.
#include "exact_paper_family.hpp"
#include "paper_rays.hpp"
#include "endpoint_event_index.hpp"

namespace projectmir::detail::events {
enum class FEventKind { pair_alignment,nested_ray };
struct FDiscovery {
    FEventKind kind{};
    EventAngle angle;
    paper::VertexRef first,second;
    PaperFamily family;
};
struct PaperFResult {std::vector<FDiscovery> discoveries;std::vector<PaperCandidate> candidates;};

inline std::vector<FDiscovery> discover_paper_f(const Polygon& polygon,const EventAngle& begin=EventAngle::begin()) {
    std::vector<paper::VertexRef> vertices;std::vector<paper::EdgeRef> edges;
    auto append=[&](const Ring& ring,std::size_t id) {
        for (std::size_t i=0;i<ring.size();++i) {vertices.push_back({id,i});edges.push_back({id,i});}
    };
    append(polygon.outer,0);for (std::size_t i=0;i<polygon.holes.size();++i) append(polygon.holes[i],i+1);
    std::vector<FDiscovery> out;
    auto emit=[&](FEventKind kind,const EventAngle& angle,paper::VertexRef u,paper::VertexRef v,PaperContacts contacts) {
        // The Section 7 triplets/quadruples have one corner per role. Repeated
        // polygon edges are allowed; they are not silently reclassified away.
        contacts=contact_key(std::move(contacts));
        out.push_back({kind,angle,u,v,{contacts.size()==3 ? PaperSubtype::F1 : PaperSubtype::F2,std::move(contacts)}});
    };
    auto lift=[&](EventAngle angle) {
        angle=EventAngle::at(begin.lap(),angle.quadrant(),angle.coordinate());
        if (angle<begin) angle=angle.shifted_quarters(4);
        return angle;
    };
    auto nested_down=[&](const AlgebraicStaircaseDomain& domain,const PaperRayExit& primary) {
        return paper_ray_contacts(domain,primary.point,1);
    };
    // A horizontal alignment in every directed quadrant also supplies all
    // vertical/cyclic role variants. Each pair discovers only its ray-derived
    // edge triplets and quadruples; no all-edge tuple traversal is performed.
    for (std::size_t i=0;i<vertices.size();++i) for (std::size_t j=0;j<i;++j)
        for (unsigned quadrant=0;quadrant<4;++quadrant) {
            const auto eq=vertex_alignment_equation(event_geometry::exact(interior_detail::vertex(polygon,vertices[i])),
                event_geometry::exact(interior_detail::vertex(polygon,vertices[j])),quadrant,true);
            for (const auto& root:nonnegative_roots(eq).isolated) {
                const auto angle=lift(EventAngle::at(0,quadrant,root));
                auto u=vertices[i],v=vertices[j];
                auto a=algebraic_local_point(interior_detail::vertex(polygon,u),angle);
                auto b=algebraic_local_point(interior_detail::vertex(polygon,v),angle);
                if (a.x>b.x) {std::swap(a,b);std::swap(u,v);}
                if (a.x==b.x || !algebraic_segment_contained(polygon,angle,a,b)) continue;
                const AlgebraicStaircaseDomain domain(polygon,angle);
                for (const auto& l:paper_ray_contacts(domain,a,0)) for (const auto& r:paper_ray_contacts(domain,b,2))
                    for (const auto e1:l.edges) for (const auto e2:r.edges) {
                        const auto below_l=nested_down(domain,l),below_r=nested_down(domain,r);
                        for (const auto& el:below_l) for (const auto left:el.edges) {
                            emit(FEventKind::pair_alignment,angle,u,v,{corner(3,e1),corner(0,left),corner(2,e2)});
                            for (const auto& er:below_r) for (const auto right:er.edges)
                                emit(FEventKind::pair_alignment,angle,u,v,{corner(3,e1),corner(0,left),corner(1,right),corner(2,e2)});
                        }
                        for (const auto& er:below_r) for (const auto right:er.edges)
                            emit(FEventKind::pair_alignment,angle,u,v,{corner(3,e1),corner(1,right),corner(2,e2)});
                    }
            }
        }
    // delta(eta(u)) meets p: finite first-exit and secondary visibility are
    // certified by L(u,e). Convex vertices participate in both positions.
    for (const auto u:vertices) {
        const SourceRayIndex primary(polygon,u,RayFootKind::left);
        for (const auto support:edges) {
            const FixedSupportEndpointIndex index(polygon,u,support,RayFootKind::left,&primary);
            for (const auto& moment:index.moments()) {
                const auto angle=lift(moment.angle);const AlgebraicStaircaseDomain domain(polygon,angle);
                const auto a=algebraic_local_point(interior_detail::vertex(polygon,u),angle);
                const auto left=paper_ray_contacts(domain,a,0),right=paper_ray_contacts(domain,a,2);
                for (const auto& witness:moment.witnesses) {
                    const auto p=witness.vertex;const auto b=algebraic_local_point(interior_detail::vertex(polygon,p),angle);
                    for (const auto& l:left) {
                        if (std::find(l.edges.begin(),l.edges.end(),support)==l.edges.end() || l.point.x!=b.x || b.y>l.point.y) continue;
                        if (!algebraic_segment_contained(polygon,angle,l.point,b)) continue;
                        const auto below_p=paper_ray_contacts(domain,b,1),right_p=paper_ray_contacts(domain,b,2);
                        for (const auto& r:right) for (const auto e2:r.edges) for (const auto& below:below_p) for (const auto el:below.edges) {
                            const PaperContacts base{corner(3,support),corner(0,el),corner(2,e2)};
                            emit(FEventKind::nested_ray,angle,u,p,base);
                            for (const auto& er:nested_down(domain,r)) for (const auto e:er.edges) {
                                auto c=base;c.push_back(corner(1,e));emit(FEventKind::nested_ray,angle,u,p,c);
                            }
                            for (const auto& er:right_p) for (const auto e:er.edges) {
                                auto c=base;c.push_back(corner(1,e));emit(FEventKind::nested_ray,angle,u,p,c);
                            }
                        }
                    }
                }
            }
        }
    }
    return out;
}

inline PaperFResult paper_f_candidates(const Polygon& polygon,const EventAngle& begin=EventAngle::begin()) {
    PaperFResult result;result.discoveries=discover_paper_f(polygon,begin);
    std::map<std::pair<PaperSubtype,PaperContacts>,PaperFamily> families;
    for (const auto& d:result.discoveries) {
        // A finite polygon edge containing opposite corners contains their
        // entire diagonal, including interior points of a positive rectangle.
        // Such a rectangle cannot be contained in a simple polygon. Closed
        // ray alternatives can propose this impossible family; reject it
        // before expanding its often translation-flat affine solution space.
        bool diagonal_on_boundary=false;
        for (const auto a:d.family.contacts) for (const auto b:d.family.contacts)
            if ((a.feature+2)%4==b.feature && a.ring==b.ring && a.index==b.index)
                diagonal_on_boundary=true;
        if (diagonal_on_boundary) continue;
        // F is optimized over a full turn, not a maintained subinterval.
        // Cyclic corner relabellings describe the same world rectangles with
        // the axes shifted by a multiple of pi/2. Keep one representative;
        // the closed full-turn endpoints cover any representative's seam.
        // Do NOT apply this quotient to interval-scoped C/D/E histories.
        auto key=d.family.contacts;
        for (unsigned shift=1;shift<4;++shift) {
            auto rotated=d.family.contacts;
            for (auto& c:rotated) c.feature=(c.feature+shift)%4;
            rotated=contact_key(std::move(rotated));
            if (rotated<key) key=std::move(rotated);
        }
        families.emplace(std::make_pair(d.family.subtype,key),PaperFamily{d.family.subtype,key});
    }
    for (const auto& entry:families) {
        // Lemmas 19--21: regular MCs and BCs at finite edge endpoints.
        // D/E and F2 own the other BCs; the combined solver retains those
        // producers even for an F-only output request. Exceptional rank/flat
        // branches still receive full incidence closure in the evaluator.
        auto candidates=certify_paper_family(polygon,entry.second,begin,begin.shifted_quarters(4),false);
        result.candidates.insert(result.candidates.end(),std::make_move_iterator(candidates.begin()),std::make_move_iterator(candidates.end()));
    }
    return result;
}
} // namespace projectmir::detail::events
