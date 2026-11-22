#pragma once

// Shared private B1 algebra/evaluation; catalogue/source helpers at the end
// remain audit-only. maintained_b1.hpp supplies live intervals without calling
// the catalogue or snapshot discovery functions.
#include "exact_b1_contacts.hpp"
#include "exact_rectangle.hpp"
#include "algebraic_rectangle.hpp"
#include "event_b1_contacts.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace projectmir::detail::events {

inline std::optional<ExactAxisRectangle> b1_rectangle_at_rational(
    const Polygon& polygon, const ExactB1Contacts& contacts,
    unsigned quadrant, const ExactRational& t) {
    auto point = [&](paper::VertexRef ref) {
        const Ring& ring=ref.ring==0 ? polygon.outer : polygon.holes.at(ref.ring-1);
        return local_coordinates(event_geometry::exact(ring.at(ref.vertex)),quadrant,t);
    };
    const auto u=point(contacts.top),p=point(contacts.left);
    const auto q=point(contacts.bottom),v=point(contacts.right);
    if (!(p.x<u.x && u.x<v.x && q.y<u.y &&
          q.y<p.y && p.y<u.y && p.x<q.x && q.x<v.x &&
          q.y<v.y && v.y<u.y)) return std::nullopt;
    return ExactAxisRectangle{quadrant,t,p.x,v.x,q.y,u.y};
}

inline bool b1_feasible_at_rational(const Polygon& polygon,
                                    const ExactB1Contacts& contacts,
                                    unsigned quadrant, const ExactRational& t) {
    const auto rectangle=b1_rectangle_at_rational(polygon,contacts,quadrant,t);
    return rectangle && exact_rectangle_contained(polygon,*rectangle);
}

struct B1AreaPolynomial {
    ExactRational constant,linear,quadratic; // numerator / (1+t*t)
    ExactRational at(const ExactRational& t) const {
        return ((quadratic*t+linear)*t+constant)/(1+t*t);
    }
    EventEquation derivative_numerator() const {
        return {linear,2*(quadratic-constant),-linear};
    }
};

inline B1AreaPolynomial b1_area_polynomial(const Polygon& polygon,
                                           const ExactB1Contacts& contacts,
                                           unsigned quadrant) {
    auto point = [&](paper::VertexRef ref) {
        const Ring& ring=ref.ring==0 ? polygon.outer : polygon.holes.at(ref.ring-1);
        return quarter_coordinates(event_geometry::exact(ring.at(ref.vertex)),quadrant);
    };
    const auto u=point(contacts.top),p=point(contacts.left);
    const auto q=point(contacts.bottom),v=point(contacts.right);
    const ExactRational w0=v.x-p.x,w1=v.y-p.y;
    const ExactRational h0=u.y-q.y,h1=q.x-u.x;
    return {w0*h0,w0*h1+w1*h0,w1*h1};
}

// Interior MC orientations for one structural interval. A stationary root
// may coincide with an unrelated staircase event while this B1 relation
// survives; it must still be retained. The endpoints are BC *possibilities*
// handled separately.
inline std::vector<EventAngle> b1_stationary_orientations(
    const Polygon& polygon, const ExactB1StructuralInterval& interval) {
    std::vector<EventAngle> roots;
    for (unsigned quadrant=0; quadrant<4; ++quadrant) {
        const auto area=b1_area_polynomial(polygon,interval.contacts,quadrant);
        const auto stationary=nonnegative_roots(area.derivative_numerator());
        if (stationary.persistent_equality) {
            // Constant-area family: no isolated MC; any feasible orientation
            // has equal area, and interval endpoints still need BC checks.
            continue;
        }
        for (const auto& root : stationary.isolated) {
            auto angle=EventAngle::at(interval.begin.lap(),quadrant,root);
            if (angle<=interval.begin) angle=angle.shifted_quarters(4);
            if (interval.begin<angle && angle<interval.end) roots.push_back(angle);
        }
    }
    std::sort(roots.begin(),roots.end());
    roots.erase(std::unique(roots.begin(),roots.end()),roots.end());
    return roots;
}

struct CertifiedB1Candidate {
    ExactB1Contacts contacts;
    AlgebraicRectangle rectangle;
    bool interval_boundary{};
    bool catalogue_event{};
    bool event_only{}; // no supporting open-cell structural lifetime
    bool feasibility_boundary{}; // possible family-feasibility boundary (incidences overgenerate)
    bool maintained_event{}; // supplied by a maintained closed-event patch, not a catalogue
};

// A fixed B1 family can become infeasible without losing its step/f relation.
// A segment first entering its rectangle must meet a corner or bring an
// endpoint across a side. These O(n) per-family equations also include all
// contact-role/positive-size boundaries. Persistent equalities contribute no
// isolated root; their finite endpoint equations remain. This is not a global
// contact catalogue and does not discover additional determining sets.
inline std::vector<EventAngle> b1_feasibility_boundaries(
    const Polygon& polygon,const ExactB1StructuralInterval& interval) {
    auto point=[&](paper::VertexRef v) {
        const auto& ring=v.ring ? polygon.holes.at(v.ring-1) : polygon.outer;
        return event_geometry::exact(ring.at(v.vertex));
    };
    const auto& z=interval.contacts;
    const std::array<event_geometry::ExactPoint,2> xs{point(z.left),point(z.right)};
    const std::array<event_geometry::ExactPoint,2> ys{point(z.bottom),point(z.top)};
    std::set<EventAngle> result;
    const bool paper=paper_breaking_configurations();
    for (unsigned quadrant=0;quadrant<4;++quadrant) {
        auto retain=[&](const EventEquation& equation) {
            for (const auto& root:nonnegative_roots(equation).isolated) {
                auto angle=EventAngle::at(interval.begin.lap(),quadrant,root);
                if (angle<interval.begin) angle=angle.shifted_quarters(4);
                if (interval.begin<=angle && angle<=interval.end) result.insert(angle);
            }
        };
        auto scan=[&](const Ring& ring) {
            for (std::size_t i=0;i<ring.size();++i) {
                const auto a=event_geometry::exact(ring[i]);
                const auto b=event_geometry::exact(ring[(i+1)%ring.size()]);
                // Test mode keeps Figure 2 panels B1-1 (second T side
                // contact) and B1-2 (TR corner), with the TL mirror.
                if (!paper) for (const auto& x:xs) retain(vertex_alignment_equation(a,x,quadrant,false));
                for (std::size_t j=paper ? 1 : 0;j<2;++j) retain(vertex_alignment_equation(a,ys[j],quadrant,true));
                for (const auto& x:xs) for (std::size_t j=paper ? 1 : 0;j<2;++j)
                    retain(hinge_edge_equation(x,ys[j],a,b,quadrant));
            }
        };
        scan(polygon.outer);
        for (const auto& hole:polygon.holes) scan(hole);
        // Include chart cuts: also supplies a finite representative when an
        // equality persists across a chart and the area is constant.
        auto cut=EventAngle::cut(interval.begin.lap(),quadrant);
        if (cut<interval.begin) cut=cut.shifted_quarters(4);
        if (interval.begin<=cut && cut<=interval.end) result.insert(cut);
    }
    return {result.begin(),result.end()};
}

// Closed side incidences preserve limiting BCs in which a side contact moves
// onto a corner. These retain their originating B1 family, not an assertion
// of a strict B1 classification at the boundary.
inline std::optional<AlgebraicRectangle> b1_rectangle_at_event(
    const Polygon& polygon,const ExactB1Contacts& contacts,const EventAngle& angle) {
    auto point=[&](paper::VertexRef ref) {
        const Ring& ring=ref.ring==0 ? polygon.outer : polygon.holes.at(ref.ring-1);
        return algebraic_local_point(ring.at(ref.vertex),angle);
    };
    const auto u=point(contacts.top),p=point(contacts.left);
    const auto q=point(contacts.bottom),v=point(contacts.right);
    if (!(p.x<v.x && q.y<u.y && p.x<=u.x && u.x<=v.x &&
          q.y<=p.y && p.y<=u.y && p.x<=q.x && q.x<=v.x &&
          q.y<=v.y && v.y<=u.y)) return std::nullopt;
    return AlgebraicRectangle{angle,p.x,v.x,q.y,u.y};
}

// For fixed B1 side contacts, a boundary incidence is a vertex/side alignment
// or corner/edge incidence. The global vertex-pair/hinge-edge catalogue
// overgenerates these times, including feasibility breaks within a structural
// lifetime. Event-only determining sets absent from every open cell remain
// a separate coverage obligation.
inline std::vector<CertifiedB1Candidate> certify_b1_interval_candidates(
    const Polygon& polygon,const ExactB1StructuralInterval& interval,
    const ExactEventCatalogue* catalogue=nullptr,bool check_feasibility_boundaries=false) {
    if (!(interval.begin<interval.end) || interval.begin.shifted_quarters(4)<interval.end)
        throw std::invalid_argument("B1 interval must be increasing and at most one directed turn");
    auto angles=b1_stationary_orientations(polygon,interval);
    angles.push_back(interval.begin); angles.push_back(interval.end);
    std::set<EventAngle> event_angles;
    std::set<EventAngle> feasibility_angles;
    if (check_feasibility_boundaries) {
        const auto boundaries=b1_feasibility_boundaries(polygon,interval);
        feasibility_angles.insert(boundaries.begin(),boundaries.end());
        angles.insert(angles.end(),boundaries.begin(),boundaries.end());
    }
    if (catalogue) for (const auto& moment:catalogue->moments())
        if (interval.begin<=moment.angle && moment.angle<=interval.end) {
            angles.push_back(moment.angle); event_angles.insert(moment.angle);
        }
    std::sort(angles.begin(),angles.end());
    angles.erase(std::unique(angles.begin(),angles.end()),angles.end());
    std::vector<CertifiedB1Candidate> result;
    for (const auto& angle:angles) {
        const auto rectangle=b1_rectangle_at_event(polygon,interval.contacts,angle);
        if (rectangle && candidate_contained(polygon,*rectangle))
            result.push_back({interval.contacts,*rectangle,
                              angle==interval.begin || angle==interval.end,
                              event_angles.count(angle)!=0,false,
                              feasibility_angles.count(angle)!=0});
    }
    return result;
}

inline std::vector<CertifiedB1Candidate> certify_b1_event_candidates(
    const Polygon& polygon,paper::VertexRef source,const EventAngle& angle) {
    if (!algebraic_top_contact_active(polygon,source,angle)) return {};
    const auto left=algebraic_staircase(polygon,source,angle);
    const auto right=algebraic_staircase(polygon,source,angle.shifted_quarters(1));
    std::vector<CertifiedB1Candidate> result;
    for (const auto& contacts:event_b1_contact_possibilities(polygon,left,right)) {
        const auto rectangle=b1_rectangle_at_event(polygon,contacts,angle);
        if (rectangle && candidate_contained(polygon,*rectangle))
            result.push_back({contacts,*rectangle,false,true,false});
    }
    return result;
}

// Research path from actual staircase-derived lifetimes and exact event
// snapshots to certified points. Catalogue coverage remains an obligation.
// Multiple lifetimes may emit the same geometry; preserving their provenance
// is intentional. This is not yet a complete, proven Type-B1 solver.
inline std::vector<CertifiedB1Candidate> certify_b1_source_candidates(
    const Polygon& polygon,paper::VertexRef source,const ExactEventCatalogue& catalogue) {
    std::vector<CertifiedB1Candidate> result;
    const auto intervals=exact_b1_structural_intervals(polygon,source,catalogue);
    std::set<std::pair<B1ContactKey,EventAngle>> emitted;
    for (const auto& interval:intervals) {
        auto candidates=certify_b1_interval_candidates(polygon,interval,&catalogue);
        for (auto& candidate:candidates) {
            emitted.emplace(b1_key(candidate.contacts),candidate.rectangle.angle);
            result.push_back(std::move(candidate));
        }
    }
    for (const auto& moment:catalogue.moments()) {
        if (moment.angle==EventAngle::cut(1,0)) continue; // geometry already checked at zero
        for (auto candidate:certify_b1_event_candidates(polygon,source,moment.angle)) {
            const auto key=b1_key(candidate.contacts);
            if (!emitted.emplace(key,moment.angle).second) continue;
            candidate.event_only=std::none_of(intervals.begin(),intervals.end(),[&](const auto& interval) {
                return b1_key(interval.contacts)==key &&
                       interval.begin<=moment.angle && moment.angle<=interval.end;
            });
            result.push_back(std::move(candidate));
        }
    }
    return result;
}

inline std::optional<std::size_t> largest_certified_b1_candidate(
    const std::vector<CertifiedB1Candidate>& candidates) {
    std::optional<std::size_t> best;
    for (std::size_t i=0;i<candidates.size();++i)
        if (!best || candidates[i].rectangle.area()>candidates[*best].rectangle.area()) best=i;
    return best;
}

} // namespace projectmir::detail::events
