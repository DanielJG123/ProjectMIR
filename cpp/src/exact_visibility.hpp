#pragma once

// Continuous, closed visibility V(p), Section 2 / Section 4.2. Private
// prerequisite for the C(p,q) event map; not a complete step-event scheduler.
#include "source_ray_events.hpp"

namespace projectmir::detail::events {

struct VisibilityBoundaryPiece {
    event_geometry::ExactPoint first,last; // Ordered CCW around the regular region.
    std::optional<paper::EdgeRef> edge; // Visible portion of a polygon boundary edge.
    std::optional<EventAngle> radial_angle; // Joining radial boundary; may lie on the polygon.
};
struct VisibilityNeedle {
    EventAngle angle;
    event_geometry::ExactPoint first,last; // Extension beyond BOTH neighboring limits.
};
struct VisibilityQueryWork { std::size_t comparisons{},edge_intersections{}; };

namespace visibility_detail {
// The left ray rotates through (-1,-t),(t,-1),(1,t),(-t,1). Half-open
// quadrants give one canonical key even on a coordinate axis. Point queries
// can be in a quadratic field; only their ratio becomes the angular key.
inline EventAngle direction_angle(const AlgebraicPoint& direction) {
    unsigned quadrant;
    QuadraticValue t;
    if (direction.x<0 && direction.y<=0) { quadrant=0; t=direction.y/direction.x; }
    else if (direction.y<0 && direction.x>=0) { quadrant=1; t=-direction.x/direction.y; }
    else if (direction.x>0 && direction.y>=0) { quadrant=2; t=direction.y/direction.x; }
    else if (direction.y>0 && direction.x<=0) { quadrant=3; t=-direction.x/direction.y; }
    else throw std::invalid_argument("visibility direction must be nonzero");
    return EventAngle::at(0,quadrant,t.as_root());
}
inline event_geometry::ExactPoint direction(const EventAngle& angle) {
    const auto& t=angle.coordinate().rational_value();
    return quarter_coordinates({-1,-t},(4-angle.quadrant())%4);
}
}

// A fixed-edge first exit on every open angular cell traces a finite visible
// edge portion. Neighboring limiting feet are joined on their common ray.
// These pieces bound the closure of the two-dimensional visibility region.
// The exact closed ray can extend farther than EITHER limit at a collinear
// tangent/overlap: keep this zero-width extension separately as a needle.
// Together the regular region and needles represent the FULL closed V(p).
//
// No angular sampling or staircase reconstruction. SourceRayIndex supplies
// the coverage partition, including boundary-source activation and holes.
// Preprocessing inherits its O(n^3+n log n) arithmetic cost, with O(n) output
// and storage, not the paper's linear-time simple-polygon visibility builder.
// Queries use only binary searches and at most one exact line intersection:
// O(log n) operations, with exact-number bit complexity accounted separately.
// Canonical valid disjoint rings are a precondition; no polygon reference is
// retained. This region alone is NOT the pairwise C(p,q) structure.
class ExactVisibilityRegion {
public:
    ExactVisibilityRegion(const Polygon& polygon,paper::VertexRef source)
        : rays_(polygon,source,RayFootKind::left),
          origin_(event_geometry::exact(interior_detail::vertex(polygon,source))) {
        auto append=[&](const Ring& ring) {
            std::vector<event_geometry::ExactPoint> converted;
            converted.reserve(ring.size());
            for (auto point:ring) converted.push_back(event_geometry::exact(point));
            rings_.push_back(std::move(converted));
        };
        append(polygon.outer);
        for (const auto& ring:polygon.holes) append(ring);
        const auto& moments=rays_.moments();
        for (std::size_t i=0;i<moments.size();++i) {
            const auto& moment=moments[i];
            const auto& next=moments[(i+1)%moments.size()];
            if (moment.after!=next.before)
                throw std::logic_error("visibility ray cells have inconsistent adjacent ownership");
            const auto before=limit(moment.before,moment.angle);
            const auto after=limit(moment.after,moment.angle);
            if (!(before.point==after.point))
                boundary_.push_back({before.point,after.point,std::nullopt,moment.angle});
            if (moment.after.active) {
                const auto end=limit(next.before,next.angle);
                if (!(after.point==end.point))
                    boundary_.push_back({after.point,end.point,moment.after.edge,std::nullopt});
            }
            const auto maximum=std::max(before.parameter,after.parameter);
            if (moment.at.parameter<maximum)
                throw std::logic_error("closed visibility ray is shorter than a neighboring limit");
            if (maximum<moment.at.parameter)
                needles_.push_back({moment.angle,event_geometry::along(origin_,
                    visibility_detail::direction(moment.angle),maximum),moment.at.point});
        }
        if (boundary_.empty()) throw std::logic_error("valid polygon vertex has no positive-area visibility");
        for (std::size_t i=0;i<boundary_.size();++i)
            if (!(boundary_[i].last==boundary_[(i+1)%boundary_.size()].first))
                throw std::logic_error("visibility boundary is not a closed ordered chain");
    }

    paper::VertexRef source() const noexcept { return rays_.source(); }
    const event_geometry::ExactPoint& origin() const noexcept { return origin_; }
    const std::vector<VisibilityBoundaryPiece>& boundary() const noexcept { return boundary_; }
    const std::vector<VisibilityNeedle>& needles() const noexcept { return needles_; }
    const SourceRayIndex& ray_index() const noexcept { return rays_; }

    bool contains(const event_geometry::ExactPoint& point,VisibilityQueryWork* work=nullptr) const {
        return contains(AlgebraicPoint{QuadraticValue(point.x),QuadraticValue(point.y)},work);
    }
    // World coordinates; non-rational coordinates must share the same
    // QuadraticValue generator representation. An event uses the CLOSED ray,
    // never either neighboring support; this includes all needle contacts.
    bool contains(const AlgebraicPoint& point,VisibilityQueryWork* work=nullptr) const {
        const AlgebraicPoint offset{point.x-QuadraticValue(origin_.x),point.y-QuadraticValue(origin_.y)};
        if (offset.x==0 && offset.y==0) return true;
        const auto angle=visibility_detail::direction_angle(offset);
        SourceRayIndexQueryWork queries;
        const auto ray=rays_.closed_ray_at(angle,false,&queries);
        if (ray) {
            if (work) work->comparisons+=queries.comparisons;
            const auto distance=offset.x!=0 ?
                (QuadraticValue(ray->point.x)-QuadraticValue(origin_.x))/offset.x :
                (QuadraticValue(ray->point.y)-QuadraticValue(origin_.y))/offset.y;
            return distance>=1;
        }
        const auto side=rays_.side_at(angle,true,false,&queries);
        if (work) work->comparisons+=queries.comparisons;
        if (!side.active) return false;
        const auto endpoints=edge(*side.edge);
        const auto e=event_geometry::difference(endpoints.second,endpoints.first);
        const auto p=event_geometry::difference(endpoints.first,origin_);
        const auto denominator=offset.x*QuadraticValue(e.y)-offset.y*QuadraticValue(e.x);
        if (denominator<=0) throw std::logic_error("visibility cell has an invalid directed exit support");
        if (work) ++work->edge_intersections;
        return QuadraticValue(event_geometry::cross(p,e))/denominator>=1;
    }

private:
    struct Limit { event_geometry::ExactPoint point; ExactRational parameter; };
    SourceRayIndex rays_;
    event_geometry::ExactPoint origin_;
    std::vector<std::vector<event_geometry::ExactPoint>> rings_;
    std::vector<VisibilityBoundaryPiece> boundary_;
    std::vector<VisibilityNeedle> needles_;

    std::pair<event_geometry::ExactPoint,event_geometry::ExactPoint> edge(paper::EdgeRef ref) const {
        const auto& ring=rings_.at(ref.ring);
        return {ring.at(ref.edge),ring.at((ref.edge+1)%ring.size())};
    }
    Limit limit(const SourceRaySide& side,const EventAngle& angle) const {
        if (!side.active) return {origin_,0};
        const auto endpoints=edge(*side.edge);
        const auto e=event_geometry::difference(endpoints.second,endpoints.first);
        const auto d=visibility_detail::direction(angle);
        const auto denominator=event_geometry::cross(d,e);
        // The positive numerator is constant. A zero limiting denominator
        // would send this actual cell's exit to infinity in a bounded domain.
        if (denominator<=0) throw std::logic_error("visibility limiting foot has a parallel/backward support");
        const ExactRational s=event_geometry::cross(event_geometry::difference(endpoints.first,origin_),e)/denominator;
        const auto point=event_geometry::along(origin_,d,s);
        const ExactRational r=e.x!=0 ? ExactRational((point.x-endpoints.first.x)/e.x) :
                                                     ExactRational((point.y-endpoints.first.y)/e.y);
        if (s<=0 || r<0 || r>1) throw std::logic_error("visibility limiting foot leaves its finite support");
        return {point,s};
    }
};

} // namespace projectmir::detail::events
