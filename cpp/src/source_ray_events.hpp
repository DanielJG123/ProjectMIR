#pragma once

// Complete source-ray ownership/contact stream for a fixed polygon vertex.
// This closes the ray-discovery part of Section 4.2, not the staircase shift
// handlers or the complete rectangle solver. No frontier is constructed here.
#include "source_ray_geometry.hpp"

#include <map>

namespace projectmir::detail::events {

struct SourceRayMoment {
    EventAngle angle;
    SourceRaySide before,after;
    // Exact closed-domain ray AT the angle, in world coordinates. It may
    // continue past a tangent contact or along a boundary even when a limiting
    // one-sided ray stops sooner. Do not infer this from before/after edges.
    event_geometry::ExactRayExit at;
    std::vector<paper::VertexRef> vertices; // All non-source vertices on that closed ray segment.
};
struct SourceRayIndexQueryWork { std::size_t comparisons{}; };
struct SourceRayIndexBuildWork {
    std::size_t vertices{}, directed_alignments{}, alignment_moments{};
    std::size_t hidden_moments{}, retained_moments{}, side_edge_tests{};
};

// Valid canonical bounded polygon with disjoint simple rings is a precondition.
// Every directed source-to-vertex angle is considered, including incident
// edges (source activation), hole boundaries, and multiple collinear vertices.
// Hidden alignments are removed ONLY when no vertex is on the exact closed
// first-exit segment and the two one-sided ownership states agree.
//
// Coverage: between consecutive directed vertex alignments, the local source
// wedge and admissible finite edge intersections are unchanged. Distinct boundary edges
// cannot exchange nearest-exit order without intersecting. Therefore the first
// exit cannot change inside such a cell. An edge parallelism alone cannot be
// a finite first-exit change in a bounded valid domain. The retained stream
// covers all ownership changes and all source-ray vertex contacts, including
// event-only tangent/overlap contacts that cause no one-sided support change.
// This does NOT establish coverage of secondary-ray or staircase step events.
//
// Slow preprocessing is intentional: O(n) keys, O(n) one-sided support queries,
// plus an O(n^2) closed-domain ray query at each key, for O(n^3+n log n)
// arithmetic/comparison operations and O(n) stored output. Queries are O(log n)
// plus copied contacts. Exact-number bit cost is separate. Build once, not at
// every staircase event; the index owns its records and no polygon reference.
class SourceRayIndex {
public:
    SourceRayIndex(const Polygon& polygon,paper::VertexRef source,RayFootKind foot)
        : source_(source),foot_(foot) {
        if (foot!=RayFootKind::left && foot!=RayFootKind::down)
            throw std::invalid_argument("unknown source-ray index foot kind");
        if (source.ring>polygon.holes.size()) throw std::invalid_argument("source-ray index has invalid source ring");
        const auto& source_ring=interior_detail::ring(polygon,source.ring);
        if (source_ring.size()<3 || source.vertex>=source_ring.size())
            throw std::invalid_argument("source-ray index has invalid source vertex");
        const auto origin=event_geometry::exact(source_ring[source.vertex]);
        const event_geometry::ExactDomain domain(polygon);
        struct Vertex { paper::VertexRef ref; event_geometry::ExactPoint point; };
        std::vector<Vertex> vertices;
        auto append=[&](const Ring& ring,std::size_t r) {
            for (std::size_t i=0;i<ring.size();++i) {
                const auto point=event_geometry::exact(ring[i]);
                if (point==event_geometry::exact(ring[(i+1)%ring.size()]))
                    throw std::invalid_argument("zero-length source-ray index edge");
                if (!(paper::VertexRef{r,i}==source) && point==origin)
                    throw std::invalid_argument("source-ray source coincides with another vertex");
                vertices.push_back({{r,i},point});
            }
        };
        append(polygon.outer,0);
        for (std::size_t r=0;r<polygon.holes.size();++r) append(polygon.holes[r],r+1);
        work_.vertices=vertices.size();
        std::map<EventAngle,std::vector<std::size_t>> by_time;
        for (std::size_t i=0;i<vertices.size();++i) {
            const auto& v=vertices[i];
            if (v.ref==source) continue;
            for (unsigned quadrant=0;quadrant<4;++quadrant) {
                const auto equation=vertex_alignment_equation(origin,v.point,quadrant,foot==RayFootKind::left);
                const auto roots=nonnegative_roots(equation);
                if (roots.persistent_equality) throw std::logic_error("persistent source-ray vertex alignment");
                const auto offset=quarter_coordinates(event_geometry::difference(v.point,origin),quadrant);
                for (const auto& root:roots.isolated) {
                    const auto& t=root.rational_value(); // Linear equation from exact input coordinates.
                    const ExactRational along=foot==RayFootKind::left ? ExactRational(offset.x+t*offset.y) :
                                                                                     ExactRational(offset.y-t*offset.x);
                    if (along>=0) continue; // Opposite half-line is a different directed ray.
                    by_time[EventAngle::at(0,quadrant,root)].push_back(i);
                    ++work_.directed_alignments;
                }
            }
        }
        work_.alignment_moments=by_time.size();
        for (const auto& item:by_time) {
            const auto& angle=item.first;
            SourceRayWork side_work;
            const auto before=source_ray_side(polygon,source,angle,foot,false,&side_work);
            const auto after=source_ray_side(polygon,source,angle,foot,true,&side_work);
            work_.side_edge_tests+=side_work.edges_tested;
            const auto& t=angle.coordinate().rational_value();
            const event_geometry::ExactPoint fixed_direction=foot==RayFootKind::left ?
                event_geometry::ExactPoint{-1,-t} : event_geometry::ExactPoint{t,-1};
            const auto direction=quarter_coordinates(fixed_direction,(4-angle.quadrant())%4);
            auto at=domain.first_exit(origin,direction);
            std::vector<paper::VertexRef> visible;
            for (const auto i:item.second) {
                const auto offset=event_geometry::difference(vertices[i].point,origin);
                const ExactRational distance=direction.x!=0 ? ExactRational(offset.x/direction.x) :
                                                                              ExactRational(offset.y/direction.y);
                if (distance>0 && distance<=at.parameter) visible.push_back(vertices[i].ref);
            }
            if (visible.empty() && before==after) { ++work_.hidden_moments; continue; }
            moments_.push_back({angle,before,after,std::move(at),std::move(visible)});
        }
        work_.retained_moments=moments_.size();
        // Every valid boundary source has incident-edge activation boundaries;
        // an empty stream would make the piecewise-constant query undefined.
        if (moments_.empty()) throw std::logic_error("bounded source ray has no observable angular events");
    }

    paper::VertexRef source() const noexcept { return source_; }
    RayFootKind foot() const noexcept { return foot_; }
    const std::vector<SourceRayMoment>& moments() const noexcept { return moments_; }
    const SourceRayIndexBuildWork& work() const noexcept { return work_; }

    // Local lap-zero records become global directed keys for either chain.
    // All tied visible vertices travel together; at retains WORLD coordinates.
    std::optional<SourceRayMoment> next_after(const EventAngle& global_after,bool right=false,
                                             SourceRayIndexQueryWork* work=nullptr) const {
        const auto local=right ? global_after.shifted_quarters(1) : global_after;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto it=std::upper_bound(moments_.begin(),moments_.end(),key,
            [&](const EventAngle& value,const SourceRayMoment& item) {
                if (work) ++work->comparisons;
                return value<item.angle;
            });
        auto lap=local.lap();
        if (it==moments_.end()) {
            if (lap==std::numeric_limits<std::int64_t>::max())
                throw std::overflow_error("source-ray successor exceeds directed lap range");
            ++lap;
        }
        return at_lap(it==moments_.end() ? moments_.front() : *it,lap,right);
    }
    std::optional<SourceRayMoment> at_angle(const EventAngle& global_angle,bool right=false,
                                           SourceRayIndexQueryWork* work=nullptr) const {
        const auto local=right ? global_angle.shifted_quarters(1) : global_angle;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto moment=moment_at(key,work);
        if (!moment) return std::nullopt;
        return at_lap(*moment,local.lap(),right);
    }

    // Borrowed WORLD-coordinate closed ray; invalidated by destruction,
    // assignment or moving the index. Do not retain it from a temporary.
    // Unlike at_angle(), this copies no vertex/incident-edge contact lists,
    // so even an event with many collinear contacts costs O(log n) to query.
    const event_geometry::ExactRayExit* closed_ray_at(const EventAngle& global_angle,bool right=false,
                                                     SourceRayIndexQueryWork* work=nullptr) const {
        const auto local=right ? global_angle.shifted_quarters(1) : global_angle;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto moment=moment_at(key,work);
        return moment ? &moment->at : nullptr;
    }

    // Exact open before/after ownership at ANY supported algebraic angle, with
    // no ray scan. At a non-event angle both sides have the enclosing cell's
    // state; at an event the caller must choose the appropriate side. For the
    // exact CLOSED ray at an event, use at_angle(...)->at instead.
    SourceRaySide side_at(const EventAngle& global_angle,bool after,bool right=false,
                          SourceRayIndexQueryWork* work=nullptr) const {
        const auto local=right ? global_angle.shifted_quarters(1) : global_angle;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto it=lower_bound(key,work);
        if (it!=moments_.end()) {
            if (work) ++work->comparisons;
            if (it->angle==key) return after ? it->after : it->before;
        }
        return (it==moments_.begin() ? moments_.back() : *std::prev(it)).after;
    }

    // Certifies this ray's first-exit edge on both open sides, not the validity
    // or isolation of an endpoint step event. Other staircase guards remain.
    bool stable_support(const EventAngle& angle,paper::EdgeRef expected,bool right=false,
                        SourceRayIndexQueryWork* work=nullptr) const {
        const auto before=side_at(angle,false,right,work),after=side_at(angle,true,right,work);
        return before.active && after.active && before.edge==expected && after.edge==expected;
    }

private:
    using Iterator=std::vector<SourceRayMoment>::const_iterator;
    const SourceRayMoment* moment_at(const EventAngle& key,SourceRayIndexQueryWork* work) const {
        const auto it=lower_bound(key,work);
        if (it==moments_.end()) return nullptr;
        if (work) ++work->comparisons;
        return it->angle==key ? &*it : nullptr;
    }
    Iterator lower_bound(const EventAngle& key,SourceRayIndexQueryWork* work) const {
        return std::lower_bound(moments_.begin(),moments_.end(),key,
            [&](const SourceRayMoment& item,const EventAngle& value) {
                if (work) ++work->comparisons;
                return item.angle<value;
            });
    }
    static SourceRayMoment at_lap(const SourceRayMoment& moment,std::int64_t lap,bool right) {
        auto result=moment;
        result.angle=EventAngle::at(lap,moment.angle.quadrant(),moment.angle.coordinate());
        if (right) result.angle=result.angle.shifted_quarters(-1);
        return result;
    }
    paper::VertexRef source_;
    RayFootKind foot_;
    SourceRayIndexBuildWork work_;
    std::vector<SourceRayMoment> moments_;
};

} // namespace projectmir::detail::events
