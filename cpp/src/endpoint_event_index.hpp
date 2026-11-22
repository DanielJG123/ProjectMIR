#pragma once

// Closed nested-ray incidences for the paper's L(u,e), including finite edge
// endpoints, source-ray overlap and tangent-only secondary visibility.
// Geometry is done ONCE at construction; successor queries only search stored
// exact keys. This is not the complete event map: V(v) queries, source-ray
// events, active-step guards and mixed-event closure remain separate.
#include "endpoint_step_events.hpp"
#include "source_ray_events.hpp"

#include <map>

namespace projectmir::detail::events {

// Crossing direction of foot-minus-vertex, not certified frontier membership.
// A double root is retained as a touch (potential event-only contact).
enum class EndpointIncidenceKind { entry, loss, touch };
struct EndpointIndexWitness {
    paper::VertexRef vertex;
    EndpointIncidenceKind kind{};
    bool source_ray_tie{};   // A vertex lies inside the source-to-foot segment.
    bool support_alignment{}; // Secondary ray is parallel to the foot edge.
    bool foot_boundary{}; // Foot at an edge endpoint or on a parallel source ray.
};
struct EndpointIndexMoment {
    EventAngle angle;
    std::vector<EndpointIndexWitness> witnesses; // Every exactly equal key.
};
struct EndpointIndexBuildWork {
    std::size_t vertices{}, equations{}, isolated_roots{};
    std::size_t rejected_foot{}, rejected_quadrant{}, visibility_tests{}, rejected_visibility{};
    std::size_t retained_witnesses{};
    std::size_t source_ray_builds{};
};
struct EndpointIndexQueryWork { std::size_t comparisons{}; };

// Construct once for one (source, boundary edge, foot role), independent of
// current step generations. Input is a valid canonically wound polygon with
// disjoint rings; no full topology validation is repeated. The index owns its
// records and retains no reference to the polygon. It must be rebuilt if the
// polygon changes. It can be reused across turns and by either directed chain.
//
// Every non-source polygon vertex on the CLOSED secondary ray is retained
// while the positive primary foot lies on e. Construction tests all vertices
// and exact quadratic roots; it never constructs a staircase. First-exit
// ownership is taken from the complete primary-ray index, including event-only
// feet beyond both limiting feet. Secondary SEGMENT visibility is independent
// of source-rectangle feasibility, which the live staircase must still test.
// source_ray_tie is a diagnostic, not an exhaustive isolation certificate;
// records must not be promoted directly to EventCertificates.
//
// With n vertices, one list stores O(n) witnesses and takes O(n^3+n log n)
// arithmetic/comparison operations with the exact segment visibility query.
// This deliberately does not claim the paper's event-map preprocessing bound.
// A query costs O(log m + k), m stored moments and k returned tied witnesses,
// independently of polygon size; exact arithmetic bit cost is separate.
class FixedSupportEndpointIndex {
public:
    FixedSupportEndpointIndex(const Polygon& polygon,paper::VertexRef source,
                              paper::EdgeRef foot_edge,RayFootKind foot,const SourceRayIndex* prepared=nullptr)
        : source_(source),foot_edge_(foot_edge),foot_(foot) {
        using namespace interior_detail;
        if (foot!=RayFootKind::left && foot!=RayFootKind::down)
            throw std::invalid_argument("unknown endpoint index foot kind");
        if (prepared && (prepared->source()!=source || prepared->foot()!=foot))
            throw std::invalid_argument("endpoint index received a different source-ray stream");
        std::optional<SourceRayIndex> owned;
        if (!prepared) { owned.emplace(polygon,source,foot); prepared=&*owned; ++work_.source_ray_builds; }
        const auto source_point=vertex(polygon,source);
        const auto exact_source=event_geometry::exact(source_point);
        const auto support=edge(polygon,foot_edge);
        const auto exact_begin=event_geometry::exact(support.first);
        const auto exact_end=event_geometry::exact(support.second);
        if (exact_begin==exact_end) throw std::invalid_argument("zero-length endpoint index edge");
        struct Vertex { paper::VertexRef ref; Point point; event_geometry::ExactPoint exact; };
        std::vector<Vertex> vertices;
        auto append=[&](const Ring& ring,std::size_t r) {
            if (ring.size()<3) throw std::invalid_argument("endpoint index needs nonempty polygon rings");
            for (std::size_t i=0;i<ring.size();++i)
                vertices.push_back({{r,i},ring[i],event_geometry::exact(ring[i])});
        };
        append(polygon.outer,0);
        for (std::size_t r=0;r<polygon.holes.size();++r) append(polygon.holes[r],r+1);
        work_.vertices=vertices.size();
        std::map<EventAngle,std::vector<EndpointIndexWitness>> by_time;
        for (const auto& v:vertices) {
            if (v.ref==source) continue;
            if (v.exact==exact_source)
                throw std::invalid_argument("endpoint index source coincides with another vertex");
            for (unsigned quadrant=0;quadrant<4;++quadrant) {
                ++work_.equations;
                const auto equation=foot_vertex_equation(exact_source,v.exact,exact_begin,exact_end,quadrant,foot);
                const auto roots=nonnegative_roots(equation.numerator);
                // For a nonzero edge and distinct u,v, the moving hinge traces
                // a nondegenerate diameter circle, not a line. Persistent
                // equality is impossible under this index's input contract.
                if (roots.persistent_equality)
                    throw std::logic_error("persistent endpoint equality is not an isolated event");
                for (const auto& root:roots.isolated) {
                    ++work_.isolated_roots;
                    const auto angle=EventAngle::at(0,quadrant,root);
                    std::optional<AlgebraicPoint> intersection;
                    if (const auto* ray=prepared->closed_ray_at(angle)) {
                        if (ray->parameter<=0 || std::find(ray->incident_edges.begin(),ray->incident_edges.end(),foot_edge)==ray->incident_edges.end()) {
                            ++work_.rejected_foot; continue;
                        }
                        const auto p=quarter_coordinates(ray->point,quadrant);
                        const auto t=QuadraticValue::generator(root);
                        intersection=AlgebraicPoint{QuadraticValue(p.x)+t*QuadraticValue(p.y),
                                                   QuadraticValue(p.y)-t*QuadraticValue(p.x)};
                    } else {
                        const auto owner=prepared->side_at(angle,true);
                        if (!owner.active || owner.edge!=foot_edge) { ++work_.rejected_foot; continue; }
                        intersection=fixed_edge_ray_foot(polygon,source,foot_edge,angle,foot);
                    }
                    const auto u=algebraic_local_point(source_point,angle);
                    const auto point=algebraic_local_point(v.point,angle);
                    // At a parallel primary-ray/support key the cleared
                    // numerator can vanish without the CLOSED foot aligning
                    // with v. Check the actual finite foot, not its 0/0 formula.
                    if (!(foot==RayFootKind::left ? intersection->x==point.x && point.y<=u.y :
                                                   intersection->y==point.y && point.x<=u.x)) {
                        ++work_.rejected_quadrant; continue;
                    }
                    ++work_.visibility_tests;
                    if (!algebraic_segment_contained(polygon,angle,*intersection,point)) {
                        ++work_.rejected_visibility;
                        continue;
                    }
                    const auto p=algebraic_local_point(support.first,angle);
                    const auto q=algebraic_local_point(support.second,angle);
                    const bool parallel=foot==RayFootKind::left ? p.y==q.y : p.x==q.x;
                    const bool boundary=parallel ||
                        (intersection->x==p.x && intersection->y==p.y) ||
                        (intersection->x==q.x && intersection->y==q.y);
                    const int before=parallel ? 1 : side_sign(equation.numerator,angle,false)*side_sign(equation.denominator,angle,false);
                    const int after=parallel ? 1 : side_sign(equation.numerator,angle,true)*side_sign(equation.denominator,angle,true);
                    if (!before || !after) throw std::logic_error("endpoint incidence lacks isolated one-sided signs");
                    const auto kind=before>0 && after<0 ? EndpointIncidenceKind::entry :
                                    before<0 && after>0 ? EndpointIncidenceKind::loss : EndpointIncidenceKind::touch;
                    bool ray_tie=false;
                    for (const auto& other:vertices) {
                        if (other.ref==source) continue;
                        const auto w=algebraic_local_point(other.point,angle);
                        if (foot==RayFootKind::left ?
                            w.y==u.y && intersection->x<w.x && w.x<u.x :
                            w.x==u.x && intersection->y<w.y && w.y<u.y) { ray_tie=true; break; }
                    }
                    const bool alignment=foot==RayFootKind::left ? p.x==q.x : p.y==q.y;
                    by_time[angle].push_back({v.ref,kind,ray_tie,alignment,boundary});
                    ++work_.retained_witnesses;
                }
            }
        }
        moments_.reserve(by_time.size());
        for (auto& item:by_time) moments_.push_back({item.first,std::move(item.second)});
    }

    paper::VertexRef source() const noexcept { return source_; }
    paper::EdgeRef foot_edge() const noexcept { return foot_edge_; }
    RayFootKind foot() const noexcept { return foot_; }
    const EndpointIndexBuildWork& work() const noexcept { return work_; }
    // Keys are in the local chain chart, lap zero. Use queries below for
    // global directed keys, right-chain shifts and periodic reuse.
    const std::vector<EndpointIndexMoment>& moments() const noexcept { return moments_; }

    // Strict successor. Returning null means this LIST is empty, not that the
    // staircase has no other events. A nonempty list repeats every full turn.
    // Competing V(v)/source-ray events must preempt this candidate when earlier.
    // Work counters accumulate across queries when supplied by the caller.
    std::optional<EndpointIndexMoment> next_after(const EventAngle& global_after,bool right=false,
                                                 EndpointIndexQueryWork* work=nullptr) const {
        if (moments_.empty()) return std::nullopt;
        const auto local=right ? global_after.shifted_quarters(1) : global_after;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto it=std::upper_bound(moments_.begin(),moments_.end(),key,
            [&](const EventAngle& value,const EndpointIndexMoment& item) {
                if (work) ++work->comparisons;
                return value<item.angle;
            });
        auto lap=local.lap();
        if (it==moments_.end()) {
            if (lap==std::numeric_limits<std::int64_t>::max())
                throw std::overflow_error("endpoint successor exceeds directed lap range");
            ++lap;
        }
        return at_lap(it==moments_.end() ? moments_.front() : *it,lap,right);
    }

    // Explicit same-time lookup for initialization/closure. next_after MUST
    // NOT be used to silently discard unprocessed witnesses at the current key.
    std::optional<EndpointIndexMoment> at_angle(const EventAngle& global_angle,bool right=false,
                                               EndpointIndexQueryWork* work=nullptr) const {
        if (moments_.empty()) return std::nullopt;
        const auto local=right ? global_angle.shifted_quarters(1) : global_angle;
        const auto key=EventAngle::at(0,local.quadrant(),local.coordinate());
        const auto it=std::lower_bound(moments_.begin(),moments_.end(),key,
            [&](const EndpointIndexMoment& item,const EventAngle& value) {
                if (work) ++work->comparisons;
                return item.angle<value;
            });
        if (it==moments_.end()) return std::nullopt;
        if (work) ++work->comparisons;
        if (it->angle!=key) return std::nullopt;
        return at_lap(*it,local.lap(),right);
    }

private:
    static EndpointIndexMoment at_lap(const EndpointIndexMoment& moment,std::int64_t lap,bool right) {
        auto angle=EventAngle::at(lap,moment.angle.quadrant(),moment.angle.coordinate());
        if (right) angle=angle.shifted_quarters(-1);
        return {std::move(angle),moment.witnesses};
    }
    paper::VertexRef source_;
    paper::EdgeRef foot_edge_;
    RayFootKind foot_;
    EndpointIndexBuildWork work_;
    std::vector<EndpointIndexMoment> moments_;
};

} // namespace projectmir::detail::events
