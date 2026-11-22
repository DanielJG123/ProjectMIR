#include "internal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>

namespace projectmir::paper {
namespace {
// Rectangles have unoriented perpendicular axes. Rotating C_theta by pi/2
// swaps axis names without introducing a new rectangle orientation. Note that
// a directed staircase is not itself pi/2-periodic: using this canonical angle
// also relies on the paper's relabelling of rectangle sides.
double canonical(double a) {
    const double period = detail::pi / 2.0;
    a = std::fmod(a, period);
    return a < 0 ? a + period : a;
}

// Visit every directed ring edge using the public ring-number convention.
template<class F> void edges(const Polygon& p, F&& f) {
    auto ring = [&](const Ring& r, std::size_t id) {
        for (std::size_t i=0; i<r.size(); ++i) f(r[i],r[(i+1)%r.size()],id,i);
    };
    ring(p.outer,0); for(std::size_t i=0;i<p.holes.size();++i) ring(p.holes[i],i+1);
}

constexpr std::size_t no_edge = std::numeric_limits<std::size_t>::max();
constexpr double angular_epsilon = 1e-12;

double ray_angle(Point direction) {
    double angle=std::atan2(direction.y,direction.x);
    return angle < 0 ? angle+2*detail::pi : angle;
}

bool same_point(Point a,Point b) { return a.x==b.x && a.y==b.y; }

// Solve source + t*direction == a + u*(b-a), accepting t > 0 and u in [0,1].
std::optional<double> ray_parameter(Point source,Point direction,Point a,Point b) {
    const Point edge=detail::sub(b,a), offset=detail::sub(a,source);
    const double denominator=detail::cross(direction,edge);
    if(std::abs(denominator)<1e-15) return std::nullopt;
    const double t=detail::cross(offset,edge)/denominator;
    const double u=detail::cross(offset,direction)/denominator;
    if(t<=1e-12 || u < -1e-12 || u > 1+1e-12) return std::nullopt;
    return t;
}

const Ring& ring_at(const Polygon& p, std::size_t ring) {
    return ring == 0 ? p.outer : p.holes.at(ring - 1);
}

Point vertex_at(const Polygon& p, VertexRef ref) {
    return ring_at(p, ref.ring).at(ref.vertex);
}

struct IndexedVertex { VertexRef ref; Point point; };

std::vector<IndexedVertex> polygon_vertices(const Polygon& p) {
    std::vector<IndexedVertex> result;
    auto append = [&](const Ring& ring, std::size_t ring_id) {
        for (std::size_t i = 0; i < ring.size(); ++i)
            result.push_back({{ring_id, i}, ring[i]});
    };
    append(p.outer, 0);
    for (std::size_t i = 0; i < p.holes.size(); ++i) append(p.holes[i], i + 1);
    return result;
}

std::vector<VertexRef> classified_reflex_vertices(const Polygon& p, double tolerance) {
    std::vector<VertexRef> result;
    auto append = [&](const Ring& ring, std::size_t ring_id) {
        for (std::size_t i = 0; i < ring.size(); ++i)
            if (detail::is_reflex(ring, i, tolerance)) result.push_back({ring_id, i});
    };
    append(p.outer, 0);
    for (std::size_t i = 0; i < p.holes.size(); ++i) append(p.holes[i], i + 1);
    return result;
}

bool close_point(Point a, Point b, double tolerance) {
    return detail::norm2(detail::sub(a, b)) <= tolerance * tolerance;
}

// Intersections of segment ab with the circle having pq as a diameter.  The
// right-angle (Thales) circle is precisely the locus of a staircase hinge for
// extremal vertices p and q used in the paper's C(p,q) and L(p,e) lists.
std::vector<Point> diameter_circle_intersections(Point p, Point q, Point a, Point b,
                                                 double tolerance) {
    const Point center = detail::mul(detail::add(p, q), .5);
    const double radius2 = detail::norm2(detail::sub(p, q)) * .25;
    const Point d = detail::sub(b, a);
    const Point f = detail::sub(a, center);
    const double aa = detail::norm2(d);
    if (aa <= tolerance * tolerance || radius2 <= tolerance * tolerance) return {};
    const double bb = 2.0 * detail::dot(f, d);
    const double cc = detail::norm2(f) - radius2;
    double discriminant = bb * bb - 4.0 * aa * cc;
    if (discriminant < -tolerance * std::max(1.0, aa)) return {};
    discriminant = std::max(0.0, discriminant);
    const double root = std::sqrt(discriminant);
    std::vector<Point> result;
    for (double t : {(-bb - root) / (2.0 * aa), (-bb + root) / (2.0 * aa)}) {
        if (t >= -tolerance && t <= 1.0 + tolerance) {
            const Point hit = detail::add(a, detail::mul(d, std::clamp(t, 0.0, 1.0)));
            if (result.empty() || !close_point(result.front(), hit, tolerance)) result.push_back(hit);
        }
    }
    return result;
}
}

struct RayShootingIndex::Impl {
    struct IndexedEdge { Point a,b; std::size_t ring,edge; };
    struct SourceIndex {
        Point source;
        std::vector<double> boundaries;
        std::vector<std::size_t> interval_edges;
        std::vector<std::vector<std::size_t>> event_edges;
    };

    explicit Impl(const Polygon& polygon) : polygon_(polygon) {
        edges(polygon_,[&](Point a,Point b,std::size_t ring,std::size_t edge) {
            edges_.push_back({a,b,ring,edge});
        });
        auto add_ring=[&](const Ring& ring) {
            for(Point source:ring) {
                const auto key=std::pair{source.x,source.y};
                if(source_lookup_.find(key)!=source_lookup_.end()) continue;
                source_lookup_.emplace(key,sources_.size());
                sources_.push_back(build_source(source));
            }
        };
        add_ring(polygon_.outer);
        for(const Ring& hole:polygon_.holes) add_ring(hole);
    }

    SourceIndex build_source(Point source) const {
        SourceIndex result;
        result.source=source;
        for(const IndexedEdge& edge:edges_) {
            if(!same_point(edge.a,source)) result.boundaries.push_back(ray_angle(detail::sub(edge.a,source)));
            if(!same_point(edge.b,source)) result.boundaries.push_back(ray_angle(detail::sub(edge.b,source)));
        }
        std::sort(result.boundaries.begin(),result.boundaries.end());
        result.boundaries.erase(std::unique(result.boundaries.begin(),result.boundaries.end(),[](double a,double b) {
            return std::abs(a-b)<=angular_epsilon;
        }),result.boundaries.end());
        const std::size_t count=result.boundaries.size();
        result.interval_edges.assign(count,no_edge);
        result.event_edges.resize(count);
        if(count==0) return result;

        std::vector<std::vector<std::size_t>> changes(count);
        for(std::size_t id=0;id<edges_.size();++id) {
            const IndexedEdge& edge=edges_[id];
            if(same_point(edge.a,source)||same_point(edge.b,source)) continue;
            for(Point endpoint:{edge.a,edge.b}) {
                const double angle=ray_angle(detail::sub(endpoint,source));
                auto at=std::lower_bound(result.boundaries.begin(),result.boundaries.end(),angle-angular_epsilon);
                std::size_t event=static_cast<std::size_t>(at-result.boundaries.begin());
                if(event==count || std::abs(result.boundaries[event]-angle)>angular_epsilon) continue;
                changes[event].push_back(id);
                result.event_edges[event].push_back(id);
            }
        }

        auto middle=[&](std::size_t interval) {
            const double begin=result.boundaries[interval];
            double end=interval+1<count?result.boundaries[interval+1]:result.boundaries[0]+2*detail::pi;
            double value=(begin+end)*.5;
            return value>=2*detail::pi?value-2*detail::pi:value;
        };
        double comparison_angle=middle(0);
        struct Nearer {
            const std::vector<IndexedEdge>* edges;
            Point source;
            const double* angle;
            bool operator()(std::size_t lhs,std::size_t rhs) const {
                const Point direction{std::cos(*angle),std::sin(*angle)};
                const auto lt=ray_parameter(source,direction,(*edges)[lhs].a,(*edges)[lhs].b);
                const auto rt=ray_parameter(source,direction,(*edges)[rhs].a,(*edges)[rhs].b);
                const double ld=lt.value_or(std::numeric_limits<double>::infinity());
                const double rd=rt.value_or(std::numeric_limits<double>::infinity());
                return ld==rd?lhs<rhs:ld<rd;
            }
        };
        using ActiveSet=std::set<std::size_t,Nearer>;
        ActiveSet active(Nearer{&edges_,source,&comparison_angle});
        using Iterator=ActiveSet::iterator;
        std::unordered_map<std::size_t,Iterator> positions;
        auto direction_at=[&](double angle) { return Point{std::cos(angle),std::sin(angle)}; };
        const Point initial_direction=direction_at(comparison_angle);
        for(std::size_t id=0;id<edges_.size();++id) {
            const IndexedEdge& edge=edges_[id];
            if(same_point(edge.a,source)||same_point(edge.b,source)) continue;
            if(ray_parameter(source,initial_direction,edge.a,edge.b)) {
                auto [iterator,inserted]=active.insert(id);
                if(inserted) positions.emplace(id,iterator);
            }
        }
        result.interval_edges[0]=active.empty()?no_edge:*active.begin();

        for(std::size_t interval=1;interval<count;++interval) {
            const double next_angle=middle(interval);
            const Point next_direction=direction_at(next_angle);
            const std::size_t event=interval;
            std::vector<std::size_t> additions;
            for(std::size_t id:changes[event]) {
                const IndexedEdge& edge=edges_[id];
                const bool next_active=ray_parameter(source,next_direction,edge.a,edge.b).has_value();
                const auto position=positions.find(id);
                if(position!=positions.end()&&!next_active) {
                    active.erase(position->second);
                    positions.erase(position);
                } else if(position==positions.end()&&next_active) additions.push_back(id);
            }
            comparison_angle=next_angle;
            for(std::size_t id:additions) {
                auto [iterator,inserted]=active.insert(id);
                if(inserted) positions.emplace(id,iterator);
            }
            result.interval_edges[interval]=active.empty()?no_edge:*active.begin();
        }
        return result;
    }

    std::optional<RayHit> hit_from_candidates(Point source,Point direction,
                                               const std::vector<std::size_t>& candidates) const {
        std::optional<RayHit> best;
        for(std::size_t id:candidates) {
            if(id==no_edge) continue;
            const IndexedEdge& edge=edges_[id];
            const auto distance=ray_parameter(source,direction,edge.a,edge.b);
            if(distance&&(!best||*distance<best->distance))
                best=RayHit{detail::add(source,detail::mul(direction,*distance)),edge.ring,edge.edge,*distance};
        }
        return best;
    }

    Polygon polygon_;
    std::vector<IndexedEdge> edges_;
    std::vector<SourceIndex> sources_;
    std::map<std::pair<double,double>,std::size_t> source_lookup_;
};

RayShootingIndex::RayShootingIndex(const Polygon& polygon)
    : impl_(std::make_shared<Impl>(polygon)) {}

std::optional<RayHit> RayShootingIndex::shoot(Point source, Point direction) const {
    const double dd = detail::norm2(direction);
    if (dd == 0) return std::nullopt;
    const auto source_position=impl_->source_lookup_.find({source.x,source.y});
    if(source_position==impl_->source_lookup_.end()) {
        std::vector<std::size_t> all(impl_->edges_.size());
        for(std::size_t i=0;i<all.size();++i) all[i]=i;
        return impl_->hit_from_candidates(source,direction,all);
    }

    const Impl::SourceIndex& index=impl_->sources_[source_position->second];
    if(index.boundaries.empty()) return std::nullopt;
    const double angle=ray_angle(direction);
    auto upper=std::upper_bound(index.boundaries.begin(),index.boundaries.end(),angle);
    std::size_t interval=upper==index.boundaries.begin()?index.boundaries.size()-1:
                         static_cast<std::size_t>(upper-index.boundaries.begin()-1);
    std::vector<std::size_t> candidates{index.interval_edges[interval]};
    const std::size_t after=upper==index.boundaries.end()?0:
                            static_cast<std::size_t>(upper-index.boundaries.begin());
    const std::array<std::size_t,2> nearby_events{
        interval,after
    };
    for(std::size_t event:nearby_events) {
        double difference=std::abs(angle-index.boundaries[event]);
        difference=std::min(difference,2*detail::pi-difference);
        if(difference<=angular_epsilon) {
            candidates.insert(candidates.end(),index.event_edges[event].begin(),index.event_edges[event].end());
            candidates.push_back(index.interval_edges[event]);
            candidates.push_back(index.interval_edges[(event+index.boundaries.size()-1)%index.boundaries.size()]);
            break;
        }
    }
    std::sort(candidates.begin(),candidates.end());
    candidates.erase(std::unique(candidates.begin(),candidates.end()),candidates.end());
    return impl_->hit_from_candidates(source,direction,candidates);
}

VisibilityRegion visibility_region(const Polygon& p, std::size_t v, double tolerance) {
    const RayShootingIndex rays(p);
    return visibility_region(p,rays,v,tolerance);
}

VisibilityRegion visibility_region(const Polygon& p,const RayShootingIndex& rays,
                                   std::size_t v,double tolerance) {
    VisibilityRegion result{p.outer.at(v),{}};
    const Point source=p.outer.at(v);
    for (std::size_t i=0;i<p.outer.size();++i) {
        if(i==v) continue;
        const Point direction=detail::sub(p.outer[i],source);
        const auto hit=rays.shoot(source,direction);
        const double target_distance=std::sqrt(detail::norm2(direction));
        const bool unobstructed=hit &&
            std::sqrt(detail::norm2(detail::sub(hit->point,source)))+tolerance>=target_distance;
        // The distance test rejects an earlier boundary hit cheaply.  The
        // full closed-segment predicate is still necessary at reflex vertices:
        // a ray can touch a vertex and continue outside without a proper edge
        // crossing.  This also makes the routine correct for reflex sources.
        if(unobstructed&&detail::segment_in_polygon(p,source,p.outer[i],tolerance))
            result.visible_outer_vertices.push_back(i);
    }
    return result;
}

Staircase staircase(const Polygon& p, Point source, double orientation, double tolerance) {
    const RayShootingIndex rays(p);
    return staircase(p, rays, source, orientation, tolerance);
}

Staircase staircase(const Polygon& p, const RayShootingIndex& rays, Point source,
                    double orientation, double tolerance) {
    Staircase result;
    result.source = source;
    result.orientation = orientation;
    const Point local_source = detail::rotate(source, -orientation);
    const Point left_direction = detail::rotate({-1, 0}, orientation);
    const Point down_direction = detail::rotate({0, -1}, orientation);
    const auto left_hit = rays.shoot(source, left_direction);
    const auto down_hit = rays.shoot(source, down_direction);

    // A ray from a boundary vertex can point immediately outside and later
    // re-enter.  Such a later intersection is not a paper ray foot: the ray
    // escaped at its source.  Test its open first half to distinguish it.
    auto valid_foot = [&](const std::optional<RayHit>& hit) {
        if (!hit) return source;
        const Point middle = detail::mul(detail::add(source, hit->point), .5);
        return detail::point_in_polygon(p, middle, tolerance, true) ? hit->point : source;
    };
    result.left_foot = valid_foot(left_hit);
    result.down_foot = valid_foot(down_hit);
    Point left = detail::rotate(result.left_foot, -orientation);
    Point down = detail::rotate(result.down_foot, -orientation);

    struct LocalEdge { Point a, b; EdgeRef ref; };
    std::vector<LocalEdge> local_edges;
    auto append_ring = [&](const Ring& ring, std::size_t ring_id) {
        for (std::size_t i = 0; i < ring.size(); ++i)
            local_edges.push_back({detail::rotate(ring[i], -orientation),
                                   detail::rotate(ring[(i + 1) % ring.size()], -orientation),
                                   {ring_id, i}});
    };
    append_ring(p.outer, 0);
    for (std::size_t r = 0; r < p.holes.size(); ++r) append_ring(p.holes[r], r + 1);

    struct Piece { double high, low; LocalEdge edge; };
    std::vector<double> levels{local_source.y, down.y};
    for (const LocalEdge& edge : local_edges) for (Point endpoint : {edge.a, edge.b})
        if (endpoint.y < local_source.y - tolerance && endpoint.y > down.y + tolerance)
            levels.push_back(endpoint.y);
    std::sort(levels.begin(), levels.end(), std::greater<double>());
    levels.erase(std::unique(levels.begin(), levels.end(), [&](double a, double b) {
        return std::abs(a - b) <= tolerance;
    }), levels.end());

    auto x_on_edge = [](const LocalEdge& edge, double y) {
        const double t = (y - edge.a.y) / (edge.b.y - edge.a.y);
        return edge.a.x + t * (edge.b.x - edge.a.x);
    };
    std::vector<Piece> pieces;
    for (std::size_t i = 0; i + 1 < levels.size(); ++i) {
        const double high = levels[i], low = levels[i + 1], middle = (high + low) * .5;
        const LocalEdge* nearest = nullptr;
        double nearest_x = -std::numeric_limits<double>::infinity();
        for (const LocalEdge& edge : local_edges) {
            if (std::abs(edge.a.y - edge.b.y) <= tolerance) continue;
            if (middle <= std::min(edge.a.y, edge.b.y) || middle >= std::max(edge.a.y, edge.b.y)) continue;
            const double x = x_on_edge(edge, middle);
            // The vertical source ray may itself lie on a polygon edge.  Its
            // intersection at x == u.x is the ray origin, not the first hit
            // encountered while travelling left.
            if (x < local_source.x - tolerance && x > nearest_x) {
                nearest_x = x;
                nearest = &edge;
            }
        }
        if (nearest) pieces.push_back({high, low, *nearest});
    }

    struct LocalNode { Point point; StaircaseSegmentKind incoming; std::optional<EdgeRef> edge; };
    std::vector<LocalNode> nodes;
    nodes.push_back({left, StaircaseSegmentKind::horizontal, std::nullopt});
    auto append = [&](Point point, StaircaseSegmentKind kind, std::optional<EdgeRef> edge = std::nullopt) {
        if (close_point(nodes.back().point, point, tolerance)) return;
        nodes.push_back({point, kind, edge});
    };

    double maximum_x = left.x;
    double current_y = local_source.y;
    for (const Piece& piece : pieces) {
        if (piece.high < current_y - tolerance)
            append({maximum_x, piece.high}, StaircaseSegmentKind::vertical);
        current_y = piece.high;
        double high_x = x_on_edge(piece.edge, piece.high);
        double low_x = x_on_edge(piece.edge, piece.low);

        // A horizontal jump is the discontinuity of the first-left-hit edge
        // at a polygon vertex (the paper's append/delete boundary-chain case).
        if (high_x > maximum_x + tolerance) {
            append({high_x, current_y}, StaircaseSegmentKind::horizontal);
            maximum_x = high_x;
        }

        if (low_x <= maximum_x + tolerance || low_x <= high_x + tolerance) {
            append({maximum_x, piece.low}, StaircaseSegmentKind::vertical);
        } else {
            // L(y) crosses the old running maximum once, then the staircase
            // follows this polygon edge as an oblique segment.
            if (high_x < maximum_x - tolerance) {
                const double fraction = (maximum_x - high_x) / (low_x - high_x);
                const double crossing_y = piece.high + fraction * (piece.low - piece.high);
                append({maximum_x, crossing_y}, StaircaseSegmentKind::vertical);
            }
            append({low_x, piece.low}, StaircaseSegmentKind::oblique, piece.edge.ref);
            maximum_x = low_x;
        }
        current_y = piece.low;
    }
    if (current_y > down.y + tolerance)
        append({maximum_x, down.y}, StaircaseSegmentKind::vertical);
    if (down.x > maximum_x + tolerance)
        append(down, StaircaseSegmentKind::horizontal);
    else if (!close_point(nodes.back().point, down, tolerance))
        append(down, StaircaseSegmentKind::horizontal);

    // Classify chain vertices only after constructing the geometry.  The two
    // feet are extremal by definition; every polygon vertex on the chain is
    // another extremal, and all remaining turns are hinges.
    const auto vertices = polygon_vertices(p);
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        StaircaseVertex vertex;
        vertex.point = detail::rotate(nodes[i].point, orientation);
        vertex.kind = (i == 0 || i + 1 == nodes.size())
                          ? StaircaseVertexKind::ray_foot
                          : StaircaseVertexKind::hinge;
        for (const IndexedVertex& candidate : vertices) {
            if (!close_point(vertex.point, candidate.point, tolerance)) continue;
            vertex.kind = StaircaseVertexKind::polygon_vertex;
            vertex.polygon_vertex = candidate.ref;
            const Ring& ring = ring_at(p, candidate.ref.ring);
            vertex.is_tip = detail::is_reflex(ring, candidate.ref.vertex, tolerance);
            if (vertex.is_tip) vertex.kind = StaircaseVertexKind::tip;
            break;
        }
        result.vertices.push_back(vertex);
        if (i > 0) result.segments.push_back({i - 1, i, nodes[i].incoming, nodes[i].edge});
    }

    std::vector<std::size_t> extremal;
    for (std::size_t i = 0; i < result.vertices.size(); ++i)
        if (i == 0 || i + 1 == result.vertices.size() ||
            result.vertices[i].kind == StaircaseVertexKind::polygon_vertex ||
            result.vertices[i].kind == StaircaseVertexKind::tip)
            extremal.push_back(i);
    for (std::size_t i = 0; i + 1 < extremal.size(); ++i) {
        std::optional<EdgeRef> oblique;
        for (std::size_t s = extremal[i]; s < extremal[i + 1]; ++s)
            if (result.segments[s].kind == StaircaseSegmentKind::oblique)
                oblique = result.segments[s].boundary_edge;
        result.steps.push_back({extremal[i], extremal[i + 1], oblique,
                                result.vertices[extremal[i]].is_tip,
                                result.vertices[extremal[i + 1]].is_tip});
    }
    return result;
}

DoubleStaircase double_staircase(const Polygon& p, Point source, double angle, double tolerance) {
    const RayShootingIndex rays(p);
    return double_staircase(p, rays, source, angle, tolerance);
}

DoubleStaircase double_staircase(const Polygon& p, const RayShootingIndex& rays,
                                Point source, double angle, double tolerance) {
    return {staircase(p,rays,source,angle,tolerance),
            staircase(p,rays,source,angle+detail::pi/2,tolerance)};
}

EventMap::EventMap(const Polygon& p, double tolerance)
    : EventMap(p, tolerance, classified_reflex_vertices(p, tolerance)) {}

EventMap::EventMap(const Polygon& p, double tolerance,
                   const std::vector<VertexRef>& reflex_vertices)
    : reflex_vertices_(reflex_vertices) {
    const auto vertices = polygon_vertices(p);
    const VertexRef global{no_edge, no_edge};
    auto event_angle = [](Point a, Point b) {
        const Point d = detail::sub(b, a);
        return canonical(std::atan2(d.y, d.x));
    };

    // V(p), ray events, and the pairwise alignments used by a double
    // staircase. Visibility is tested geometrically; the map stores topology.
    for (VertexRef source_ref : reflex_vertices_) {
        const Point source = vertex_at(p, source_ref);
        std::vector<IndexedVertex> visible;
        for (const IndexedVertex& vertex : vertices) {
            if (vertex.ref == source_ref ||
                detail::segment_in_polygon(p, source, vertex.point, tolerance)) {
                visible.push_back(vertex);
                if (!(vertex.ref == source_ref))
                    events_.push_back({event_angle(source, vertex.point), EventKind::ray,
                                       source_ref, vertex.ref, std::nullopt, std::nullopt, vertex.point});
            }
        }
        std::vector<VertexRef> visible_refs;
        visible_refs.reserve(visible.size());
        for (const IndexedVertex& vertex : visible) visible_refs.push_back(vertex.ref);
        visible_vertices_.push_back(std::move(visible_refs));
        for (std::size_t i = 0; i < visible.size(); ++i)
            for (std::size_t j = i + 1; j < visible.size(); ++j) {
                // The same axis alignment is an ordinary merge/split
                // candidate within one staircase and a cross-staircase tip
                // alignment candidate within the double staircase.
                events_.push_back({event_angle(visible[i].point, visible[j].point),
                                   EventKind::step, source_ref,
                                   visible[i].ref, visible[j].ref, std::nullopt, {}});
                events_.push_back({event_angle(visible[i].point, visible[j].point),
                                   EventKind::double_staircase, source_ref,
                                   visible[i].ref, visible[j].ref, std::nullopt, {}});
            }

        // L(p,e): t and p are opposite points of a diameter circle. Its
        // intersection with e is the nested-ray hinge at a shift event.
        for (const IndexedVertex& target : vertices) {
            if (target.ref == source_ref) continue;
            edges(p, [&](Point a, Point b, std::size_t ring, std::size_t edge) {
                for (Point witness : diameter_circle_intersections(source, target.point, a, b, tolerance))
                    events_.push_back({event_angle(source, witness), EventKind::shift,
                                       source_ref, target.ref, std::nullopt, EdgeRef{ring, edge}, witness});
            });
        }
    }

    // C(a,b): an ordinary step changes between a hinge and an oblique piece
    // when its right-angle hinge meets a polygon edge. These records are
    // source-independent and are filtered dynamically by queue_for().
    for (std::size_t i = 0; i < reflex_vertices_.size(); ++i)
        for (std::size_t j = i + 1; j < reflex_vertices_.size(); ++j) {
            const Point a = vertex_at(p, reflex_vertices_[i]);
            const Point b = vertex_at(p, reflex_vertices_[j]);
            edges(p, [&](Point e0, Point e1, std::size_t ring, std::size_t edge) {
                for (Point witness : diameter_circle_intersections(a, b, e0, e1, tolerance))
                    events_.push_back({event_angle(a, witness), EventKind::step, global,
                                       reflex_vertices_[i], reflex_vertices_[j], EdgeRef{ring, edge}, witness});
            });
        }

    std::sort(events_.begin(), events_.end(), [](const Event& a, const Event& b) {
        return std::tie(a.orientation, a.kind, a.source.ring, a.source.vertex) <
               std::tie(b.orientation, b.kind, b.source.ring, b.source.vertex);
    });
    events_.erase(std::unique(events_.begin(), events_.end(), [&](const Event& a, const Event& b) {
        return std::abs(a.orientation - b.orientation) <= angular_epsilon &&
               a.kind == b.kind && a.source == b.source && a.first == b.first &&
               a.second == b.second && a.edge == b.edge;
    }), events_.end());
    orientations_.push_back(0.0);
    for (const Event& event : events_) orientations_.push_back(event.orientation);
    std::sort(orientations_.begin(), orientations_.end());
    orientations_.erase(std::unique(orientations_.begin(), orientations_.end(), [&](double a, double b) {
        return std::abs(a - b) <= std::max(angular_epsilon, tolerance * 1e-3);
    }), orientations_.end());
}

EventQueue EventMap::queue_for(VertexRef reflex) const {
    EventQueue queue;
    auto source_position = std::find(reflex_vertices_.begin(), reflex_vertices_.end(), reflex);
    const std::vector<VertexRef>* visible = source_position == reflex_vertices_.end()
        ? nullptr
        : &visible_vertices_[static_cast<std::size_t>(source_position - reflex_vertices_.begin())];
    auto is_visible = [&](const std::optional<VertexRef>& vertex) {
        return !vertex || (visible && std::find(visible->begin(), visible->end(), *vertex) != visible->end());
    };
    for (Event event : events_) {
        const bool global_step = event.source.ring == no_edge && event.kind == EventKind::step;
        if (!(event.source == reflex) && !global_step) continue;
        if (global_step && (!is_visible(event.first) || !is_visible(event.second))) continue;
        if (global_step) event.source = reflex;
        queue.push(event);
    }
    return queue;
}

} // namespace projectmir::paper
