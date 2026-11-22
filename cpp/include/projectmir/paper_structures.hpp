#pragma once

#include "projectmir/rectangles.hpp"

#include <memory>
#include <optional>
#include <queue>
#include <vector>

namespace projectmir::paper {

/// Stable reference to a polygon vertex.
///
/// Ring 0 is `Polygon::outer`; ring r > 0 is `Polygon::holes[r - 1]`.
struct VertexRef {
    std::size_t ring{};
    std::size_t vertex{};
    friend bool operator==(VertexRef a, VertexRef b) {
        return a.ring == b.ring && a.vertex == b.vertex;
    }
    friend bool operator!=(VertexRef a, VertexRef b) { return !(a == b); }
};

/// Stable reference to the directed boundary edge beginning at `edge`.
/// Ring numbering follows `VertexRef`.
struct EdgeRef {
    std::size_t ring{};
    std::size_t edge{};
    friend bool operator==(EdgeRef a, EdgeRef b) {
        return a.ring == b.ring && a.edge == b.edge;
    }
    friend bool operator!=(EdgeRef a, EdgeRef b) { return !(a == b); }
};

/// A combinatorial change encountered while C_theta rotates through [0, pi/2).
enum class EventKind {
    step,              // merge/split or hinge/oblique transition
    ray,               // a source ray meets a polygon vertex
    shift,             // steps inserted/deleted as part of a ray event
    double_staircase   // tips of the two staircases become axis-aligned
};

/// The role of a vertex in the materialised staircase chain.
///
/// The paper calls every reflex polygon vertex on a staircase a *tip*. Thus a
/// tip is a specialised polygon vertex, whereas a hinge generally lies in the
/// polygon interior. A ray foot can coincide with a polygon vertex at an event.
enum class StaircaseVertexKind { ray_foot, polygon_vertex, tip, hinge };

/// Geometric type of one link in the staircase chain.
enum class StaircaseSegmentKind { horizontal, vertical, oblique };

/// Result of intersecting a directed ray `source + t * direction`, t > 0,
/// with the polygon boundary.
struct RayHit {
    Point point;          ///< First boundary point hit.
    std::size_t ring{};   ///< Ring containing the hit edge.
    std::size_t edge{};   ///< Start-vertex index of the hit edge.
    double distance{};    ///< Ray parameter t, not Euclidean distance unless direction is unit length.
};

/// Direction-independent ray-shooting index for a fixed polygon.
///
/// Polygon-vertex sources are preprocessed into angular intervals. Queries
/// from other points remain supported by an O(n) scan. The index returns the
/// first positive boundary intersection; callers deciding whether a boundary
/// ray immediately leaves P must separately inspect the ray's initial portion.
class RayShootingIndex {
public:
    /// Preprocess all outer- and hole-boundary edges and polygon vertices.
    explicit RayShootingIndex(const Polygon& polygon);

    /// Shoot a ray and return its first positive boundary intersection.
    ///
    /// Returns `nullopt` for a zero direction or when the ray never intersects
    /// the boundary. Direction need not have unit length.
    std::optional<RayHit> shoot(Point source, Point direction) const;
private:
    struct Impl;
    std::shared_ptr<const Impl> impl_;
};

/// Polygon vertices visible from an outer-ring source vertex.
///
/// The paper's V(p) is a continuous polygonal region. This compact structure
/// stores the subset needed by current contact enumeration: indices of outer
/// vertices q for which the closed segment pq is contained in P.
struct VisibilityRegion {
    Point source; ///< The queried outer-ring vertex.
    std::vector<std::size_t> visible_outer_vertices; ///< Does not repeat the source index.
};

/// One vertex of the fully materialised staircase chain.
struct StaircaseVertex {
    Point point; ///< World-coordinate position.
    StaircaseVertexKind kind{StaircaseVertexKind::hinge};
    /// Set for both `polygon_vertex` and `tip`.
    std::optional<VertexRef> polygon_vertex;
    bool is_tip{}; ///< Convenience equivalent to `kind == tip`.
};

/// One maximal link between adjacent entries in `Staircase::vertices`.
struct StaircaseSegment {
    std::size_t from{}; ///< Index into `Staircase::vertices`.
    std::size_t to{};   ///< Index into `Staircase::vertices`.
    StaircaseSegmentKind kind{StaircaseSegmentKind::horizontal};
    std::optional<EdgeRef> boundary_edge; ///< Set exactly for oblique segments.
};

/// Portion between consecutive extremal vertices, as in Section 4.1.
struct StaircaseStep {
    std::size_t upper_vertex{}; ///< Extremal index in `Staircase::vertices`.
    std::size_t lower_vertex{}; ///< Next extremal index along the chain.
    std::optional<EdgeRef> oblique_edge; ///< Present for the paper's type-(B) step.
    bool upper_is_tip{};
    bool lower_is_tip{};
};

/// Staircase S_theta(u), ordered from the left foot to the down foot.
struct Staircase {
    Point source;          ///< Anchor u in world coordinates.
    double orientation{}; ///< theta in radians; coordinates are measured in C_theta.
    Point left_foot;       ///< Paper notation: eta-bar(u).
    Point down_foot;       ///< Paper notation: delta-bar(u).
    /// Nondecreasing x and nonincreasing y in C_orientation.
    std::vector<StaircaseVertex> vertices;
    std::vector<StaircaseSegment> segments;
    std::vector<StaircaseStep> steps;
};

/// The pair maintained for type-B contacts in Section 4.3.
struct DoubleStaircase {
    Staircase lower_left;   // S_theta(u)
    Staircase lower_right;  // S_(theta + pi/2)(u)
};

/// Event-map record. Optional topology fields depend on `kind`.
struct Event {
    double orientation{}; ///< Canonical angle in [0, pi/2).
    EventKind kind{};
    VertexRef source{}; ///< Reflex vertex whose queue consumes the event.
    std::optional<VertexRef> first;  ///< First participating vertex, if any.
    std::optional<VertexRef> second; ///< Second participating vertex, if any.
    std::optional<EdgeRef> edge;     ///< Boundary edge involved in a circle event.
    Point witness{}; ///< Hinge/circle intersection when one exists.
    bool operator>(const Event& other) const { return orientation > other.orientation; }
};

using EventQueue = std::priority_queue<Event, std::vector<Event>, std::greater<Event>>;

/// Static counterpart of the event map in Sections 4.2--4.3.
///
/// It records ray/shift events per reflex source, C(a,b) hinge events, and
/// visible-vertex alignments. Orientations are canonical modulo pi/2 because
/// swapping the x/y axes does not create a new *rectangle* orientation. A
/// directed staircase itself is not pi/2-periodic; the algorithm also relabels
/// rectangle sides when it uses this symmetry.
class EventMap {
public:
    /// Construct all critical-event candidates for a preprocessed polygon.
    explicit EventMap(const Polygon& polygon, double tolerance);
    /// Reuse reflex classification from shared polygon preprocessing.
    /// The supplied references must contain all and only reflex vertices at
    /// this tolerance, ordered by ring and then vertex index.
    EventMap(const Polygon& polygon, double tolerance,
             const std::vector<VertexRef>& reflex_vertices);
    /// Unique canonical orientations in increasing order, including zero.
    const std::vector<double>& orientations() const { return orientations_; }
    /// All static event records before source filtering.
    const std::vector<Event>& events() const { return events_; }
    /// Reflex vertices on the outer boundary and hole boundaries.
    const std::vector<VertexRef>& reflex_vertices() const { return reflex_vertices_; }
    /// Return relevant events for one reflex source in increasing orientation.
    EventQueue queue_for(VertexRef reflex_vertex) const;
    /// Convenience overload for an outer-ring vertex index.
    EventQueue queue_for(std::size_t outer_reflex_vertex) const {
        return queue_for(VertexRef{0, outer_reflex_vertex});
    }
private:
    std::vector<double> orientations_;
    std::vector<Event> events_;
    std::vector<VertexRef> reflex_vertices_;
    std::vector<std::vector<VertexRef>> visible_vertices_;
};

/// Compute the visible outer vertices from `outer_vertex`, building a temporary
/// ray-shooting index. Throws `std::out_of_range` for an invalid vertex index.
VisibilityRegion visibility_region(const Polygon&, std::size_t outer_vertex, double tolerance);

/// As above, reusing a previously constructed index for repeated queries.
VisibilityRegion visibility_region(const Polygon&, const RayShootingIndex&,
                                   std::size_t outer_vertex, double tolerance);

/// Construct S_theta(source) from the anchored-rectangle feasibility frontier.
/// The input polygon is expected to be validated, normalised, and oriented.
Staircase staircase(const Polygon&, Point source, double orientation, double tolerance);

/// As above, reusing polygon ray preprocessing across sources and angles.
Staircase staircase(const Polygon&, const RayShootingIndex&, Point source,
                    double orientation, double tolerance);

/// Construct both S_theta(source) and S_(theta + pi/2)(source).
DoubleStaircase double_staircase(const Polygon&, Point source, double orientation, double tolerance);

/// Construct both directed chains with shared ray preprocessing.
DoubleStaircase double_staircase(const Polygon&, const RayShootingIndex&, Point source,
                                double orientation, double tolerance);

} // namespace projectmir::paper
