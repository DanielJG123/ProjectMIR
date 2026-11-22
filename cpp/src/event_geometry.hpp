#pragma once

#include "projectmir/paper_structures.hpp"

#include "exact_number.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

// Correctness-first geometric prerequisite for the future event engine.
// This is deliberately private and does not change RayShootingIndex or the
// production solver. Polygon topology must already have been validated.
namespace projectmir::detail::event_geometry {

using Rational = exact_number::Rational;

struct ExactPoint {
    Rational x{};
    Rational y{};

    friend bool operator==(const ExactPoint& a, const ExactPoint& b) {
        return a.x == b.x && a.y == b.y;
    }
};

// Preserve the supplied binary floating-point value, rather than parsing a
// rounded decimal spelling. In particular, adjacent doubles stay distinct.
inline Rational exact(double value) {
    static_assert(std::numeric_limits<double>::radix == 2,
                  "exact conversion requires binary floating point");
    static_assert(std::numeric_limits<double>::digits < 63,
                  "double significand must fit in int64_t");
    if (!std::isfinite(value))
        throw std::invalid_argument("event geometry requires finite coordinates");
    if (value == 0) return Rational(0);
    int exponent = 0;
    const double fraction = std::frexp(value, &exponent);
    constexpr int digits = std::numeric_limits<double>::digits;
    const auto significand = static_cast<std::int64_t>(std::ldexp(fraction, digits));
    Rational result(significand);
    exponent -= digits;
    if (exponent >= 0) result *= exact_number::Integer(1) << exponent;
    else result /= exact_number::Integer(1) << -exponent;
    return result;
}

inline ExactPoint exact(Point point) { return {exact(point.x), exact(point.y)}; }

inline ExactPoint difference(const ExactPoint& a, const ExactPoint& b) {
    return {a.x - b.x, a.y - b.y};
}

inline Rational cross(const ExactPoint& a, const ExactPoint& b) {
    return a.x * b.y - a.y * b.x;
}

inline ExactPoint along(const ExactPoint& source, const ExactPoint& direction,
                        const Rational& parameter) {
    return {source.x + parameter * direction.x, source.y + parameter * direction.y};
}

struct ExactRayExit {
    ExactPoint point;
    Rational parameter; // source + parameter * direction; not metric distance
    std::vector<paper::EdgeRef> incident_edges; // all boundary witnesses at point
};

class ExactDomain {
public:
    // Ring and edge indices are preserved. This constructor checks finiteness
    // and ring size only: simplicity and disjoint/non-nested holes are the
    // caller's already-validated precondition. Winding is immaterial here.
    explicit ExactDomain(const Polygon& polygon) {
        append_ring(polygon.outer);
        for (const auto& hole : polygon.holes) append_ring(hole);
    }

    // Closed-domain semantics: outer and hole boundaries belong to the domain,
    // while the interior of every hole is excluded.
    bool contains(const ExactPoint& point) const {
        if (location(rings_.front(), point) == Location::outside) return false;
        for (std::size_t i = 1; i < rings_.size(); ++i)
            if (location(rings_[i], point) == Location::inside) return false;
        return true;
    }

    // Return the maximal closed initial segment contained in the domain.
    // A tangent touch followed by domain interior is NOT an exit; a boundary
    // overlap remains contained until the ray actually enters exterior space.
    // An outward-pointing boundary source therefore returns parameter zero.
    //
    // Exact for rational sources/directions and the supplied binary input
    // coordinates. Sorting O(n) intersections and classifying O(n) cells costs
    // O(n^2) rational operations overall, with O(n) auxiliary storage. This is
    // a deliberately slower query, not the paper's logarithmic ray structure.
    ExactRayExit first_exit(const ExactPoint& source, const ExactPoint& direction) const {
        if (direction.x == 0 && direction.y == 0)
            throw std::invalid_argument("first-exit ray requires a nonzero direction");
        if (!contains(source))
            throw std::invalid_argument("first-exit ray source is outside the domain");

        std::vector<Rational> cuts{Rational(0)};
        for (const auto& edge : edges_) {
            const ExactPoint segment = difference(edge.b, edge.a);
            const ExactPoint offset = difference(edge.a, source);
            const Rational denominator = cross(direction, segment);
            if (denominator != 0) {
                const Rational parameter = cross(offset, segment) / denominator;
                const Rational edge_parameter = cross(offset, direction) / denominator;
                if (parameter >= 0 && edge_parameter >= 0 && edge_parameter <= 1)
                    cuts.push_back(parameter);
            } else if (cross(offset, direction) == 0) {
                // Collinear overlap: its endpoints partition the ray into
                // boundary/non-boundary cells, even if the source is on it.
                for (const auto& endpoint : {edge.a, edge.b}) {
                    const Rational parameter = direction.x != 0
                        ? Rational((endpoint.x - source.x) / direction.x)
                        : Rational((endpoint.y - source.y) / direction.y);
                    if (parameter >= 0) cuts.push_back(parameter);
                }
            }
        }
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

        // Every boundary intersection and overlap endpoint is a cut. Domain
        // membership is constant on each open cell between successive cuts.
        // Consequently one EXACT interior point decides the whole cell; this
        // is not sampled-orientation or epsilon-based approximate geometry.
        for (std::size_t i = 1; i < cuts.size(); ++i) {
            const Rational midpoint = (cuts[i - 1] + cuts[i]) / 2;
            if (!contains(along(source, direction, midpoint)))
                return exit_at(source, direction, cuts[i - 1]);
        }

        // A valid bounded polygon has no remaining boundary crossings after
        // the last cut, so the unbounded final cell must lie outside it.
        if (!contains(along(source, direction, cuts.back() + 1)))
            return exit_at(source, direction, cuts.back());
        throw std::logic_error("bounded-domain first-exit invariant failed");
    }

private:
    using ExactRing = std::vector<ExactPoint>;
    enum class Location { outside, boundary, inside };
    struct Edge {
        ExactPoint a;
        ExactPoint b;
        paper::EdgeRef reference;
    };
    std::vector<ExactRing> rings_;
    std::vector<Edge> edges_;

    static bool on_segment(const ExactPoint& point, const ExactPoint& a,
                           const ExactPoint& b) {
        return cross(difference(point, a), difference(b, a)) == 0 &&
            point.x >= std::min(a.x, b.x) && point.x <= std::max(a.x, b.x) &&
            point.y >= std::min(a.y, b.y) && point.y <= std::max(a.y, b.y);
    }

    static Location location(const ExactRing& ring, const ExactPoint& point) {
        bool inside = false;
        for (std::size_t i = 0; i < ring.size(); ++i) {
            const ExactPoint& a = ring[i];
            const ExactPoint& b = ring[(i + 1) % ring.size()];
            if (on_segment(point, a, b)) return Location::boundary;
            if ((a.y > point.y) != (b.y > point.y)) {
                const Rational intersection_x = a.x +
                    (point.y - a.y) * (b.x - a.x) / (b.y - a.y);
                if (point.x < intersection_x) inside = !inside;
            }
        }
        return inside ? Location::inside : Location::outside;
    }

    void append_ring(const Ring& ring) {
        if (ring.size() < 3)
            throw std::invalid_argument("event geometry requires rings with at least three vertices");
        ExactRing converted;
        converted.reserve(ring.size());
        for (const Point point : ring) converted.push_back(exact(point));
        const std::size_t ring_index = rings_.size();
        for (std::size_t i = 0; i < converted.size(); ++i)
            edges_.push_back({converted[i], converted[(i + 1) % converted.size()],
                              {ring_index, i}});
        rings_.push_back(std::move(converted));
    }

    ExactRayExit exit_at(const ExactPoint& source, const ExactPoint& direction,
                        const Rational& parameter) const {
        ExactRayExit result{along(source, direction, parameter), parameter, {}};
        for (const auto& edge : edges_)
            if (on_segment(result.point, edge.a, edge.b))
                result.incident_edges.push_back(edge.reference);
        if (result.incident_edges.empty())
            throw std::logic_error("first-exit endpoint has no boundary witness");
        return result;
    }
};

} // namespace projectmir::detail::event_geometry
