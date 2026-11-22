#pragma once

#include "projectmir/paper_structures.hpp"

#include <functional>

namespace projectmir::detail {

constexpr double pi = 3.141592653589793238462643383279502884;
Point add(Point, Point);
Point sub(Point, Point);
Point mul(Point, double);
double dot(Point, Point);
double cross(Point, Point);
double norm2(Point);
Point rotate(Point, double);
double signed_area(const Ring&);
double scale_of(const Polygon&);
// Finite coordinates, consistent winding (outer CCW, holes CW), no repeated
// or redundant collinear consecutive vertices; with `validate`, also simple,
// boundary-disjoint rings with strictly interior, non-nested holes.
Polygon normalized_polygon(const Polygon&, bool validate = true);
bool point_in_polygon(const Polygon&, Point, double tolerance, bool boundary_allowed = true);
bool point_on_boundary(const Polygon&, Point, double tolerance);
bool segment_in_polygon(const Polygon&, Point, Point, double tolerance);
bool is_reflex(const Ring&, std::size_t, double tolerance);

using TypeMask = std::array<bool, 6>;

struct ContactSignature {
    // Executable counterpart of the paper's determining set of contacts
    // (Definition 4). `matches()` maps this signature to canonical Types A--F;
    // subtype labels such as B1 and E3 are intentionally not retained.
    std::array<bool, 4> corner{};
    std::array<bool, 4> side{};
    std::array<bool, 4> corner_at_convex_vertex{};
};

bool matches(RectangleType, const ContactSignature&);

// Public-sized results; all candidate ordering/classification/deduplication
// is performed exactly inside the maintained solver, before conversion.
struct MaintainedSearchResult {
    std::optional<RectangleSolution> best;
    std::array<std::vector<ExtremalRectangle>,6> candidates;
    std::array<std::size_t,6> matching{};
    SearchStatistics statistics;
};
MaintainedSearchResult maintained_search(const Polygon&,const TypeMask& selected,bool collect,
                                         bool paper_breaking_configurations=false);

} // namespace projectmir::detail
