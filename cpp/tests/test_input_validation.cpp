#include "projectmir/rectangles.hpp"
#include "../src/internal.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using projectmir::Point;
using projectmir::Polygon;
using projectmir::Ring;
using projectmir::SolverOptions;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

Ring box(double left, double bottom, double right, double top) {
    return {{left,bottom},{right,bottom},{right,top},{left,top}};
}

void reject(const Polygon& polygon, const std::string& name) {
    SolverOptions options;
    // Exercise the public native boundary without paying for a rectangle
    // search. Invalid topology must be rejected even for an empty selection.
    options.enabled_types.clear();
    try {
        (void)projectmir::find_largest_rectangle(polygon,options);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("accepted invalid native input: " + name);
}

void malformed_rings_and_holes() {
    const Ring shell = box(0,0,10,10);
    const std::vector<std::pair<std::string,Polygon>> cases{
        {"crossing shell with nonzero signed area",
            {{{0,0},{4,4},{0,4},{3,0}}, {}}},
        {"shell repeats a nonadjacent vertex",
            {{{0,0},{2,0},{2,2},{0,2},{0,0},{-2,0},{-2,-2},{0,-2}}, {}}},
        {"shell vertex touches nonadjacent edge",
            {{{0,0},{6,0},{6,4},{3,0},{0,4}}, {}}},
        {"adjacent edges overlap",
            {{{0,0},{6,0},{3,0},{3,4},{0,4}}, {}}},
        {"closing edge overlaps first edge",
            {{{0,0},{6,0},{6,4},{-2,4},{-2,0},{3,0}}, {}}},
        {"nonadjacent collinear edges overlap",
            {{{0,0},{6,0},{6,4},{1,4},{1,0},{4,0},{4,3},{0,3}}, {}}},
        {"hole outside shell", {shell,{box(12,1,13,2)}}},
        {"hole encloses shell", {shell,{box(-1,-1,11,11)}}},
        {"hole crosses shell", {shell,{box(9,2,11,4)}}},
        {"hole touches shell at one vertex", {shell,{{{0,5},{1,4},{2,5},{1,6}}}}},
        {"hole shares an edge with shell", {shell,{box(0,2,2,4)}}},
        {"hole equals shell", {shell,{shell}}},
        {"crossing hole", {shell,{{{1,1},{5,5},{1,5},{4,1}}}}},
        {"self-touching hole", {shell,{{{1,1},{7,1},{7,7},{4,1},{1,7}}}}},
        {"nested holes", {shell,{box(1,1,8,8),box(2,2,3,3)}}},
        {"nested holes in reverse order", {shell,{box(2,2,3,3),box(1,1,8,8)}}},
        {"overlapping holes", {shell,{box(1,1,4,4),box(3,3,6,6)}}},
        {"identical holes", {shell,{box(1,1,4,4),box(1,1,4,4)}}},
        {"holes touch at one vertex", {shell,{box(1,1,3,3),box(3,3,5,5)}}},
        {"holes share an edge", {shell,{box(1,1,3,3),box(3,1,5,3)}}},
    };
    for (const auto& [name,polygon] : cases) reject(polygon,name);
}

void normalization_preserves_supported_redundancy() {
    // Clockwise shell, counterclockwise hole, repeated closures, consecutive
    // duplicates, and genuinely collinear intermediate points are accepted.
    Polygon input{
        {{0,0},{0,10},{5,10},{10,10},{10,10},{10,0},{0,0},{0,0}},
        {{{2,2},{3,2},{4,2},{4,4},{2,4},{2,2}}}
    };
    const auto normalized = projectmir::detail::normalized_polygon(input);
    require(normalized.outer.size() == 4,"shell cleanup changed");
    require(normalized.holes[0].size() == 4,"hole cleanup changed");
    require(projectmir::detail::signed_area(normalized.outer) > 0,"shell winding not normalized");
    require(projectmir::detail::signed_area(normalized.holes[0]) < 0,"hole winding not normalized");
    require(input.outer.size() == 8,"normalization mutated caller input");
}

void positive_gaps_are_not_boundary_touches() {
    // These gaps are tiny. The hole-hole gap is one representable double step, so approximate intersection/containment
    // tests would incorrectly merge the boundaries.
    const double gap = std::ldexp(1.0,-40);
    const double above_half = std::nextafter(.5,1.0);
    const Polygon input{
        box(0,0,1,1),
        {box(gap,.1,.5,.4), box(above_half,.1,.9,.4)}
    };
    const auto normalized = projectmir::detail::normalized_polygon(input);
    require(normalized.holes.size() == 2,"valid separated holes were lost");
    require(normalized.holes[0].size() == 4 && normalized.holes[1].size() == 4,
            "valid narrow gaps changed ring topology");

    // A thin shell and a short non-collinear edge are also real geometry.
    const Polygon thin{box(0,0,1,gap),{}};
    require(projectmir::detail::normalized_polygon(thin).outer.size() == 4,
            "thin valid shell was rejected or collapsed");
    const Polygon notch{{{0,0},{1,0},{1,1},{above_half,1},{above_half,.1},
                          {.5,.1},{.5,1},{0,1}}, {}};
    require(projectmir::detail::normalized_polygon(notch).outer.size() == 8,
            "one-ULP notch was rejected or collapsed");
}

void validation_opt_out_keeps_basic_sanity_checks() {
    const Polygon outside_hole{box(0,0,1,1),{box(2,2,3,3)}};
    require(projectmir::detail::normalized_polygon(outside_hole,false).holes.size() == 1,
            "validate=false no longer skips topology checks");
    Polygon invalid{box(0,0,1,1),{}};
    invalid.outer[0].x = std::numeric_limits<double>::infinity();
    bool rejected = false;
    try { (void)projectmir::detail::normalized_polygon(invalid,false); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected,"validate=false must still reject nonfinite coordinates");
}
} // namespace

int main() {
    malformed_rings_and_holes();
    normalization_preserves_supported_redundancy();
    positive_gaps_are_not_boundary_touches();
    validation_opt_out_keeps_basic_sanity_checks();
    std::cout << "Native input topology validation tests passed\n";
}
