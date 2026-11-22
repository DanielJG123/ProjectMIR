#pragma once

// Exact rational-orientation rectangle containment, including holes and
// boundary-touching degeneracies. This is a private fixed-angle verifier;
// irrational event/MC orientations need algebraic-coordinate extension.
#include "exact_staircase.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>

namespace projectmir::detail::events {

struct ExactAxisRectangle {
    unsigned quadrant{};
    ExactRational chart{},left{},right{},bottom{},top{};
};

inline event_geometry::ExactPoint rectangle_world_point(
    const ExactAxisRectangle& rectangle, const ExactRational& x,
    const ExactRational& y) {
    const auto& t=rectangle.chart;
    const ExactRational divisor=1+t*t;
    return inverse_quarter_coordinates({(x-t*y)/divisor,(t*x+y)/divisor},
                                        rectangle.quadrant);
}

inline bool exact_rectangle_contained(const Polygon& polygon,
                                      const ExactAxisRectangle& rectangle) {
    if (rectangle.quadrant>3 || rectangle.chart<0 ||
        rectangle.left>=rectangle.right || rectangle.bottom>=rectangle.top)
        throw std::invalid_argument("exact rectangle needs positive extents and a finite chart");
    const event_geometry::ExactDomain domain(polygon);
    const std::array<event_geometry::ExactPoint,4> corners{
        rectangle_world_point(rectangle,rectangle.left,rectangle.bottom),
        rectangle_world_point(rectangle,rectangle.right,rectangle.bottom),
        rectangle_world_point(rectangle,rectangle.right,rectangle.top),
        rectangle_world_point(rectangle,rectangle.left,rectangle.top)};
    for (std::size_t i=0; i<4; ++i) {
        if (!domain.contains(corners[i])) return false;
        const auto direction=event_geometry::difference(corners[(i+1)%4],corners[i]);
        if (domain.first_exit(corners[i],direction).parameter<1) return false;
    }
    if (!domain.contains(rectangle_world_point(rectangle,
            (rectangle.left+rectangle.right)/2,
            (rectangle.bottom+rectangle.top)/2))) return false;

    // A hole can lie wholly inside a rectangle whose four sides are legal.
    // More generally, polygon boundary can enter through a tangent side
    // vertex. Partition each boundary edge at the four rectangle support
    // lines; any open piece inside the rectangle invalidates containment.
    auto boundary_enters = [&](const Ring& ring) {
        for (std::size_t i=0; i<ring.size(); ++i) {
            const auto a=local_coordinates(event_geometry::exact(ring[i]),
                                           rectangle.quadrant,rectangle.chart);
            const auto b=local_coordinates(event_geometry::exact(ring[(i+1)%ring.size()]),
                                           rectangle.quadrant,rectangle.chart);
            std::vector<ExactRational> cuts{0,1};
            auto cut = [&](const ExactRational& coordinate,
                           const ExactRational& first,
                           const ExactRational& last) {
                if (first==last) return;
                const ExactRational s=(coordinate-first)/(last-first);
                if (s>0 && s<1) cuts.push_back(s);
            };
            cut(rectangle.left,a.x,b.x);
            cut(rectangle.right,a.x,b.x);
            cut(rectangle.bottom,a.y,b.y);
            cut(rectangle.top,a.y,b.y);
            std::sort(cuts.begin(),cuts.end());
            cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
            for (std::size_t j=1; j<cuts.size(); ++j) {
                const ExactRational s=(cuts[j-1]+cuts[j])/2;
                const ExactRational x=a.x+s*(b.x-a.x),y=a.y+s*(b.y-a.y);
                if (rectangle.left<x && x<rectangle.right &&
                    rectangle.bottom<y && y<rectangle.top) return true;
            }
        }
        return false;
    };
    if (boundary_enters(polygon.outer)) return false;
    for (const auto& hole : polygon.holes)
        if (boundary_enters(hole)) return false;
    return true;
}

} // namespace projectmir::detail::events
