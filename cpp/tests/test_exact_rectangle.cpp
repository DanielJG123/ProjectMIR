#include "../src/exact_rectangle.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
namespace eg = projectmir::detail::event_geometry;
using projectmir::Polygon;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void holes_and_touching_boundary() {
    const Polygon polygon{{{0,0},{10,0},{10,10},{0,10}},
                          {{{4,4},{4,6},{6,6},{6,4}}}};
    require(ev::exact_rectangle_contained(polygon,{0,0,0,3,0,10}),
            "contained rectangle in left strip rejected");
    require(ev::exact_rectangle_contained(polygon,{0,0,0,4,0,10}),
            "rectangle tangent to hole edge rejected");
    require(!ev::exact_rectangle_contained(polygon,{0,0,1,9,1,9}),
            "rectangle enclosing center hole accepted");

    const Polygon off_center{{{0,0},{10,0},{10,10},{0,10}},
                             {{{7,7},{7,8},{8,8},{8,7}}}};
    require(!ev::exact_rectangle_contained(off_center,{0,0,1,9,1,9}),
            "off-center hole missed because rectangle midpoint is in P");
}

void rotation_and_notch() {
    const Polygon diamond{{{0,2},{2,0},{4,2},{2,4}}, {}};
    require(ev::exact_rectangle_contained(diamond,{0,1,2,6,-2,2}),
            "rotated rectangle coincident with polygon rejected");
    require(!ev::exact_rectangle_contained(diamond,{0,1,2,7,-2,2}),
            "rotated rectangle extending beyond polygon accepted");
    const Polygon notched{{{0,0},{10,0},{10,10},{6,10},{6,3},
                           {4,3},{4,10},{0,10}}, {}};
    require(!ev::exact_rectangle_contained(notched,{0,0,1,9,1,9}),
            "rectangle crossing concave notch accepted");
}

void one_ulp_corridor() {
    const double next=std::nextafter(4.0,5.0);
    const Polygon corridor{{{0,0},{10,0},{10,10},{0,10}},
                           {{{2,4},{2,6},{4,6},{4,4}},
                            {{next,4},{next,6},{6,6},{6,4}}}};
    require(eg::exact(next)>4,"one-ULP input gap vanished");
    require(ev::exact_rectangle_contained(corridor,{0,0,4,eg::exact(next),0,10}),
            "positive one-ULP corridor rectangle rejected");
}
} // namespace

int main() {
    holes_and_touching_boundary();
    rotation_and_notch();
    one_ulp_corridor();
    std::cout << "exact rational rectangle containment tests passed\n";
}
