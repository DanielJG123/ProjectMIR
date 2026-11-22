#include "../src/exact_b1_optimization.hpp"

#include <iostream>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void exact_area_and_interior_mc() {
    // The four vertices are ordered u,p,q,v. Their contact-defined area in
    // quadrant zero is (12+10t+2t^2)/(1+t^2), with its interior maximum at
    // t=sqrt(2)-1. The polygon itself is only a coordinate carrier here;
    // the test does not claim these contacts form a feasible rectangle.
    const projectmir::Polygon polygon{{{0,3},{-2,0},{1,0},{2,2}}, {}};
    const ev::ExactB1Contacts contact{{0,0},{0,1},{0,2},{0,3}};
    const auto area=ev::b1_area_polynomial(polygon,contact,0);
    require(area.constant==12 && area.linear==10 && area.quadratic==2,
            "B1 area numerator coefficients are wrong");
    require(area.at(ev::ExactRational(1)/2)==14,
            "exact B1 area evaluation disagrees with projected width and height");
    const auto derivative=area.derivative_numerator();
    require(derivative.at(0)>0 && derivative.at(1)<0,
            "B1 area stationary point is not a maximum in the interval");
    const ev::ExactB1StructuralInterval interval{contact,ev::EventAngle::begin(),
        ev::EventAngle::at(0,0,ev::AlgebraicRoot::rational(2))};
    const auto roots=ev::b1_stationary_orientations(polygon,interval);
    const auto expected=ev::EventAngle::at(0,0,
        ev::AlgebraicRoot::quadratic(1,2,-1,ev::RootBranch::upper));
    require(roots.size()==1 && roots.front()==expected,
            "B1 interior maximal-configuration angle was not scheduled exactly");

    const ev::ExactB1StructuralInterval clipped{contact,ev::EventAngle::begin(),
        ev::EventAngle::at(0,0,ev::AlgebraicRoot::rational(ev::ExactRational(1)/4))};
    require(ev::b1_stationary_orientations(polygon,clipped).empty(),
            "stationary angle outside structural lifetime was admitted");
}

void constant_area_is_not_an_isolated_mc() {
    const ev::B1AreaPolynomial flat{2,0,2}; // 2(1+t²)/(1+t²) == 2
    const auto roots=ev::nonnegative_roots(flat.derivative_numerator());
    require(flat.at(ev::ExactRational(3)/7)==2 && roots.persistent_equality &&
            roots.isolated.empty(),"constant B1 area was mistaken for isolated MC angles");
}

void contact_defined_rectangle_is_certified_exactly() {
    const projectmir::Polygon cross{{{0,2},{2,2},{2,0},{4,0},{4,2},{6,2},
                                      {6,4},{4,4},{4,6},{2,6},{2,4},{0,4}}, {}};
    const ev::ExactB1Contacts contacts{{0,10},{0,1},{0,4},{0,7}};
    const auto rectangle=ev::b1_rectangle_at_rational(cross,contacts,0,1);
    require(rectangle.has_value(),"cross-shaped polygon B1 side roles are not proper");
    require(ev::b1_feasible_at_rational(cross,contacts,0,1),
            "exactly contained cross-shaped B1 rectangle was rejected");
    require(!ev::b1_feasible_at_rational(cross,contacts,0,0),
            "degenerate/incorrectly oriented B1 rectangle was accepted");
}
} // namespace

int main() {
    exact_area_and_interior_mc();
    constant_area_is_not_an_isolated_mc();
    contact_defined_rectangle_is_certified_exactly();
    std::cout << "exact B1 area critical-orientation tests passed\n";
}
