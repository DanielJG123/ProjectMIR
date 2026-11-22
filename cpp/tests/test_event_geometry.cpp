#include "../src/event_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
namespace eg = projectmir::detail::event_geometry;
using eg::ExactDomain;
using eg::ExactPoint;
using eg::Rational;
using projectmir::Polygon;
using projectmir::Ring;
using projectmir::paper::EdgeRef;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

Ring box(double left, double bottom, double right, double top) {
    return {{left,bottom},{right,bottom},{right,top},{left,top}};
}

void expect_exit(const ExactDomain& domain, ExactPoint source, ExactPoint direction,
                 const Rational& parameter, ExactPoint point,
                 std::vector<EdgeRef> incident_edges, const std::string& name) {
    const auto result = domain.first_exit(source, direction);
    require(result.parameter == parameter, name + ": exact parameter");
    require(result.point == point, name + ": exact position");
    require(result.incident_edges == incident_edges, name + ": all incident edges");
    require(domain.contains(result.point), name + ": exit point is in closed domain");
}

void exact_binary_conversion() {
    const Rational binary_tenth = Rational(3602879701896397LL) /
                                  Rational(36028797018963968LL);
    require(eg::exact(0.1) == binary_tenth, "0.1 retains exact binary value");
    require(eg::exact(0.1) != Rational(1) / 10, "conversion is not decimal rounding");
    require(eg::exact(-0.0) == 0, "negative zero conversion");
    const Rational smallest = Rational(1) /
        Rational(boost::multiprecision::cpp_int(1) << 1074);
    require(eg::exact(std::numeric_limits<double>::denorm_min()) == smallest,
            "smallest subnormal conversion");
    const double large = std::numeric_limits<double>::max();
    require(eg::exact(large).convert_to<double>() == large, "largest finite conversion");
    require(eg::exact(-0.1) == -binary_tenth, "negative exact conversion");
}

void convex_boundary_and_incidence() {
    const ExactDomain domain({box(0,0,4,4),{}});
    expect_exit(domain,{1,2},{2,0},Rational(3)/2,{4,2},{{0,1}},"interior edge exit");
    expect_exit(domain,{1,1},{1,1},3,{4,4},{{0,1},{0,2}},"convex vertex exit");
    expect_exit(domain,{4,2},{1,0},0,{4,2},{{0,1}},"immediate edge exit");
    expect_exit(domain,{4,4},{1,1},0,{4,4},{{0,1},{0,2}},"immediate vertex exit");
    expect_exit(domain,{4,2},{-2,0},2,{0,2},{{0,3}},"boundary source inward");
    expect_exit(domain,{1,0},{1,0},3,{4,0},{{0,0},{0,1}},"outer boundary overlap");
    expect_exit(domain,{0,0},{0,1},4,{0,4},{{0,2},{0,3}},"vertex boundary overlap");
    expect_exit(domain,{0,0},{-1,0},0,{0,0},{{0,0},{0,3}},"collinear immediate exit");
    const Rational tiny = eg::exact(std::numeric_limits<double>::denorm_min());
    expect_exit(domain,{1,2},{0,tiny},Rational(2)/tiny,{1,4},{{0,2}},
                "nonzero direction whose floating-point squared norm underflows");
}

void tangency_and_actual_notch_exit() {
    // A downward triangular notch has tip (4,3). Touching that tip at y=3
    // does not leave the closed polygon: a first-boundary-hit query is wrong.
    const ExactDomain domain({{{0,0},{8,0},{8,6},{5,6},{4,3},{3,6},{0,6}}, {}});
    expect_exit(domain,{1,3},{1,0},7,{8,3},{{0,1}},"interior tangent notch tip");
    expect_exit(domain,{4,3},{1,0},4,{8,3},{{0,1}},"tangent boundary source");
    expect_exit(domain,{4,3},{0,1},0,{4,3},{{0,3},{0,4}},"tip directed into notch");
    expect_exit(domain,{1,4},{1,0},Rational(8)/3,{Rational(11)/3,4},{{0,4}},
                "nonrepresentable rational edge hit");
}

void holes_and_boundary_overlaps() {
    const ExactDomain domain({box(0,0,10,10),{box(4,4,6,6)}});
    expect_exit(domain,{1,5},{1,0},3,{4,5},{{1,3}},"first hole exit, not shell");
    expect_exit(domain,{1,4},{1,0},9,{10,4},{{0,1}},"continue along hole boundary");
    expect_exit(domain,{4,5},{1,0},0,{4,5},{{1,3}},"hole boundary immediate exit");
    expect_exit(domain,{4,5},{-1,0},4,{0,5},{{0,3}},"hole boundary toward domain");
    expect_exit(domain,{4,4},{1,1},0,{4,4},{{1,0},{1,3}},"hole corner exit witnesses");

    const ExactDomain diamond({box(0,0,10,10),{{{4,5},{5,6},{6,5},{5,4}}}});
    expect_exit(diamond,{1,4},{1,0},9,{10,4},{{0,1}},"tangent hole vertex continues");
    expect_exit(diamond,{1,5},{1,0},3,{4,5},{{1,0},{1,3}},"hole vertex first exit");

    auto reversed = Polygon{box(0,0,10,10),{box(4,4,6,6)}};
    std::reverse(reversed.outer.begin(), reversed.outer.end());
    std::reverse(reversed.holes[0].begin(), reversed.holes[0].end());
    const ExactDomain reversed_domain(reversed);
    expect_exit(reversed_domain,{1,5},{1,0},3,{4,5},{{1,3}},"winding independence");
}

void tiny_intervals_and_exact_sources() {
    // The source is the rational midpoint of a one-ULP gap: rounding it to
    // double would move it onto one of the two hole boundaries.
    const double next = std::nextafter(4.0,5.0);
    const ExactDomain gap({box(0,0,10,10),{box(2,4,4,6),box(next,4,6,6)}});
    const Rational midpoint = (eg::exact(4) + eg::exact(next)) / 2;
    const Rational half_gap = (eg::exact(next) - 4) / 2;
    require(half_gap > 0, "positive one-ULP gap retained");
    expect_exit(gap,{midpoint,5},{1,0},half_gap,{eg::exact(next),5},{{2,3}},
                "rational source inside one-ULP gap");
    expect_exit(gap,{midpoint,5},{-1,0},half_gap,{4,5},{{1,1}},
                "opposite one-ULP gap boundary");

    // A hole thinner than any ordinary floating-point geometry tolerance is
    // still an obstacle. Its entire transverse extent is two subnormal units.
    const double tiny = std::numeric_limits<double>::denorm_min();
    const ExactDomain thin({box(-1,-1,1,1),{box(tiny,-0.5,3*tiny,0.5)}});
    expect_exit(thin,{0,0},{1,0},eg::exact(tiny),{eg::exact(tiny),0},{{1,3}},
                "subnormal first exit, no positive-distance threshold");

    const ExactDomain triangle({{{0,0},{2,0},{0,1}}, {}});
    expect_exit(triangle,{Rational(1)/3,Rational(1)/3},{Rational(3)/7,0},
                Rational(7)/3,{Rational(4)/3,Rational(1)/3},{{0,1}},
                "rational source direction and result");
}

void invalid_queries_fail_explicitly() {
    const ExactDomain domain({box(0,0,10,10),{box(4,4,6,6)}});
    const auto rejects = [](const auto& action, const std::string& label) {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("expected invalid_argument: " + label);
    };
    rejects([&] { domain.first_exit({1,1},{0,0}); }, "zero direction");
    rejects([&] { domain.first_exit({-1,1},{1,0}); }, "outside shell source");
    rejects([&] { domain.first_exit({5,5},{1,0}); }, "inside hole source");
    rejects([] { eg::exact(std::numeric_limits<double>::infinity()); }, "infinite coordinate");
    rejects([] { eg::exact(std::numeric_limits<double>::quiet_NaN()); }, "NaN coordinate");
    rejects([] { ExactDomain domain(Polygon{}); }, "empty shell");
}
} // namespace

int main() {
    exact_binary_conversion();
    convex_boundary_and_incidence();
    tangency_and_actual_notch_exit();
    holes_and_boundary_overlaps();
    tiny_intervals_and_exact_sources();
    invalid_queries_fail_explicitly();
    std::cout << "exact first-exit geometry tests passed\n";
}
