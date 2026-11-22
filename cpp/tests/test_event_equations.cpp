#include "../src/event_equations.hpp"

#include <array>
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::detail::event_geometry::ExactPoint;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void test_alignment_and_directed_charts() {
    const ExactPoint a{0,0}, b{1,1};
    const auto events = directed_equation_events(0, [&](unsigned q) {
        return vertex_alignment_equation(a,b,q,true);
    });
    require(events.isolated.size() == 2, "horizontal alignment occurs twice per directed turn");
    require(events.isolated[0] == EventAngle::at(0,0,AlgebraicRoot::rational(1)), "45-degree root missing");
    require(events.isolated[1] == EventAngle::at(0,2,AlgebraicRoot::rational(1)), "opposite directed root missing");
    const auto vertical = directed_equation_events(0, [&](unsigned q) {
        return vertex_alignment_equation(a,b,q,false);
    });
    require(vertical.isolated.size() == 2 &&
            vertical.isolated[0] == events.isolated[0].shifted_quarters(1), "vertical chart role mismatch");
    const auto cuts = directed_equation_events(0, [&](unsigned q) {
        return vertex_alignment_equation({0,0},{2,0},q,true);
    });
    require(cuts.isolated.size() == 2 && cuts.isolated[0] == EventAngle::begin() &&
            cuts.isolated[1] == EventAngle::cut(0,2), "axis-aligned cut root lost");
}

void test_hinge_substitution_without_floating_point() {
    const ExactPoint a{0,2}, b{2,0}, e0{-10,1}, e1{10,1};
    const auto equation = hinge_edge_equation(a,b,e0,e1,0);
    const auto roots = nonnegative_roots(equation);
    require(!roots.persistent_equality && roots.isolated.size() == 1, "hinge equation root count");
    const auto expected = AlgebraicRoot::quadratic(1,-2,-1,RootBranch::upper);
    require(roots.isolated[0] == expected && expected > AlgebraicRoot::rational(1),
            "unbounded tan chart must retain 1+sqrt(2)");

    // Independently construct H by intersecting the two rotating support lines
    // at rational chart samples; verify the cleared-denominator equation.
    for (const ExactRational& t : std::array<ExactRational,3>{0, ExactRational(1)/3, 2}) {
        const ExactRational xa = a.x+t*a.y, yb = b.y-t*b.x;
        const ExactRational hx = (xa-t*yb)/(1+t*t);
        const ExactRational hy = (t*xa+yb)/(1+t*t);
        const ExactRational independent = 20*(hy-1)*(1+t*t);
        require(equation.at(t) == independent, "hinge polynomial differs from support-line intersection");
        require(hx >= 0, "test hinge branch unexpectedly changed");
    }
    const auto reversed = hinge_edge_equation(a,b,e1,e0,0);
    require(nonnegative_roots(reversed).isolated == roots.isolated,
            "reversing edge must not change root identity");
    const auto outside_edge = hinge_edge_equation(a,b,{100,1},{101,1},0);
    require(nonnegative_roots(outside_edge).isolated == roots.isolated,
            "equation roots are supporting-line possibilities, not finite-edge proofs");
}

void test_degeneracy_and_binary_feature_preservation() {
    const auto persistent = nonnegative_roots(vertex_alignment_equation({1,2},{1,2},0,true));
    require(persistent.persistent_equality && persistent.isolated.empty(),
            "persistent equality must not be silently called no event");
    require(nonnegative_roots({1,0,0}).isolated.empty() &&
            !nonnegative_roots({1,0,0}).persistent_equality, "constant false equality");
    require(nonnegative_roots({1,0,1}).isolated.empty(), "non-real roots admitted");
    const auto tangent = nonnegative_roots({1,-2,1});
    require(tangent.isolated.size() == 1 && tangent.isolated[0] == AlgebraicRoot::rational(1),
            "double event root must have one identity");
    const ExactRational tiny = ExactRational(1)/ExactRational(ExactInteger(1)<<2000);
    const auto nearby = nonnegative_roots(vertex_alignment_equation({0,0},{1,tiny},0,true));
    require(nearby.isolated.size() == 1 && nearby.isolated[0] > AlgebraicRoot::rational(0) &&
            nearby.isolated[0] == AlgebraicRoot::rational(tiny), "tiny angular feature erased");
}

ExactRational world_cross(const ExactPoint& a, const ExactPoint& b) {
    return a.x*b.y-a.y*b.x;
}

ExactRational world_dot(const ExactPoint& a, const ExactPoint& b) {
    return a.x*b.x+a.y*b.y;
}

void test_foot_incidence_against_independent_line_intersections() {
    struct Configuration { ExactPoint source, vertex, first, last; };
    const std::array<Configuration,4> configurations{{
        {{2,7}, {-3,5}, {-9,-2}, {8,11}},
        {{0,2}, {2,0}, {-10,1}, {10,1}},
        {{-2,0}, {0,2}, {-1,-10}, {-1,10}},
        {{ExactRational(1)/3,-7}, {9,ExactRational(4)/5}, {11,13}, {-17,-19}}
    }};
    const std::array<ExactRational,5> charts{{0, ExactRational(1)/3, 2,
                                             ExactRational(17)/5, 1000}};
    std::size_t regular_cases = 0, parallel_cases = 0;
    for (const auto& configuration : configurations) {
        for (unsigned quadrant = 0; quadrant < 4; ++quadrant) {
            for (const auto& t : charts) {
                // World-space axes, written independently of the production
                // quarter-coordinate and hinge-equation implementations.
                const std::array<ExactPoint,4> horizontal{{{1,t}, {-t,1}, {-1,-t}, {t,-1}}};
                const std::array<ExactPoint,4> vertical{{{-t,1}, {-1,-t}, {t,-1}, {1,t}}};
                for (const auto kind : {RayFootKind::left, RayFootKind::down}) {
                    const auto& axis = kind == RayFootKind::left
                        ? horizontal[quadrant] : vertical[quadrant];
                    const ExactPoint direction{-axis.x,-axis.y};
                    const ExactPoint edge{configuration.last.x-configuration.first.x,
                                          configuration.last.y-configuration.first.y};
                    const ExactPoint offset{configuration.first.x-configuration.source.x,
                                            configuration.first.y-configuration.source.y};
                    const auto equation = foot_vertex_equation(configuration.source,
                        configuration.vertex, configuration.first, configuration.last, quadrant, kind);
                    const ExactRational determinant = world_cross(direction,edge);
                    const ExactRational denominator = equation.denominator.at(t);
                    if (determinant == 0) {
                        require(denominator == 0, "parallel foot must have a zero denominator");
                        ++parallel_cases;
                        continue;
                    }
                    require(denominator != 0, "regular line intersection has a singular foot equation");
                    // Solve source + parameter*direction on the world-space
                    // supporting line. Negative parameters are intentionally
                    // retained: these equations alone do not certify a ray hit.
                    const ExactRational parameter = world_cross(offset,edge)/determinant;
                    const ExactPoint foot{configuration.source.x+parameter*direction.x,
                                          configuration.source.y+parameter*direction.y};
                    const ExactRational expected = world_dot(foot,axis)-world_dot(configuration.vertex,axis);
                    require(equation.numerator.at(t)/denominator == expected,
                            "foot numerator/denominator differs from independent line intersection");
                    const auto reversed = foot_vertex_equation(configuration.source,
                        configuration.vertex, configuration.last, configuration.first, quadrant, kind);
                    require(reversed.numerator.at(t) == -equation.numerator.at(t) &&
                            reversed.denominator.at(t) == -denominator,
                            "reversing the supporting edge must negate both foot polynomials");
                    ++regular_cases;
                }
            }
        }
    }
    require(regular_cases > 100 && parallel_cases > 0,
            "foot-incidence fixtures must exercise regular and parallel cases");
}

void test_foot_incidence_roots_and_geometric_caveats() {
    const auto expected = AlgebraicRoot::quadratic(1,-2,-1,RootBranch::upper);
    const auto left = foot_vertex_equation({0,2},{2,0},{-10,1},{10,1},0,RayFootKind::left);
    // A quarter-turn of the complete construction changes the left ray into
    // the down ray without changing the incidence angles.
    const auto down = foot_vertex_equation({-2,0},{0,2},{-1,-10},{-1,10},0,RayFootKind::down);
    for (const auto& equation : {left,down}) {
        const auto roots = nonnegative_roots(equation.numerator);
        require(!roots.persistent_equality && roots.isolated.size() == 1 &&
                roots.isolated.front() == expected,
                "moving foot incidence lost its irrational root above tan(theta)=1");
        require(equation.denominator.constant == 0 && equation.denominator.linear != 0 &&
                equation.denominator.quadratic == 0,
                "this irrational incidence must not be a parallel supporting-line root");
    }

    const auto outside = foot_vertex_equation({0,2},{2,0},{100,1},{101,1},0,RayFootKind::left);
    require(nonnegative_roots(outside.numerator).isolated == nonnegative_roots(left.numerator).isolated,
            "foot equations must not silently claim finite-edge membership");
    // At theta=0 the leftward ray cannot hit x=1, although its supporting
    // line meets that edge at a point vertically aligned with the vertex.
    const auto behind = foot_vertex_equation({0,0},{1,2},{1,-1},{1,1},0,RayFootKind::left);
    require(behind.numerator.at(0) == 0 && behind.denominator.at(0) != 0,
            "root fixture for a backwards supporting-line intersection is missing");

    const auto parallel = foot_vertex_equation({0,1},{2,1},{-5,0},{5,0},0,RayFootKind::left);
    require(parallel.numerator.at(0) != 0 && parallel.denominator.at(0) == 0,
            "parallel non-collinear ray must remain explicitly singular");
    const auto overlap = foot_vertex_equation({0,0},{2,0},{-5,0},{5,0},0,RayFootKind::left);
    const auto overlap_roots = nonnegative_roots(overlap.numerator);
    require(overlap_roots.isolated.size() == 1 && overlap_roots.isolated.front() == AlgebraicRoot::rational(0) &&
            overlap.denominator.at(0) == 0,
            "a common numerator/denominator root must not certify a unique foot");
    require(overlap.numerator.at(1)/overlap.denominator.at(1) == -2,
            "collinear singularity fixture should have no nearby incidence");
    const auto persistent = foot_vertex_equation({1,0},{1,0},{-5,0},{5,0},0,RayFootKind::left);
    require(nonnegative_roots(persistent.numerator).persistent_equality &&
            persistent.denominator.at(1) != 0,
            "persistent foot/vertex incidence must retain its own classification");

    const auto tangent_left = foot_vertex_equation({0,1},{-2,1},{-5,0},{5,0},0,RayFootKind::left);
    const auto tangent_down = foot_vertex_equation({-1,0},{-1,-2},{0,-5},{0,5},0,RayFootKind::down);
    for (const auto& tangent : {tangent_left,tangent_down}) {
        const auto roots = nonnegative_roots(tangent.numerator);
        require(!roots.persistent_equality && roots.isolated.size() == 1 &&
                roots.isolated.front() == AlgebraicRoot::rational(1) && tangent.denominator.at(1) != 0,
                "tangent moving-foot incidence needs one nonsingular double-root identity");
        require(tangent.numerator.linear+2*tangent.numerator.quadratic == 0 &&
                (tangent.numerator.at(ExactRational(1)/2)/tangent.denominator.at(ExactRational(1)/2))*
                (tangent.numerator.at(2)/tangent.denominator.at(2)) > 0,
                "a tangent incidence must not be misclassified as an order swap");
    }

    const ExactRational tiny = ExactRational(1)/ExactRational(ExactInteger(1)<<2000);
    const auto nearby = foot_vertex_equation({0,tiny},{-1,0},{-5,0},{5,0},0,RayFootKind::left);
    const auto nearby_roots = nonnegative_roots(nearby.numerator);
    require(nearby_roots.isolated.size() == 1 &&
            nearby_roots.isolated.front() == AlgebraicRoot::rational(tiny) &&
            nearby.denominator.at(tiny) != 0,
            "a nonsingular incidence close to a parallel cut must not be rounded into it");
    for (const auto kind : {RayFootKind::left,RayFootKind::down}) {
        bool rejected = false;
        try { (void)foot_vertex_equation({0,1},{2,3},{4,5},{4,5},0,kind); }
        catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "a zero-length foot-support edge must be rejected");
    }
}
} // namespace

int main() {
    test_alignment_and_directed_charts();
    test_hinge_substitution_without_floating_point();
    test_degeneracy_and_binary_feature_preservation();
    test_foot_incidence_against_independent_line_intersections();
    test_foot_incidence_roots_and_geometric_caveats();
    std::cout << "Exact event-equation tests passed\n";
}
