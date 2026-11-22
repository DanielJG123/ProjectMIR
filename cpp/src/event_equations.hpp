#pragma once

#include "event_angle.hpp"
#include "event_geometry.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace projectmir::detail::events {

// Equality candidates ONLY. A root does not establish visibility, finite-edge
// incidence, first-exit ownership or an active staircase step. Those geometric
// guards must be established before registering an EventCertificate.
struct EventEquation {
    ExactRational constant{}, linear{}, quadratic{};
    ExactRational at(const ExactRational& t) const {
        return (quadratic*t + linear)*t + constant;
    }
};
struct EquationRoots {
    std::vector<AlgebraicRoot> isolated;
    bool persistent_equality{};
};

inline EquationRoots nonnegative_roots(const EventEquation& equation) {
    EquationRoots result;
    auto retain = [&](AlgebraicRoot root) {
        if (root >= AlgebraicRoot::rational(0)) result.isolated.push_back(std::move(root));
    };
    if (equation.quadratic != 0) {
        const ExactRational discriminant = equation.linear*equation.linear -
                                          4*equation.quadratic*equation.constant;
        if (discriminant < 0) return result;
        retain(AlgebraicRoot::quadratic(equation.quadratic, equation.linear,
                                       equation.constant, RootBranch::lower));
        if (discriminant != 0)
            retain(AlgebraicRoot::quadratic(equation.quadratic, equation.linear,
                                           equation.constant, RootBranch::upper));
    } else if (equation.linear != 0) {
        retain(AlgebraicRoot::linear(equation.linear, equation.constant));
    } else result.persistent_equality = equation.constant == 0;
    return result;
}

// Quarter-turn transforms keep rational coordinates rational. Do not substitute
// rounded cos/sin values into certificate coefficients.
inline event_geometry::ExactPoint quarter_coordinates(
    const event_geometry::ExactPoint& p, unsigned quadrant) {
    switch (quadrant) {
        case 0: return p;
        case 1: return {p.y, -p.x};
        case 2: return {-p.x, -p.y};
        case 3: return {-p.y, p.x};
        default: throw std::invalid_argument("certificate quadrant out of range");
    }
}

inline EventEquation vertex_alignment_equation(
    event_geometry::ExactPoint a, event_geometry::ExactPoint b,
    unsigned quadrant, bool horizontal) {
    a = quarter_coordinates(a, quadrant);
    b = quarter_coordinates(b, quadrant);
    const ExactRational dx = b.x-a.x, dy = b.y-a.y;
    // X=x+t*y, Y=y-t*x; a shared positive normalization is irrelevant.
    return horizontal ? EventEquation{dy, -dx, 0} : EventEquation{dx, dy, 0};
}

inline EventEquation hinge_edge_equation(
    event_geometry::ExactPoint a, event_geometry::ExactPoint b,
    event_geometry::ExactPoint edge_begin, event_geometry::ExactPoint edge_end,
    unsigned quadrant) {
    a = quarter_coordinates(a, quadrant);
    b = quarter_coordinates(b, quadrant);
    edge_begin = quarter_coordinates(edge_begin, quadrant);
    edge_end = quarter_coordinates(edge_end, quadrant);
    if (edge_begin == edge_end) throw std::invalid_argument("zero-length event edge");
    const ExactRational nx = edge_begin.y-edge_end.y;
    const ExactRational ny = edge_end.x-edge_begin.x;
    const ExactRational c = nx*edge_begin.x + ny*edge_begin.y;
    // H=delta(a) intersect eta(b). In the fixed quadrant frame:
    // (1+t²)H = (a.x+t(a.y-b.y)+t²*b.x,
    //             b.y+t(a.x-b.x)+t²*a.y).
    // Substitute into nx*H.x+ny*H.y=c; no trigonometric rounding.
    return {nx*a.x + ny*b.y-c,
            nx*(a.y-b.y) + ny*(a.x-b.x),
            nx*b.x + ny*a.y-c};
}

// H is the corner opposite u in the rectangle with moving ray feet L,D.
// In a fixed quarter frame use ray vectors h=(-1,-t), v=(t,-1).
// For a directed line e let c_e=cross(e,u-p_e). Then
// H=u-c_L*h/cross(e_L,h)-c_D*v/cross(e_D,v).
// Substitution into the third line gives a QUADRATIC after clearing the
// two linear denominators. Expanding homogeneous rotating coordinates
// instead creates a redundant (1+t^2) factor and a formal quartic.
inline EventEquation two_foot_hinge_equation(event_geometry::ExactPoint source,
    event_geometry::ExactPoint left_begin,event_geometry::ExactPoint left_end,
    event_geometry::ExactPoint down_begin,event_geometry::ExactPoint down_end,
    event_geometry::ExactPoint edge_begin,event_geometry::ExactPoint edge_end,unsigned quadrant) {
    using namespace event_geometry;
    struct Line { ExactRational c; std::array<ExactRational,2> h,v; };
    source=quarter_coordinates(source,quadrant);
    auto line=[&](ExactPoint p,ExactPoint q) -> Line {
        p=quarter_coordinates(p,quadrant); q=quarter_coordinates(q,quadrant);
        const auto e=difference(q,p);
        if (e.x==0 && e.y==0) throw std::invalid_argument("zero-length two-foot event edge");
        return {cross(e,difference(source,p)),{e.y,-e.x},{-e.x,-e.y}};
    };
    const auto l=line(left_begin,left_end),d=line(down_begin,down_end),e=line(edge_begin,edge_end);
    std::array<ExactRational,3> p{};
    for (std::size_t i=0;i<2;++i) for (std::size_t j=0;j<2;++j)
        p[i+j]+=e.c*l.h[i]*d.v[j]-l.c*e.h[i]*d.v[j]-d.c*e.v[i]*l.h[j];
    return {p[0],p[1],p[2]};
}

enum class RayFootKind { left, down };
struct FootVertexEquation {
    // In the unnormalized chart, numerator/denominator is X_foot-X_vertex
    // for a left foot, or Y_foot-Y_vertex for a down foot. A denominator zero
    // is a parallel ray/support line, NOT a certified foot incidence.
    EventEquation numerator, denominator;
};

// The equality part of the paper's L(u,e) queries. With u the source and v
// the vertex, a left-foot event puts H=(X_v,Y_u) on e; a down-foot event puts
// H=(X_u,Y_v) on e. These use exact quadratic hinge equations; the coordinate
// difference also records the linear ray/edge denominator for one-sided signs.
// Roots do not establish finite-edge incidence, directed first-exit ownership,
// visibility of the secondary ray, or whether v enters/leaves the staircase.
inline FootVertexEquation foot_vertex_equation(
    event_geometry::ExactPoint source,event_geometry::ExactPoint vertex,
    event_geometry::ExactPoint edge_begin,event_geometry::ExactPoint edge_end,
    unsigned quadrant,RayFootKind foot) {
    if (foot==RayFootKind::left)
        return {hinge_edge_equation(vertex,source,edge_begin,edge_end,quadrant),
                vertex_alignment_equation(edge_begin,edge_end,quadrant,true)};
    if (foot==RayFootKind::down) {
        const auto hinge=hinge_edge_equation(source,vertex,edge_begin,edge_end,quadrant);
        return {{-hinge.constant,-hinge.linear,-hinge.quadratic},
                vertex_alignment_equation(edge_begin,edge_end,quadrant,false)};
    }
    throw std::invalid_argument("unknown ray-foot kind");
}

struct DirectedEquationEvents {
    std::vector<EventAngle> isolated;
    std::array<bool,4> persistent_quadrants{};
};

template<class EquationBuilder>
DirectedEquationEvents directed_equation_events(std::int64_t lap, EquationBuilder build) {
    DirectedEquationEvents events;
    for (unsigned quadrant = 0; quadrant < 4; ++quadrant) {
        const auto roots = nonnegative_roots(build(quadrant));
        events.persistent_quadrants[quadrant] = roots.persistent_equality;
        for (const auto& root : roots.isolated)
            events.isolated.push_back(EventAngle::at(lap, quadrant, root));
    }
    std::sort(events.isolated.begin(), events.isolated.end());
    events.isolated.erase(std::unique(events.isolated.begin(), events.isolated.end()), events.isolated.end());
    return events;
}

} // namespace projectmir::detail::events
