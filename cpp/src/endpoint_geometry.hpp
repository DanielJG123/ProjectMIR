#pragma once

// Local one-sided geometry for steps with one moving ray foot. The supplied
// foot edge must already be visibility-certified as the fixed first exit.
// This header does not perform ray shooting or discover endpoint events.
#include "interior_step_events.hpp"

#include <array>

namespace projectmir::detail::events::endpoint_detail {

using CubicPolynomial = std::array<ExactRational,4>;

inline QuadraticValue polynomial_value(const CubicPolynomial& polynomial,
                                       const EventAngle& angle) {
    const auto t=QuadraticValue::generator(angle.coordinate());
    return ((QuadraticValue(polynomial[3])*t+QuadraticValue(polynomial[2]))*t+
             QuadraticValue(polynomial[1]))*t+QuadraticValue(polynomial[0]);
}

// Evaluate the first nonzero Taylor coefficient exactly, also at cubic event
// keys. At a directed cut the same chart extends analytically to t<0.
inline int polynomial_side_sign(const CubicPolynomial& polynomial,
                                const EventAngle& angle,bool after) {
    if (const int sign=polynomial_value(polynomial,angle).sign()) return sign;
    const auto t=QuadraticValue::generator(angle.coordinate());
    const auto first=(3*QuadraticValue(polynomial[3])*t+
                         2*QuadraticValue(polynomial[2]))*t+QuadraticValue(polynomial[1]);
    if (const int sign=first.sign()) return after ? sign : -sign;
    const auto second=3*QuadraticValue(polynomial[3])*t+QuadraticValue(polynomial[2]);
    if (const int sign=second.sign()) return sign;
    const int third=polynomial[3]<0 ? -1 : polynomial[3]>0 ? 1 : 0;
    return after ? third : -third;
}

inline CubicPolynomial add(const CubicPolynomial& a,const CubicPolynomial& b) {
    CubicPolynomial result{};
    for (std::size_t i=0;i<result.size();++i) result[i]=a[i]+b[i];
    return result;
}
inline CubicPolynomial subtract(const CubicPolynomial& a,const CubicPolynomial& b) {
    CubicPolynomial result{};
    for (std::size_t i=0;i<result.size();++i) result[i]=a[i]-b[i];
    return result;
}
inline CubicPolynomial multiply(const CubicPolynomial& a,const CubicPolynomial& b) {
    CubicPolynomial result{};
    for (std::size_t i=0;i<a.size();++i) for (std::size_t j=0;j<b.size();++j) {
        if (a[i]==0 || b[j]==0) continue;
        if (i+j>=result.size()) throw std::logic_error("endpoint predicate exceeds cubic degree");
        result[i+j]+=a[i]*b[j];
    }
    return result;
}

// Homogeneous unnormalized chart coordinates: (x/w,y/w). A polygon vertex
// has linear numerators and w=1; a fixed-edge foot has quadratic numerators
// and a linear denominator. Supporting a step with two moving feet would
// require a different predicate degree bound and is deliberately excluded.
struct ChartPoint {
    CubicPolynomial x,y,w;
};
inline ChartPoint chart_point(Point point,unsigned quadrant) {
    const auto p=quarter_coordinates(event_geometry::exact(point),quadrant);
    return {{p.x,p.y,0,0},{p.y,-p.x,0,0},{1,0,0,0}};
}
inline ChartPoint foot_chart_point(const Polygon& polygon,paper::VertexRef source,
                                   paper::EdgeRef support,unsigned quadrant,bool left) {
    const auto u=chart_point(interior_detail::vertex(polygon,source),quadrant);
    const auto endpoints=interior_detail::edge(polygon,support);
    const auto p=chart_point(endpoints.first,quadrant);
    const auto q=chart_point(endpoints.second,quadrant);
    const auto dx=subtract(q.x,p.x),dy=subtract(q.y,p.y);
    const auto denominator=left ? dy : dx;
    if (left) return {add(multiply(p.x,dy),multiply(subtract(u.y,p.y),dx)),
                      multiply(u.y,dy),dy};
    return {multiply(u.x,dx),
            add(multiply(p.y,dx),multiply(subtract(u.x,p.x),dy)),dx};
}
inline ChartPoint foot_point(const Polygon& polygon,paper::VertexRef source,
                             paper::EdgeRef support,const EventAngle& angle,bool left) {
    const auto result=foot_chart_point(polygon,source,support,angle.quadrant(),left);
    interior_detail::supported(polynomial_value(result.w,angle)!=0,
                               "moving foot has a zero ray/edge denominator");
    return result;
}

inline int quotient_side_sign(const CubicPolynomial& numerator,const CubicPolynomial& denominator,
                              const EventAngle& angle,bool after) {
    const int denominator_sign=polynomial_side_sign(denominator,angle,after);
    interior_detail::supported(denominator_sign!=0,"moving-foot predicate has a zero denominator");
    return polynomial_side_sign(numerator,angle,after)*denominator_sign;
}
inline int coordinate_difference_sign(const ChartPoint& from,const ChartPoint& to,
                                      bool horizontal,const EventAngle& angle,bool after) {
    const auto& a=horizontal ? from.y : from.x;
    const auto& b=horizontal ? to.y : to.x;
    return quotient_side_sign(subtract(multiply(b,from.w),multiply(a,to.w)),
                              multiply(from.w,to.w),angle,after);
}

inline bool supports_step_on_side(const ChartPoint& a,const ChartPoint& b,
                                  const ChartPoint& p,const ChartPoint& q,
                                  const EventAngle& angle,bool after) {
    const auto dx=subtract(q.x,p.x),dy=subtract(q.y,p.y);
    if (polynomial_side_sign(dx,angle,after)<=0 || polynomial_side_sign(dy,angle,after)>=0 ||
        coordinate_difference_sign(p,a,false,angle,after)<0 ||
        coordinate_difference_sign(a,q,false,angle,after)<0 ||
        coordinate_difference_sign(q,b,true,angle,after)<0 ||
        coordinate_difference_sign(b,p,true,angle,after)<0) return false;

    auto domain_side=[&](const ChartPoint& point) {
        const auto x=subtract(point.x,multiply(p.x,point.w));
        const auto y=subtract(point.y,multiply(p.y,point.w));
        return quotient_side_sign(subtract(multiply(dx,y),multiply(dy,x)),point.w,angle,after);
    };
    if (domain_side(a)<0 || domain_side(b)<0) return false;

    // H=(a.x,b.y). At most one endpoint moves, so multiplying the two
    // denominators leaves a numerator of degree at most three.
    const auto hx=subtract(a.x,multiply(p.x,a.w));
    const auto hy=subtract(b.y,multiply(p.y,b.w));
    const auto hinge=subtract(multiply(multiply(dx,hy),a.w),
                              multiply(multiply(dy,hx),b.w));
    return quotient_side_sign(hinge,multiply(a.w,b.w),angle,after)<0;
}

// Constant-size candidate classification, mirroring the interior predicate:
// positive step dimensions, a descending finite edge, both axis intersections
// on that edge, both endpoints on its domain side, and the hinge outside.
// Compatible hidden edges remain possible without the caller's visibility
// certificate; ambiguity is rejected rather than resolved by arbitrary order.
inline std::optional<paper::EdgeRef> support_on_side(const Polygon& polygon,
    paper::VertexRef source,Endpoint first,Endpoint last,paper::EdgeRef foot_edge,
    const std::vector<paper::EdgeRef>& candidates,const EventAngle& angle,bool after) {
    using interior_detail::supported;
    supported((first.kind==EndpointKind::vertex || first.kind==EndpointKind::left_foot) &&
              (last.kind==EndpointKind::vertex || last.kind==EndpointKind::down_foot),
              "moving-foot step has an invalid endpoint role");
    supported(first.kind==EndpointKind::vertex || last.kind==EndpointKind::vertex,
              "two moving feet require a separate endpoint planner");
    const auto a=first.kind==EndpointKind::vertex ?
        chart_point(interior_detail::vertex(polygon,first.vertex),angle.quadrant()) :
        foot_point(polygon,source,foot_edge,angle,true);
    const auto b=last.kind==EndpointKind::vertex ?
        chart_point(interior_detail::vertex(polygon,last.vertex),angle.quadrant()) :
        foot_point(polygon,source,foot_edge,angle,false);
    supported(coordinate_difference_sign(a,b,false,angle,after)>0 &&
              coordinate_difference_sign(a,b,true,angle,after)<0,
              "moving-foot step is collapsed in the requested one-sided state");
    std::optional<paper::EdgeRef> result;
    for (const auto& candidate:candidates) {
        const auto endpoints=interior_detail::edge(polygon,candidate);
        if (!supports_step_on_side(a,b,chart_point(endpoints.first,angle.quadrant()),
                                   chart_point(endpoints.second,angle.quadrant()),angle,after)) continue;
        supported(!result || *result==candidate,
                  "multiple local supports require a compound visibility planner");
        result=candidate;
    }
    return result;
}

} // namespace projectmir::detail::events::endpoint_detail
