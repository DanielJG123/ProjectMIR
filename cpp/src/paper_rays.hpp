#pragma once

// Closed first-exit queries used by the separate Section 7 generator. No
// staircase is constructed; AlgebraicStaircaseDomain supplies boundary data.
#include "algebraic_staircase.hpp"
#include <map>

namespace projectmir::detail::events {
struct PaperRayExit {AlgebraicPoint point;std::vector<paper::EdgeRef> edges;bool positive{};};
inline PaperRayExit paper_axis_exit(const AlgebraicStaircaseDomain& domain,const AlgebraicPoint& source,
                                    unsigned direction) {
    if (direction>3) throw std::invalid_argument("unknown paper ray direction");
    const bool horizontal=direction%2==0,positive=direction>=2;
    const auto along=horizontal ? source.x : source.y,level=horizontal ? source.y : source.x;
    std::vector<QuadraticValue> cuts{0};
    auto retain=[&](const QuadraticValue& coordinate) {
        const auto distance=positive ? coordinate-along : along-coordinate;
        if (distance>=0) cuts.push_back(distance);
    };
    for (const auto& edge:domain.edges) {
        const auto a=horizontal ? edge.a.x : edge.a.y,b=horizontal ? edge.b.x : edge.b.y;
        const auto h=horizontal ? edge.a.y : edge.a.x,k=horizontal ? edge.b.y : edge.b.x;
        if (h==k) {if (h==level) {retain(a);retain(b);}}
        else {
            const auto s=(level-h)/(k-h);
            if (0<=s && s<=1) retain(a+s*(b-a));
        }
    }
    std::sort(cuts.begin(),cuts.end());cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    auto point=[&](const QuadraticValue& distance) -> AlgebraicPoint {
        const auto coordinate=positive ? along+distance : along-distance;
        return horizontal ? AlgebraicPoint{coordinate,level} : AlgebraicPoint{level,coordinate};
    };
    QuadraticValue last=cuts.back();
    for (std::size_t i=1;i<cuts.size();++i) if (!domain.contains(point((cuts[i-1]+cuts[i])/2))) {last=cuts[i-1];break;}
    PaperRayExit out{point(last),{},last>0};
    for (const auto& edge:domain.edges) {
        const auto& p=out.point;
        if ((p.x-edge.a.x)*(edge.b.y-edge.a.y)==(p.y-edge.a.y)*(edge.b.x-edge.a.x) &&
            std::min(edge.a.x,edge.b.x)<=p.x && p.x<=std::max(edge.a.x,edge.b.x) &&
            std::min(edge.a.y,edge.b.y)<=p.y && p.y<=std::max(edge.a.y,edge.b.y)) out.edges.push_back(edge.ref);
    }
    return out;
}

// All boundary contacts on the closed first-exit prefix, including source
// incidences and tangencies before the final exit. This includes the limiting
// feet when an exact ray continues past a tangent vertex. It avoids choosing
// one incident edge at a simultaneous event and losing its other owner.
inline std::vector<PaperRayExit> paper_ray_contacts(const AlgebraicStaircaseDomain& domain,
                                                  const AlgebraicPoint& source,unsigned direction) {
    const auto exit=paper_axis_exit(domain,source,direction);
    const bool horizontal=direction%2==0,positive=direction>=2;
    const auto along=horizontal ? source.x : source.y,level=horizontal ? source.y : source.x;
    const auto finish=horizontal ? exit.point.x : exit.point.y;
    std::map<QuadraticValue,std::vector<paper::EdgeRef>> contacts;
    auto retain=[&](const QuadraticValue& coordinate,paper::EdgeRef e) {
        if ((positive ? along<=coordinate && coordinate<=finish : finish<=coordinate && coordinate<=along))
            contacts[coordinate].push_back(e);
    };
    for (const auto& edge:domain.edges) {
        const auto a=horizontal ? edge.a.x : edge.a.y,b=horizontal ? edge.b.x : edge.b.y;
        const auto h=horizontal ? edge.a.y : edge.a.x,k=horizontal ? edge.b.y : edge.b.x;
        if (h==k) {if (h==level) {retain(a,edge.ref);retain(b,edge.ref);if (std::min(a,b)<=along && along<=std::max(a,b)) retain(along,edge.ref);}}
        else {
            const auto s=(level-h)/(k-h);
            if (0<=s && s<=1) retain(a+s*(b-a),edge.ref);
        }
    }
    std::vector<PaperRayExit> out;
    for (auto& item:contacts) out.push_back({horizontal ? AlgebraicPoint{item.first,level} : AlgebraicPoint{level,item.first},
                                           std::move(item.second),item.first!=along});
    return out;
}
} // namespace projectmir::detail::events
