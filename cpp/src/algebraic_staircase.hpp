#pragma once

#include "algebraic_rectangle.hpp"
#include "staircase_frontier.hpp"

namespace projectmir::detail::events {
class AlgebraicStaircaseDomain {
public:
    std::vector<FrontierVertex<AlgebraicPoint>> vertices;
    std::vector<FrontierEdge<AlgebraicPoint>> edges;
    std::vector<std::vector<AlgebraicPoint>> rings;
    AlgebraicStaircaseDomain(const Polygon& polygon,const EventAngle& angle) {
        auto append=[&](const Ring& ring,std::size_t r) {
            if (ring.size()<3) throw std::invalid_argument("algebraic staircase needs nonempty rings");
            std::vector<AlgebraicPoint> converted;
            for (auto p:ring) converted.push_back(algebraic_local_point(p,angle));
            for (std::size_t i=0;i<ring.size();++i) {
                const auto a=event_geometry::exact(ring[(i+ring.size()-1)%ring.size()]);
                const auto b=event_geometry::exact(ring[i]);
                const auto c=event_geometry::exact(ring[(i+1)%ring.size()]);
                const bool tip=event_geometry::cross(event_geometry::difference(b,a),
                                                     event_geometry::difference(c,b))<0;
                vertices.push_back({converted[i],{r,i},tip});
                edges.push_back({converted[i],converted[(i+1)%ring.size()],{r,i}});
            }
            rings.push_back(std::move(converted));
        };
        append(polygon.outer,0);
        for (std::size_t r=0;r<polygon.holes.size();++r) append(polygon.holes[r],r+1);
    }
    bool contains(const AlgebraicPoint& point) const {
        if (location(rings.front(),point)<0) return false;
        for (std::size_t i=1;i<rings.size();++i) if (location(rings[i],point)>0) return false;
        return true;
    }
    // First exit along a negative local coordinate axis, including immediate
    // exits, tangencies and overlaps. Partition at every boundary incidence.
    AlgebraicPoint axis_exit(const AlgebraicPoint& source,bool horizontal) const {
        if (!contains(source)) throw std::invalid_argument("algebraic ray source is outside domain");
        const auto along=horizontal ? source.x : source.y;
        const auto level=horizontal ? source.y : source.x;
        std::vector<QuadraticValue> cuts{0};
        auto retain=[&](const QuadraticValue& coordinate) {
            if (coordinate<=along) cuts.push_back(along-coordinate);
        };
        for (const auto& edge:edges) {
            const auto a=horizontal ? edge.a.x : edge.a.y;
            const auto b=horizontal ? edge.b.x : edge.b.y;
            const auto h=horizontal ? edge.a.y : edge.a.x;
            const auto k=horizontal ? edge.b.y : edge.b.x;
            if (h==k) { if (h==level) { retain(a); retain(b); } }
            else {
                const auto s=(level-h)/(k-h);
                if (s>=0 && s<=1) retain(a+s*(b-a));
            }
        }
        std::sort(cuts.begin(),cuts.end());
        cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
        auto point=[&](const QuadraticValue& distance) -> AlgebraicPoint {
            return horizontal ? AlgebraicPoint{source.x-distance,source.y} :
                                AlgebraicPoint{source.x,source.y-distance};
        };
        for (std::size_t i=1;i<cuts.size();++i)
            if (!contains(point((cuts[i-1]+cuts[i])/2))) return point(cuts[i-1]);
        if (!contains(point(cuts.back()+1))) return point(cuts.back());
        throw std::logic_error("algebraic ray did not leave bounded polygon");
    }
private:
    static int location(const std::vector<AlgebraicPoint>& ring,const AlgebraicPoint& p) {
        bool inside=false;
        for (std::size_t i=0;i<ring.size();++i) {
            const auto& a=ring[i]; const auto& b=ring[(i+1)%ring.size()];
            if ((p.x-a.x)*(b.y-a.y)==(p.y-a.y)*(b.x-a.x) &&
                std::min(a.x,b.x)<=p.x && p.x<=std::max(a.x,b.x) &&
                std::min(a.y,b.y)<=p.y && p.y<=std::max(a.y,b.y)) return 0;
            if ((a.y>p.y)!=(b.y>p.y))
                if (p.x<a.x+(p.y-a.y)*(b.x-a.x)/(b.y-a.y)) inside=!inside;
        }
        return inside ? 1 : -1;
    }
};
struct AlgebraicStaircase {
    paper::VertexRef source;
    EventAngle angle;
    AlgebraicPoint left_foot,down_foot;
    std::vector<FrontierNode<AlgebraicPoint>> nodes;
};
inline AlgebraicStaircase algebraic_staircase(
    const Polygon& polygon,paper::VertexRef source,const EventAngle& angle) {
    const AlgebraicStaircaseDomain domain(polygon,angle);
    const auto& origin=domain.rings.at(source.ring).at(source.vertex);
    const auto left=domain.axis_exit(origin,true),down=domain.axis_exit(origin,false);
    return {source,angle,left,down,
            staircase_frontier(origin,left,down,domain.vertices,domain.edges)};
}
} // namespace projectmir::detail::events
