#pragma once

// Section 4.2: C(p,q) = boundary(V(p) intersect V(q)) intersect D(pq).
// D is the CLOSED diameter disk, not merely its circumference. In particular,
// visibility windows and zero-width visibility needles must survive clipping.
#include "exact_visibility.hpp"
#include <array>

namespace projectmir::detail::events {

struct CommonVisibilityPiece {
    event_geometry::ExactPoint first,last; // Rational supporting segment.
    AlgebraicRoot begin,end; // Closed parameter interval on first + s*(last-first).
    paper::VertexRef owner; // Which visibility boundary supplied this piece.
    std::optional<paper::EdgeRef> edge;
    bool needle{};

    AlgebraicPoint point(const AlgebraicRoot& parameter) const {
        const auto s=QuadraticValue::generator(parameter);
        return {QuadraticValue(first.x)+s*QuadraticValue(ExactRational(last.x-first.x)),
                QuadraticValue(first.y)+s*QuadraticValue(ExactRational(last.y-first.y))};
    }
    bool contains(const AlgebraicPoint& p) const {
        const QuadraticValue dx(ExactRational(last.x-first.x)),dy(ExactRational(last.y-first.y));
        const auto x=p.x-QuadraticValue(first.x),y=p.y-QuadraticValue(first.y);
        if (dx==0 && dy==0) return x==0 && y==0;
        if (x*dy!=y*dx) return false;
        const auto parameter=(dx!=0 ? x/dx : y/dy).as_root();
        return begin<=parameter && parameter<=end;
    }
};
struct CommonVisibilityDirection {
    EventAngle angle; // Lap zero; same directed-ray convention as V(p).
    std::size_t piece;
    bool last{};
};

class ExactCommonVisibility {
    using Point=event_geometry::ExactPoint;
    struct Segment { Point first,last; std::optional<paper::EdgeRef> edge; bool needle{}; };
public:
    // Regions must belong to the same canonical polygon. Geometry is copied;
    // neither the regions nor the polygon need to outlive this object.
    ExactCommonVisibility(const ExactVisibilityRegion& p,const ExactVisibilityRegion& q)
        : p_(p.origin()),q_(q.origin()) {
        if (p_==q_) throw std::invalid_argument("C(p,q) requires distinct sources");
        const auto a=segments(p),b=segments(q);
        intersect(a,b,p.source(),q);
        intersect(b,a,q.source(),p);
        for (std::size_t i=0;i<pieces_.size();++i) for (bool last:{false,true}) {
            const auto point=pieces_[i].point(last ? pieces_[i].end : pieces_[i].begin);
            for (bool second:{false,true}) {
                const auto& origin=second ? q_ : p_;
                const AlgebraicPoint d{point.x-QuadraticValue(origin.x),point.y-QuadraticValue(origin.y)};
                // The source itself is retained geometrically but has no angle.
                if (d.x!=0 || d.y!=0)
                    directions_[second].push_back({visibility_detail::direction_angle(d),i,last});
            }
        }
        for (auto& list:directions_) std::stable_sort(list.begin(),list.end(),
            [](const auto& a,const auto& b) { return a.angle<b.angle; });
    }
    const std::vector<CommonVisibilityPiece>& pieces() const { return pieces_; }
    const std::vector<CommonVisibilityDirection>& directions(bool from_second=false) const {
        return directions_[from_second];
    }
    bool contains(const AlgebraicPoint& point) const {
        return std::any_of(pieces_.begin(),pieces_.end(),[&](const auto& piece) { return piece.contains(point); });
    }
    bool contains(const Point& point) const { return contains(AlgebraicPoint{point.x,point.y}); }

private:
    Point p_,q_;
    std::vector<CommonVisibilityPiece> pieces_;
    std::array<std::vector<CommonVisibilityDirection>,2> directions_;

    static std::vector<Segment> segments(const ExactVisibilityRegion& region) {
        std::vector<Segment> result;
        for (const auto& p:region.boundary()) result.push_back({p.first,p.last,p.edge,false});
        for (const auto& p:region.needles()) result.push_back({p.first,p.last,{},true});
        return result;
    }
    static void cuts(const Segment& a,const Segment& b,std::vector<ExactRational>& values) {
        using namespace event_geometry;
        const auto d=difference(a.last,a.first),e=difference(b.last,b.first),o=difference(b.first,a.first);
        const auto denominator=cross(d,e);
        auto retain=[&](ExactRational s) { if (0<=s && s<=1) values.push_back(std::move(s)); };
        if (denominator!=0) {
            const ExactRational t=cross(o,d)/denominator;
            if (0<=t && t<=1) retain(ExactRational(cross(o,e)/denominator));
        } else if (cross(o,d)==0) {
            for (const auto& endpoint:{b.first,b.last})
                retain(d.x!=0 ? ExactRational((endpoint.x-a.first.x)/d.x) :
                                ExactRational((endpoint.y-a.first.y)/d.y));
        }
    }
    void disk_clip(const Segment& segment,paper::VertexRef owner,
                   const ExactRational& start,const ExactRational& finish) {
        using namespace event_geometry;
        const auto d=difference(segment.last,segment.first);
        const auto a=difference(segment.first,p_),b=difference(segment.first,q_);
        // dot(x-p,x-q)<=0 characterizes the closed diameter disk.
        const ExactRational A=d.x*d.x+d.y*d.y;
        const ExactRational B=d.x*(a.x+b.x)+d.y*(a.y+b.y);
        const ExactRational C=a.x*b.x+a.y*b.y;
        const ExactRational discriminant=B*B-4*A*C;
        if (discriminant<0) return;
        const auto begin=std::max(AlgebraicRoot::rational(start),AlgebraicRoot::quadratic(A,B,C,RootBranch::lower));
        const auto end=std::min(AlgebraicRoot::rational(finish),AlgebraicRoot::quadratic(A,B,C,RootBranch::upper));
        if (begin<=end) pieces_.push_back({segment.first,segment.last,begin,end,owner,segment.edge,segment.needle});
    }
    void intersect(const std::vector<Segment>& source,const std::vector<Segment>& other,
                   paper::VertexRef owner,const ExactVisibilityRegion& region) {
        using namespace event_geometry;
        for (const auto& segment:source) {
            std::vector<ExactRational> values{0,1};
            for (const auto& obstacle:other) cuts(segment,obstacle,values);
            std::sort(values.begin(),values.end());
            values.erase(std::unique(values.begin(),values.end()),values.end());
            const auto d=difference(segment.last,segment.first);
            std::vector<bool> cells(values.size()-1);
            for (std::size_t i=0;i<cells.size();++i)
                cells[i]=region.contains(along(segment.first,d,ExactRational((values[i]+values[i+1])/2)));
            // Membership is constant between ALL boundary/needle intersections.
            // Coalesce adjacent cells, but retain isolated intersections as well.
            for (std::size_t i=0;i<values.size();) {
                if (i<cells.size() && cells[i]) {
                    const auto first=i;
                    while (i<cells.size() && cells[i]) ++i;
                    disk_clip(segment,owner,values[first],values[i]);
                    ++i;
                } else {
                    if ((i==0 || !cells[i-1]) && region.contains(along(segment.first,d,values[i])))
                        disk_clip(segment,owner,values[i],values[i]);
                    ++i;
                }
            }
        }
    }
};

} // namespace projectmir::detail::events
