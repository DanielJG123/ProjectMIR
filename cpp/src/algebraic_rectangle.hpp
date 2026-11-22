#pragma once

#include "quadratic_value.hpp"
#include "event_equations.hpp"
#include <algorithm>
#include <vector>

namespace projectmir::detail::events {
struct AlgebraicPoint { QuadraticValue x,y; };
struct AlgebraicRectangle {
    EventAngle angle;
    QuadraticValue left,right,bottom,top;
    QuadraticValue area() const {
        const auto t=QuadraticValue::generator(angle.coordinate());
        return (right-left)*(top-bottom)/(1+t*t);
    }
};
inline AlgebraicPoint algebraic_local_point(Point point,const EventAngle& angle) {
    const auto p=quarter_coordinates(event_geometry::exact(point),angle.quadrant());
    const auto t=QuadraticValue::generator(angle.coordinate());
    return {QuadraticValue(p.x)+t*QuadraticValue(p.y),
            QuadraticValue(p.y)-t*QuadraticValue(p.x)};
}

// Exact closed segment visibility in the local chart. Endpoints may lie in
// one quadratic (or same-key cubic) field. Partition at every finite boundary
// intersection and collinear-overlap endpoint; domain membership is constant
// on each open cell. This preserves tangent contacts and rejects exit/re-entry.
// O(n^2) arithmetic work, O(n) storage; no angular or spatial epsilon.
inline bool algebraic_segment_contained(const Polygon& polygon,const EventAngle& angle,
                                        const AlgebraicPoint& first,const AlgebraicPoint& last) {
    std::vector<std::vector<AlgebraicPoint>> rings;
    auto append=[&](const Ring& ring) {
        if (ring.size()<3) throw std::invalid_argument("algebraic domain needs nonempty rings");
        std::vector<AlgebraicPoint> points;
        for (const auto point:ring) points.push_back(algebraic_local_point(point,angle));
        rings.push_back(std::move(points));
    };
    append(polygon.outer);
    for (const auto& hole:polygon.holes) append(hole);
    auto contains=[&](const AlgebraicPoint& point) {
        auto location=[&](const std::vector<AlgebraicPoint>& ring) {
            bool inside=false;
            for (std::size_t i=0;i<ring.size();++i) {
                const auto& a=ring[i]; const auto& b=ring[(i+1)%ring.size()];
                if ((b.x-a.x)*(point.y-a.y)==(b.y-a.y)*(point.x-a.x) &&
                    std::min(a.x,b.x)<=point.x && point.x<=std::max(a.x,b.x) &&
                    std::min(a.y,b.y)<=point.y && point.y<=std::max(a.y,b.y)) return 0;
                if ((a.y>point.y)!=(b.y>point.y) &&
                    point.x<a.x+(point.y-a.y)*(b.x-a.x)/(b.y-a.y)) inside=!inside;
            }
            return inside ? 1 : -1;
        };
        if (location(rings.front())<0) return false;
        for (std::size_t i=1;i<rings.size();++i) if (location(rings[i])>0) return false;
        return true;
    };
    if (!contains(first) || !contains(last)) return false;
    const auto dx=last.x-first.x,dy=last.y-first.y;
    if (dx==0 && dy==0) return true;
    std::vector<QuadraticValue> cuts{0,1};
    auto retain=[&](const QuadraticValue& value) { if (0<value && value<1) cuts.push_back(value); };
    for (const auto& ring:rings) for (std::size_t i=0;i<ring.size();++i) {
        const auto& a=ring[i]; const auto& b=ring[(i+1)%ring.size()];
        const auto ex=b.x-a.x,ey=b.y-a.y,ox=a.x-first.x,oy=a.y-first.y;
        const auto denominator=dx*ey-dy*ex;
        if (denominator!=0) {
            const auto s=(ox*dy-oy*dx)/denominator;
            if (0<=s && s<=1) retain((ox*ey-oy*ex)/denominator);
        } else if (ox*dy==oy*dx) {
            retain(dx!=0 ? ox/dx : oy/dy);
            retain(dx!=0 ? (b.x-first.x)/dx : (b.y-first.y)/dy);
        }
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    for (std::size_t i=1;i<cuts.size();++i) {
        const auto s=(cuts[i-1]+cuts[i])/2;
        if (!contains({first.x+s*dx,first.y+s*dy})) return false;
    }
    return true;
}

// For a valid closed polygonal domain, absence of boundary from the open
// rectangle makes domain membership constant on its connected interior.
// One interior point decides it; closed-domain semantics include the closure.
// This also detects wholly enclosed holes and arbitrarily thin incursions.
inline bool algebraic_rectangle_contained(const Polygon& polygon,const AlgebraicRectangle& r) {
    if (!(r.left<r.right && r.bottom<r.top))
        throw std::invalid_argument("algebraic rectangle requires positive extents");
    std::vector<std::vector<AlgebraicPoint>> rings;
    auto append=[&](const Ring& ring) {
        if (ring.size()<3) throw std::invalid_argument("algebraic domain needs nonempty rings");
        std::vector<AlgebraicPoint> converted;
        for (auto p:ring) converted.push_back(algebraic_local_point(p,r.angle));
        rings.push_back(std::move(converted));
    };
    append(polygon.outer);
    for (const auto& ring:polygon.holes) append(ring);
    for (const auto& ring:rings) for (std::size_t i=0;i<ring.size();++i) {
        const auto& a=ring[i]; const auto& b=ring[(i+1)%ring.size()];
        QuadraticValue lo=0,hi=1;
        auto clip=[&](const QuadraticValue& x,const QuadraticValue& y,
                      const QuadraticValue& lower,const QuadraticValue& upper) {
            if (x==y) return lower<x && x<upper;
            auto start=(lower-x)/(y-x),stop=(upper-x)/(y-x);
            if (stop<start) std::swap(start,stop);
            lo=std::max(lo,start); hi=std::min(hi,stop);
            return lo<hi;
        };
        if (clip(a.x,b.x,r.left,r.right) && clip(a.y,b.y,r.bottom,r.top)) return false;
    }
    const AlgebraicPoint center{(r.left+r.right)/2,(r.bottom+r.top)/2};
    auto inside=[&](const std::vector<AlgebraicPoint>& ring) {
        bool result=false;
        for (std::size_t i=0;i<ring.size();++i) {
            const auto& a=ring[i]; const auto& b=ring[(i+1)%ring.size()];
            if ((a.y>center.y)!=(b.y>center.y)) {
                const auto x=a.x+(center.y-a.y)*(b.x-a.x)/(b.y-a.y);
                if (center.x<x) result=!result;
            }
        }
        return result;
    };
    if (!inside(rings.front())) return false;
    for (std::size_t i=1;i<rings.size();++i) if (inside(rings[i])) return false;
    return true;
}

// Floating-point interval filter. It returns true only when outward-rounded
// interval arithmetic PROVES that polygon boundary meets the open rectangle:
// a vertex strictly inside it, or an edge crossing its interior (strict
// overlap on both box axes and on the edge normal separates nothing). Either
// puts exterior points inside the rectangle. Inconclusive cases return false
// and are decided by the exact predicate.
namespace containment_filter {
struct Interval {
    double lo,hi;
    static double down(double v) {return std::nextafter(v,-std::numeric_limits<double>::infinity());}
    static double up(double v) {return std::nextafter(v,std::numeric_limits<double>::infinity());}
    friend Interval operator+(Interval a,Interval b) {return {down(a.lo+b.lo),up(a.hi+b.hi)};}
    friend Interval operator-(Interval a,Interval b) {return {down(a.lo-b.hi),up(a.hi-b.lo)};}
    friend Interval operator*(Interval a,Interval b) {
        const double p[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
        return {down(*std::min_element(p,p+4)),up(*std::max_element(p,p+4))};
    }
};
inline Interval point(double v) {return {v,v};}
inline Interval of(const QuadraticValue& v) {const auto b=v.approximate();return {b.first,b.second};}
} // namespace containment_filter
inline bool boundary_certainly_enters(const Polygon& polygon,const AlgebraicRectangle& r) {
    using namespace containment_filter;
    const auto t=of(QuadraticValue::generator(r.angle.coordinate()));
    const Interval L=of(r.left),R=of(r.right),B=of(r.bottom),T=of(r.top);
    if (!(std::isfinite(t.lo) && std::isfinite(t.hi) && std::isfinite(L.lo) && std::isfinite(R.hi) &&
          std::isfinite(B.lo) && std::isfinite(T.hi))) return false;
    auto local=[&](Point p) {
        // Quarter rotations of a double are exact doubles.
        const auto q=quarter_coordinates(event_geometry::exact(p),r.angle.quadrant());
        const Interval x=point(q.x.convert_to<double>()),y=point(q.y.convert_to<double>());
        return std::pair<Interval,Interval>{x+t*y,y-t*x};
    };
    auto check=[&](const Ring& ring) {
        std::vector<std::pair<Interval,Interval>> v;
        for (const auto p:ring) v.push_back(local(p));
        for (const auto& [x,y]:v) if (L.hi<x.lo && x.hi<R.lo && B.hi<y.lo && y.hi<T.lo) return true;
        for (std::size_t i=0;i<v.size();++i) {
            const auto& [ax,ay]=v[i];const auto& [bx,by]=v[(i+1)%v.size()];
            // A closed segment meets the open box iff their projections
            // overlap strictly on x, y and the segment normal (the facet
            // normals of their Minkowski difference). Test each certainly.
            const bool x_overlap=std::max(ax.lo,bx.lo)>L.hi && std::min(ax.hi,bx.hi)<R.lo;
            const bool y_overlap=std::max(ay.lo,by.lo)>B.hi && std::min(ay.hi,by.hi)<T.lo;
            if (!x_overlap || !y_overlap) continue;
            const Interval nx=ay-by,ny=bx-ax,c=nx*ax+ny*ay;
            Interval lo{std::numeric_limits<double>::infinity(),std::numeric_limits<double>::infinity()};
            Interval hi{-std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()};
            bool undefined=std::isnan(c.lo) || std::isnan(c.hi);
            for (const auto& X:{L,R}) for (const auto& Y:{B,T}) {
                const auto value=nx*X+ny*Y;
                // std::min/max would silently drop a NaN from overflow.
                undefined=undefined || std::isnan(value.lo) || std::isnan(value.hi);
                lo={std::min(lo.lo,value.lo),std::min(lo.hi,value.hi)};
                hi={std::max(hi.lo,value.lo),std::max(hi.hi,value.hi)};
            }
            // min over corners < c < max over corners, certainly.
            if (!undefined && lo.hi<c.lo && c.hi<hi.lo) return true;
        }
        return false;
    };
    if (check(polygon.outer)) return true;
    for (const auto& hole:polygon.holes) if (check(hole)) return true;
    return false;
}

// Branch-and-bound for a maximum-only search over ALL types. Every offered
// area belongs to an exactly contained rectangle, so the global maximum is at
// least that large; a candidate with a STRICTLY smaller exact area can never
// be the answer and needs no containment test. Equal areas are never pruned,
// so A--F tie-breaking is unaffected. Inspection and type-restricted searches
// install no incumbent and therefore evaluate everything.
class AreaIncumbent {
public:
    // Outward-rounded bounds decide almost every comparison; overlapping
    // bounds (including exact ties) fall back to exact comparison.
    bool below(const QuadraticValue& area) const {
        if (!best_) return false;
        const auto a=area.approximate();
        if (a.second<bounds_.first) return true;
        if (bounds_.second<a.first) return false;
        return area<*best_;
    }
    void offer(const QuadraticValue& area) {
        if (best_ && !below_exactly(*best_,area)) return;
        best_=area;bounds_=area.approximate();
    }
    const std::optional<QuadraticValue>& best() const {return best_;}
    // A double lower bound of the incumbent area (none before the first offer).
    std::optional<double> lower_bound() const {
        return best_ ? std::optional<double>(bounds_.first) : std::nullopt;
    }
    std::size_t pruned{};
private:
    static bool below_exactly(const QuadraticValue& a,const QuadraticValue& b) {
        const auto x=a.approximate(),y=b.approximate();
        if (x.second<y.first) return true;
        if (y.second<x.first) return false;
        return a<b;
    }
    std::optional<QuadraticValue> best_;
    std::pair<double,double> bounds_;
};
inline AreaIncumbent*& active_area_incumbent() {
    thread_local AreaIncumbent* incumbent=nullptr;
    return incumbent;
}
class ScopedAreaIncumbent {
public:
    explicit ScopedAreaIncumbent(AreaIncumbent& incumbent) : previous_(active_area_incumbent()) {
        active_area_incumbent()=&incumbent;
    }
    ~ScopedAreaIncumbent() {active_area_incumbent()=previous_;}
    ScopedAreaIncumbent(const ScopedAreaIncumbent&)=delete;
    ScopedAreaIncumbent& operator=(const ScopedAreaIncumbent&)=delete;
private:
    AreaIncumbent* previous_;
};
// Test mode (default off): breaking-configuration scans test only the extra
// contacts drawn in the journal's Figure 2 for each subtype, closed under the
// left-right mirror, instead of every vertex/side and corner/edge incidence.
// It exists to compare against the superset scan; it is not the default
// because its completeness rests on that figure being complete.
inline bool& paper_breaking_configurations() {
    thread_local bool enabled=false;
    return enabled;
}
class ScopedPaperBreakingConfigurations {
public:
    explicit ScopedPaperBreakingConfigurations(bool enabled) : previous_(paper_breaking_configurations()) {
        paper_breaking_configurations()=enabled;
    }
    ~ScopedPaperBreakingConfigurations() {paper_breaking_configurations()=previous_;}
    ScopedPaperBreakingConfigurations(const ScopedPaperBreakingConfigurations&)=delete;
    ScopedPaperBreakingConfigurations& operator=(const ScopedPaperBreakingConfigurations&)=delete;
private:
    bool previous_;
};
// Incidence features as bits: corners BL,BR,TR,TL = 0..3; sides B,R,T,L = 4..7.
using IncidenceMask=unsigned;
constexpr IncidenceMask all_incidences=0xFFu;
constexpr IncidenceMask incidence_bit(unsigned feature) {return 1u<<feature;}
// Left-right mirror: BL<->BR, TR<->TL, R<->L; bottom and top are fixed.
constexpr IncidenceMask mirrored_incidences(IncidenceMask m) {
    constexpr unsigned image[8]={1,0,3,2,4,7,6,5};
    IncidenceMask out=0;
    for (unsigned f=0;f<8;++f) if (m&incidence_bit(f)) out|=incidence_bit(image[f]);
    return out;
}
// Figure 2 extra contacts with their mirrors, for the given canonical set.
constexpr IncidenceMask figure2_incidences(IncidenceMask canonical) {
    return canonical|mirrored_incidences(canonical);
}
// True when an area cannot exceed the active incumbent (never when none is set).
inline bool area_below_incumbent(const QuadraticValue& area) {
    auto* incumbent=active_area_incumbent();
    if (!incumbent || !incumbent->best() || !incumbent->below(area)) return false;
    ++incumbent->pruned;
    return true;
}
// Containment test for an emitted candidate. Returns false, without testing,
// for a candidate that cannot beat the incumbent; a contained candidate
// raises the incumbent. With no incumbent this is exactly the predicate.
inline bool candidate_contained(const Polygon& polygon,const AlgebraicRectangle& r) {
    auto* incumbent=active_area_incumbent();
    if (!incumbent) return !boundary_certainly_enters(polygon,r) && algebraic_rectangle_contained(polygon,r);
    const auto area=r.area();
    if (area_below_incumbent(area) || boundary_certainly_enters(polygon,r) ||
        !algebraic_rectangle_contained(polygon,r)) return false;
    incumbent->offer(area);
    return true;
}
} // namespace projectmir::detail::events
