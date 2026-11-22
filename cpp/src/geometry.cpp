#include "internal.hpp"

#include "exact_number.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace projectmir::detail {

Point add(Point a, Point b) { return {a.x + b.x, a.y + b.y}; }
Point sub(Point a, Point b) { return {a.x - b.x, a.y - b.y}; }
Point mul(Point a, double s) { return {a.x * s, a.y * s}; }
double dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
double cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
double norm2(Point a) { return dot(a, a); }
Point rotate(Point p, double a) {
    const double c = std::cos(a), s = std::sin(a);
    return {c * p.x - s * p.y, s * p.x + c * p.y};
}

double signed_area(const Ring& ring) {
    if (ring.empty()) return 0.0;
    // Translate before accumulating cross products. Polygon area is
    // translation invariant, and local coordinates avoid catastrophic
    // cancellation when a small polygon has a very large world offset.
    const Point origin=ring.front();
    long double twice = 0.0L;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const Point a=ring[i], b=ring[(i+1)%ring.size()];
        const long double ax=static_cast<long double>(a.x)-origin.x;
        const long double ay=static_cast<long double>(a.y)-origin.y;
        const long double bx=static_cast<long double>(b.x)-origin.x;
        const long double by=static_cast<long double>(b.y)-origin.y;
        twice += ax*by-ay*bx;
    }
    return static_cast<double>(twice * 0.5L);
}

double scale_of(const Polygon& p) {
    if (p.outer.empty()) return 1.0;
    double minx = p.outer[0].x, maxx = minx, miny = p.outer[0].y, maxy = miny;
    for (const auto& v : p.outer) {
        minx = std::min(minx, v.x); maxx = std::max(maxx, v.x);
        miny = std::min(miny, v.y); maxy = std::max(maxy, v.y);
    }
    const double extent=std::max(maxx-minx,maxy-miny);
    return extent>0.0 ? extent : 1.0;
}

namespace {
// Topology is determined by the sign of a determinant, not by a distance
// tolerance. Filter well-separated double results and evaluate uncertain
// signs as exact rationals of the supplied binary floating-point coordinates.
// This predicate does not make the rest of the numerical solver exact.
int orientation_sign(Point a,Point b,Point c) {
    if ((a.x==b.x&&a.y==b.y) || (a.x==c.x&&a.y==c.y) ||
        (b.x==c.x&&b.y==c.y) || (a.x==b.x&&a.x==c.x) ||
        (a.y==b.y&&a.y==c.y)) return 0;
    const double left=(b.x-a.x)*(c.y-a.y);
    const double right=(b.y-a.y)*(c.x-a.x);
    const double determinant=left-right;
    const double magnitude=std::abs(left)+std::abs(right);
    const double error=8*std::numeric_limits<double>::epsilon()*magnitude;
    if(std::isfinite(magnitude) && magnitude>=std::numeric_limits<double>::min() &&
       std::abs(determinant)>error) return determinant>0 ? 1 : -1;
    using cpp_rational=exact_number::Rational;
    const cpp_rational ax(a.x), ay(a.y), bx(b.x), by(b.y), cx(c.x), cy(c.y);
    const cpp_rational exact=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
    return exact>0 ? 1 : (exact<0 ? -1 : 0);
}

bool near(Point a, Point b, double t) { return norm2(sub(a, b)) <= t * t; }
bool on_segment(Point a, Point b, Point p, double t) {
    if(p.x<std::min(a.x,b.x)-t || p.x>std::max(a.x,b.x)+t ||
       p.y<std::min(a.y,b.y)-t || p.y>std::max(a.y,b.y)+t) return false;
    if(t==0) return orientation_sign(a,b,p)==0;
    const long double dx=static_cast<long double>(b.x)-a.x;
    const long double dy=static_cast<long double>(b.y)-a.y;
    const long double px=static_cast<long double>(p.x)-a.x;
    const long double py=static_cast<long double>(p.y)-a.y;
    const long double length=std::hypot(dx,dy);
    if(length==0) return std::hypot(px,py)<=t;
    // Both sides have units of length squared; there is no unit-sized floor.
    return std::abs(dx*py-dy*px)<=static_cast<long double>(t)*length;
}

bool proper_intersection(Point a, Point b, Point c, Point d) {
    const int a1=orientation_sign(a,b,c),a2=orientation_sign(a,b,d);
    const int b1=orientation_sign(c,d,a),b2=orientation_sign(c,d,b);
    return a1 * a2 < 0 && b1 * b2 < 0;
}

// Inclusive intersection is required for input topology: a non-adjacent
// touch or a collinear overlap is invalid even without a proper crossing.
// Do not expand these bounds by the contact tolerance; arbitrarily thin
// positive gaps between distinct boundaries remain valid.
bool intersection_or_touch(Point a, Point b, Point c, Point d) {
    if (std::max(a.x,b.x) < std::min(c.x,d.x) ||
        std::max(c.x,d.x) < std::min(a.x,b.x) ||
        std::max(a.y,b.y) < std::min(c.y,d.y) ||
        std::max(c.y,d.y) < std::min(a.y,b.y)) return false;
    return proper_intersection(a,b,c,d) ||
        on_segment(a,b,c,0.0) || on_segment(a,b,d,0.0) ||
        on_segment(c,d,a,0.0) || on_segment(c,d,b,0.0);
}

bool ring_contains(const Ring& r, Point p, double t, bool* boundary = nullptr) {
    bool inside = false;
    if (boundary) *boundary = false;
    for (std::size_t i = 0, j = r.size() - 1; i < r.size(); j = i++) {
        const Point a = r[j], b = r[i];
        if (on_segment(a, b, p, t)) {
            if (boundary) *boundary = true;
            return true;
        }
        const bool crosses = (a.y > p.y) != (b.y > p.y);
        if (crosses && orientation_sign(a,b,p)*(b.y>a.y?1:-1)>0)
            inside = !inside;
    }
    return inside;
}

void validate_simple_ring(const Ring& ring) {
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const Point a = ring[i], b = ring[(i+1)%ring.size()];
        for (std::size_t j = i+1; j < ring.size(); ++j) {
            const Point c = ring[j], d = ring[(j+1)%ring.size()];
            if (j == i+1) {
                // Consecutive edges may meet at b==c, but cannot retrace
                // part of one another. Straight intermediate points have
                // already been removed by clean_ring().
                if (on_segment(a,b,d,0.0) || on_segment(c,d,a,0.0))
                    throw std::invalid_argument("polygon ring has overlapping edges");
            } else if (i == 0 && j+1 == ring.size()) {
                // The closing pair meets at a==d.
                if (on_segment(a,b,c,0.0) || on_segment(c,d,b,0.0))
                    throw std::invalid_argument("polygon ring has overlapping edges");
            } else if (intersection_or_touch(a,b,c,d)) {
                throw std::invalid_argument("polygon ring self-intersects or touches");
            }
        }
    }
}

bool boundaries_intersect(const Ring& first, const Ring& second) {
    for (std::size_t i = 0; i < first.size(); ++i)
        for (std::size_t j = 0; j < second.size(); ++j)
            if (intersection_or_touch(first[i], first[(i+1)%first.size()],
                                      second[j], second[(j+1)%second.size()]))
                return true;
    return false;
}

void validate_polygon_topology(const Polygon& polygon) {
    validate_simple_ring(polygon.outer);
    for (const Ring& hole : polygon.holes) {
        validate_simple_ring(hole);
        if (boundaries_intersect(polygon.outer,hole))
            throw std::invalid_argument("hole boundary intersects or touches outer ring");
        // Disjoint simple boundaries cannot change inside/outside along a
        // ring, so one vertex suffices after ruling out every boundary contact.
        if (!ring_contains(polygon.outer,hole.front(),0.0))
            throw std::invalid_argument("hole must lie strictly inside outer ring");
    }
    for (std::size_t i = 0; i < polygon.holes.size(); ++i)
        for (std::size_t j = i+1; j < polygon.holes.size(); ++j) {
            const Ring& first = polygon.holes[i];
            const Ring& second = polygon.holes[j];
            if (boundaries_intersect(first,second))
                throw std::invalid_argument("hole boundaries intersect or touch");
            if (ring_contains(first,second.front(),0.0) ||
                ring_contains(second,first.front(),0.0))
                throw std::invalid_argument("holes must not be nested");
        }
}

void clean_ring(Ring& ring) {
    auto same=[](Point a,Point b){return a.x==b.x&&a.y==b.y;};
    if (ring.size() > 1 && same(ring.front(),ring.back())) ring.pop_back();
    Ring out;
    for (Point p : ring)
        if (out.empty() || !same(out.back(),p)) out.push_back(p);
    if (out.size() > 1 && same(out.front(),out.back())) out.pop_back();
    bool changed = true;
    while (changed && out.size() >= 3) {
        changed = false; Ring next;
        for (std::size_t i = 0; i < out.size(); ++i) {
            const Point a = out[(i + out.size() - 1) % out.size()];
            const Point b = out[i], c = out[(i + 1) % out.size()];
            // Only remove a truly collinear point lying between its neighbors.
            // Near-collinearity and short edges can bound real, narrow notches.
            if (on_segment(a,c,b,0.0)) changed = true;
            else next.push_back(b);
        }
        out.swap(next);
    }
    ring.swap(out);
}

template<class F> void each_edge(const Polygon& p, F&& f) {
    auto visit = [&](const Ring& r) {
        for (std::size_t i = 0; i < r.size(); ++i) f(r[i], r[(i + 1) % r.size()]);
    };
    visit(p.outer); for (const auto& h : p.holes) visit(h);
}
} // namespace

Polygon normalized_polygon(const Polygon& input, bool validate) {
    Polygon p = input;
    for (const auto& v : p.outer)
        if (!std::isfinite(v.x) || !std::isfinite(v.y)) throw std::invalid_argument("coordinates must be finite");
    for(const auto& hole:p.holes) for(const auto& v:hole)
        if(!std::isfinite(v.x)||!std::isfinite(v.y)) throw std::invalid_argument("coordinates must be finite");
    clean_ring(p.outer);
    for (auto& h : p.holes) clean_ring(h);
    if (p.outer.size() < 3 || signed_area(p.outer)==0.0)
        throw std::invalid_argument("outer ring is degenerate");
    if (signed_area(p.outer) < 0) std::reverse(p.outer.begin(), p.outer.end());
    for (auto& h : p.holes) {
        if (h.size() < 3 || signed_area(h)==0.0)
            throw std::invalid_argument("hole ring is degenerate");
        if (signed_area(h) > 0) std::reverse(h.begin(), h.end());
    }
    if (validate) validate_polygon_topology(p);
    return p;
}

bool point_on_boundary(const Polygon& p, Point q, double t) {
    bool result = false;
    each_edge(p, [&](Point a, Point b) { if (on_segment(a, b, q, t)) result = true; });
    return result;
}

bool point_in_polygon(const Polygon& p, Point q, double t, bool boundary_allowed) {
    bool boundary = false;
    if (!ring_contains(p.outer, q, t, &boundary)) return false;
    if (boundary) return boundary_allowed;
    for (const auto& h : p.holes) {
        bool hb = false; const bool in_hole = ring_contains(h, q, t, &hb);
        if (hb) return boundary_allowed;
        if (in_hole) return false;
    }
    return true;
}

bool segment_in_polygon(const Polygon& p, Point a, Point b, double t) {
    if (!point_in_polygon(p, a, t) || !point_in_polygon(p, b, t)) return false;
    bool crosses = false;
    each_edge(p, [&](Point c, Point d) {
        if (proper_intersection(a,b,c,d) && !on_segment(a,b,c,t) &&
            !on_segment(a,b,d,t) && !on_segment(c,d,a,t) && !on_segment(c,d,b,t))
            crosses=true;
    });
    if (crosses) return false;
    // Grazing vertices can delimit an arbitrarily short exterior interval.
    // Partition at every boundary vertex on the segment; fixed samples miss
    // a narrow notch whose two tips are both on the query segment.
    const Point ab=sub(b,a);
    const double length2=norm2(ab);
    if(length2==0.0) return true;
    struct Cut { double fraction; bool exact_boundary; };
    std::vector<Cut> cuts{{0.0,point_on_boundary(p,a,0.0)},
                          {1.0,point_on_boundary(p,b,0.0)}};
    each_edge(p,[&](Point c,Point) {
        if(on_segment(a,b,c,t)) cuts.push_back({
            std::clamp(dot(sub(c,a),ab)/length2,0.0,1.0),orientation_sign(a,b,c)==0});
    });
    std::sort(cuts.begin(),cuts.end(),[](const Cut& first,const Cut& second){
        return first.fraction<second.fraction;
    });
    std::vector<Cut> distinct;
    for(const auto cut:cuts) {
        if(!distinct.empty()&&distinct.back().fraction==cut.fraction)
            distinct.back().exact_boundary=distinct.back().exact_boundary||cut.exact_boundary;
        else distinct.push_back(cut);
    }
    const double roundoff=64*std::numeric_limits<double>::epsilon()*
        std::max({std::abs(a.x),std::abs(a.y),std::abs(b.x),std::abs(b.y),std::sqrt(length2)});
    for(std::size_t i=1;i<distinct.size();++i) {
        // Two actual boundary contacts can bound a genuine exterior interval
        // much narrower than the requested tolerance. Do not fill that gap.
        const double interval_t=distinct[i-1].exact_boundary&&distinct[i].exact_boundary
            ? std::min(t,roundoff) : t;
        const double middle=distinct[i-1].fraction+
                            (distinct[i].fraction-distinct[i-1].fraction)*.5;
        if(!point_in_polygon(p,add(a,mul(ab,middle)),interval_t))
            return false;
    }
    return true;
}

bool is_reflex(const Ring& r, std::size_t i, double) {
    return orientation_sign(r[(i+r.size()-1)%r.size()],r[i],r[(i+1)%r.size()])<0;
}

bool matches(RectangleType type, const ContactSignature& s) {
    auto opp = [](int i) { return (i+2)%4; };
    if (type == RectangleType::A)
        return (s.corner_at_convex_vertex[0] && s.corner_at_convex_vertex[2]) ||
               (s.corner_at_convex_vertex[1] && s.corner_at_convex_vertex[3]);
    if (type == RectangleType::F)
        return std::count(s.corner.begin(), s.corner.end(), true) >= 3;
    for (int e = 0; e < 4; ++e) {
        const int e2 = opp(e), before = (e+3)%4, after = (e+1)%4;
        if (type == RectangleType::D && s.side[e] && s.corner[e] && s.corner[after] &&
            (s.corner[e2] || s.corner[before] || s.side[e2])) return true;
        if (type == RectangleType::E && s.side[e] && s.corner[e2] && s.corner[(e2+1)%4] &&
            (s.side[before] || s.side[after] || s.corner[e] || s.corner[after])) return true;
        for (int c = 0; c < 4; ++c) {
            const int left = (c+3)%4, right = c, oc = opp(c);
            if (type == RectangleType::B && s.side[left] && s.side[right] &&
                ((s.side[opp(left)] && s.side[opp(right)]) || s.corner[oc])) return true;
            if (type == RectangleType::C && s.corner[c] && s.corner[oc] &&
                (s.side[left] || s.side[right])) return true;
        }
        if (type == RectangleType::E && s.side[e] && s.corner[e2] &&
            s.corner[(e2+1)%4]) return true;
    }
    return false;
}

} // namespace projectmir::detail
