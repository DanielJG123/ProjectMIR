#pragma once

// Exact algebra for a paper-derived determining set. Discovery belongs to
// maintained_cde.hpp and paper_f.hpp; no contact-basis enumeration lives here.
#include "exact_b2_optimization.hpp"
#include "internal.hpp"

namespace projectmir::detail::events {
enum class PaperSubtype { C1,C2,C3,D1,D2,E1,E2,E3,F1,F2 };
struct PaperContact {
    // BL,BR,TR,TL = 0..3; bottom,right,top,left sides = 4..7.
    unsigned feature{};
    std::size_t ring{},index{};
    friend bool operator<(const PaperContact& a,const PaperContact& b) {
        return std::tie(a.feature,a.ring,a.index)<std::tie(b.feature,b.ring,b.index);
    }
    friend bool operator==(const PaperContact& a,const PaperContact& b) {
        return a.feature==b.feature && a.ring==b.ring && a.index==b.index;
    }
};
using PaperContacts=std::vector<PaperContact>;
struct PaperFamily {
    PaperSubtype subtype{};
    PaperContacts contacts;
};
inline PaperContact corner(unsigned role,paper::EdgeRef e) {return {role,e.ring,e.edge};}
inline PaperContact side(unsigned role,paper::VertexRef v) {return {4+role,v.ring,v.vertex};}
inline PaperContacts contact_key(PaperContacts c) {std::sort(c.begin(),c.end());return c;}
struct PaperCandidate {
    PaperFamily family;
    AlgebraicRectangle rectangle;
    bool stationary{},boundary{},endpoint_branch{};
    PaperContacts additional_contacts;
};

// Classification follows REALIZED contacts, so an E3-owned BC can also be
// returned by a D/F output filter. Corner-touching vertices are not counted
// as strict side contacts. Generation must retain E3 for those requested types.
inline TypeMask paper_candidate_types(const Polygon& polygon,const PaperCandidate& candidate) {
    ContactSignature signature;
    const auto& r=candidate.rectangle;
    auto contacts=candidate.family.contacts;
    contacts.insert(contacts.end(),candidate.additional_contacts.begin(),candidate.additional_contacts.end());
    for (const auto c:contacts) {
        if (c.feature<4) {signature.corner[c.feature]=true;continue;}
        const auto& ring=interior_detail::ring(polygon,c.ring);const auto i=c.index,n=ring.size();
        const auto a=event_geometry::exact(ring[(i+n-1)%n]),b=event_geometry::exact(ring[i]),d=event_geometry::exact(ring[(i+1)%n]);
        if (event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(d,b))>=0) continue;
        const auto p=algebraic_local_point(ring[i],r.angle);
        const bool strict=c.feature==4 || c.feature==6 ? r.left<p.x && p.x<r.right : r.bottom<p.y && p.y<r.top;
        if (strict) signature.side[c.feature-4]=true;
    }
    TypeMask types{};
    for (unsigned i=1;i<6;++i) types[i]=matches(static_cast<RectangleType>(i),signature);
    return types;
}

namespace paper_family_detail {
template<class Number> using Row=std::array<Number,5>;
template<class Number> struct Solution {
    unsigned rank{};
    bool consistent{true};
    std::array<Number,4> point{},direction{};
    std::vector<Number> residuals;
    std::vector<Number> rank_certificates;
};
template<class Number>
Solution<Number> solve(std::vector<Row<Number>> rows) {
    Solution<Number> out;
    std::array<unsigned,4> pivots{};
    for (unsigned col=0;col<4 && out.rank<rows.size();++col) {
        unsigned pivot=out.rank;
        while (pivot<rows.size() && rows[pivot][col]==0) ++pivot;
        if (pivot==rows.size()) continue;
        std::swap(rows[pivot],rows[out.rank]);
        const auto divisor=rows[out.rank][col];
        out.rank_certificates.push_back(divisor);
        for (auto& value:rows[out.rank]) value=value/divisor;
        for (unsigned r=0;r<rows.size();++r) if (r!=out.rank) {
            const auto factor=rows[r][col];
            for (unsigned j=0;j<5;++j) rows[r][j]=rows[r][j]-factor*rows[out.rank][j];
        }
        pivots[out.rank++]=col;
    }
    for (unsigned r=out.rank;r<rows.size();++r) if (rows[r][4]!=0) {
        out.consistent=false;out.residuals.push_back(rows[r][4]);
    }
    for (unsigned r=0;r<out.rank;++r) out.point[pivots[r]]=rows[r][4];
    if (out.rank==3) {
        unsigned free=0;
        while (std::find(pivots.begin(),pivots.begin()+3,free)!=pivots.begin()+3) ++free;
        out.direction[free]=1;
        for (unsigned r=0;r<3;++r) out.direction[pivots[r]]=-rows[r][free];
    }
    return out;
}
inline Row<EventGerm> row(const Polygon& polygon,PaperContact c,unsigned quadrant) {
    const auto angle=EventAngle::cut(0,quadrant);
    Row<EventGerm> row{};
    if (c.feature>=4) {
        const auto p=ray_shift_detail::local_point(interior_detail::vertex(polygon,{c.ring,c.index}),angle);
        const unsigned coordinate=std::array<unsigned,4>{2,1,3,0}.at(c.feature-4);
        row[coordinate]=1; row[4]=coordinate<2 ? p.x : p.y;
    } else {
        const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
        const auto a=ray_shift_detail::local_point(edge.first,angle),b=ray_shift_detail::local_point(edge.second,angle);
        row[c.feature==0 || c.feature==3 ? 0 : 1]=a.y-b.y;
        row[c.feature<2 ? 2 : 3]=b.x-a.x;
        row[4]=(a.y-b.y)*a.x+(b.x-a.x)*a.y;
    }
    return row;
}
inline QuadraticValue value(const EventGerm& f,const AlgebraicRoot& root) {
    return b2_detail::evaluate(f.numerator(),root)/b2_detail::evaluate(f.denominator(),root);
}
// At a fixed orientation the feasible rectangles form a union of cells in
// (L,R,B,T). Their boundary hyperplanes are exactly a polygon vertex on a
// rectangle side or a rectangle corner on a polygon supporting edge. Finite
// edge endpoints and a prescribed side contact reaching a corner are included
// in these incidences. Positivity boundaries have zero area and cannot own a
// positive maximum. Only exceptional affine families use this closure; the
// ordinary C/D/E/F generators still supply their own determining sets.
inline std::vector<Row<EventGerm>> incidence_rows(const Polygon& polygon,unsigned quadrant) {
    std::vector<Row<EventGerm>> result;
    auto append=[&](const Ring& ring,std::size_t id) {
        for (std::size_t i=0;i<ring.size();++i) for (unsigned feature=0;feature<8;++feature)
            result.push_back(row(polygon,{feature,id,i},quadrant));
    };
    append(polygon.outer,0);
    for (std::size_t i=0;i<polygon.holes.size();++i) append(polygon.holes[i],i+1);
    return result;
}
inline bool realizes(const Polygon& polygon,const PaperContacts& contacts,const AlgebraicRectangle& r) {
    const std::array<AlgebraicPoint,4> corners{{{r.left,r.bottom},{r.right,r.bottom},
                                              {r.right,r.top},{r.left,r.top}}};
    for (const auto c:contacts) {
        if (c.feature<4) {
            const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
            const auto a=algebraic_local_point(edge.first,r.angle),b=algebraic_local_point(edge.second,r.angle);
            const auto& p=corners[c.feature];
            // Range comparisons first: they reject most candidates and cost
            // less than the collinearity products.
            if (p.x<std::min(a.x,b.x) || p.x>std::max(a.x,b.x) || p.y<std::min(a.y,b.y) ||
                p.y>std::max(a.y,b.y) || (p.x-a.x)*(b.y-a.y)!=(p.y-a.y)*(b.x-a.x)) return false;
        } else {
            const auto p=algebraic_local_point(interior_detail::vertex(polygon,{c.ring,c.index}),r.angle);
            if (p.x<r.left || r.right<p.x || p.y<r.bottom || r.top<p.y) return false;
            if (c.feature==4 && p.y!=r.bottom) return false;
            if (c.feature==5 && p.x!=r.right) return false;
            if (c.feature==6 && p.y!=r.top) return false;
            if (c.feature==7 && p.x!=r.left) return false;
        }
    }
    return true;
}
inline PaperContacts additional_contacts(const Polygon& polygon,const PaperContacts& base,const AlgebraicRectangle& r) {
    PaperContacts extra;
    auto scan=[&](const Ring& ring,std::size_t id) {
        for (std::size_t i=0;i<ring.size();++i) for (unsigned f=0;f<8;++f) {
            const PaperContact c{f,id,i};
            if (std::find(base.begin(),base.end(),c)==base.end() && realizes(polygon,{c},r)) extra.push_back(c);
        }
    };
    scan(polygon.outer,0); for (std::size_t i=0;i<polygon.holes.size();++i) scan(polygon.holes[i],i+1);
    return extra;
}
// Necessary local condition for a contained positive rectangle realizing a
// corner contact on closed edge e at this orientation. Let K be the corner's
// closed quarter cone. If the corner is interior to e, or at a convex endpoint
// (whose domain cone lies in e's halfplane), K lies in the closed inner
// halfplane of e. If it is at a reflex endpoint v, K must miss the open
// exterior wedge at v. The contact passes when one of these can hold.
inline bool corner_contact_admits(const Polygon& polygon,PaperContact c,const EventAngle& angle) {
    const auto& ring=interior_detail::ring(polygon,c.ring);const auto n=ring.size(),i=c.index;
    // The local frame is a rotation and positive scaling, so the inner (left)
    // normal of local edge direction (dx,dy) is (-dy,dx). Its dot products
    // with K's generators (sx,0) and (0,sy):
    const QuadraticValue sx=c.feature==0 || c.feature==3 ? 1 : -1,sy=c.feature<2 ? 1 : -1;
    auto normal_dots=[&](std::size_t edge) {
        const auto a=algebraic_local_point(ring[edge],angle),b=algebraic_local_point(ring[(edge+1)%n],angle);
        return std::pair<QuadraticValue,QuadraticValue>{-(b.y-a.y)*sx,(b.x-a.x)*sy};
    };
    const auto own=normal_dots(i);
    if (!(own.first<0) && !(own.second<0)) return true; // halfplane condition holds
    auto reflex=[&](std::size_t v) {
        const auto a=event_geometry::exact(ring[(v+n-1)%n]),b=event_geometry::exact(ring[v]),d=event_geometry::exact(ring[(v+1)%n]);
        return event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(d,b))<0;
    };
    // K meets the open wedge {f<0, g<0} iff max(f,g)<0 somewhere on the
    // generator segment lambda in [0,1]; that convex maximum is least at an
    // end or where f=g.
    auto misses_wedge=[&](std::size_t incoming,std::size_t outgoing) {
        const auto f=normal_dots(incoming),g=normal_dots(outgoing);
        auto meets=[&](const QuadraticValue& fx,const QuadraticValue& gx) {return fx<0 && gx<0;};
        if (meets(f.first,g.first) || meets(f.second,g.second)) return false;
        const auto denominator=(f.first-g.first)-(f.second-g.second);
        if (denominator==0) return true;
        const auto lambda=-(f.second-g.second)/denominator;
        if (lambda<=0 || 1<=lambda) return true;
        const auto value=lambda*f.first+(1-lambda)*f.second;
        return !(value<0);
    };
    return (reflex(i) && misses_wedge((i+n-1)%n,i)) || (reflex((i+1)%n) && misses_wedge(i,(i+1)%n));
}
inline bool corner_supports_admit(const Polygon& polygon,const PaperContacts& contacts,const EventAngle& angle) {
    for (const auto c:contacts) if (c.feature<4 && !corner_contact_admits(polygon,c,angle)) return false;
    return true;
}
// Closed chart-t cells of one quadrant, sorted and disjoint, whose union
// contains every orientation that corner_supports_admit accepts (empty: none). In a quadrant each sign tested
// by corner_contact_admits is that of a function linear in t, except the
// value at lambda*, whose numerator f1*g2-f2*g1 = det(normals)*det(generators)
// is rotation invariant. So admission is constant between the roots of those
// linear functions: one exact rational sample per cell decides each cell.
inline std::vector<b2_detail::ChartWindow> support_cells(const Polygon& polygon,
    const PaperContacts& contacts,unsigned quadrant) {
    using Window=b2_detail::ChartWindow;
    std::vector<Window> cells{Window{}};
    for (const auto c:contacts) {
        if (c.feature>=4) continue;
        const auto& ring=interior_detail::ring(polygon,c.ring);const auto n=ring.size(),i=c.index;
        const int sx=c.feature==0 || c.feature==3 ? 1 : -1,sy=c.feature<2 ? 1 : -1;
        // Local edge vector (u+t*v, v-t*u) from quarter coordinates (u,v);
        // its normal dots are sx*(t*u-v) and sy*(u+t*v): (constant, slope).
        using Linear=std::pair<ExactRational,ExactRational>;
        auto dots=[&](std::size_t edge) {
            const auto d=quarter_coordinates(event_geometry::difference(event_geometry::exact(ring[(edge+1)%n]),
                                                                        event_geometry::exact(ring[edge])),quadrant);
            return std::pair<Linear,Linear>{{-sx*d.y,sx*d.x},{sy*d.x,sy*d.y}};
        };
        auto minus=[](const Linear& a,const Linear& b) {return Linear{a.first-b.first,a.second-b.second};};
        std::vector<Linear> tests;
        const auto previous=dots((i+n-1)%n),own=dots(i),next=dots((i+1)%n);
        for (const auto& d:{previous,own,next}) {tests.push_back(d.first);tests.push_back(d.second);}
        // lambda=-(f2-g2)/D with D=(f1-g1)-(f2-g2): its comparisons with 0
        // and 1 are decided by the signs of f2-g2, f1-g1 and D.
        for (const auto& [f,g]:{std::pair{previous,own},std::pair{own,next}}) {
            tests.push_back(minus(f.first,g.first));
            tests.push_back(minus(f.second,g.second));
            tests.push_back(minus(minus(f.first,g.first),minus(f.second,g.second)));
        }
        std::vector<ExactRational> breaks{0};
        for (const auto& [constant,slope]:tests)
            if (slope!=0 && -constant/slope>0) breaks.push_back(-constant/slope);
        std::sort(breaks.begin(),breaks.end());
        breaks.erase(std::unique(breaks.begin(),breaks.end()),breaks.end());
        // Pieces: each break point, then the open cell after it.
        auto admits=[&](const ExactRational& t) {
            return corner_contact_admits(polygon,c,EventAngle::at(0,quadrant,AlgebraicRoot::rational(t)));
        };
        // Admitted pieces, merged into closed cells (an admitted open cell
        // contributes its closure, a superset).
        std::vector<Window> admitted;
        auto extend=[&](const ExactRational& lo,const std::optional<ExactRational>& hi) {
            if (!admitted.empty() && admitted.back().hi && *admitted.back().hi>=lo) {admitted.back().hi=hi;return;}
            admitted.push_back({lo,hi});
        };
        for (std::size_t k=0;k<breaks.size();++k) {
            const bool last=k+1==breaks.size();
            const ExactRational sample=last ? ExactRational(breaks[k]+1) : ExactRational((breaks[k]+breaks[k+1])/2);
            if (admits(breaks[k])) extend(breaks[k],breaks[k]);
            if (admits(sample)) extend(breaks[k],last ? std::optional<ExactRational>() : std::optional<ExactRational>(breaks[k+1]));
        }
        std::vector<Window> both;
        for (const auto& a:cells) for (const auto& b:admitted) {
            Window w{std::max(a.lo,b.lo),{}};
            if (a.hi && b.hi) w.hi=std::min(*a.hi,*b.hi); else if (a.hi) w.hi=a.hi; else w.hi=b.hi;
            if (!w.hi || w.lo<=*w.hi) both.push_back(std::move(w));
        }
        std::sort(both.begin(),both.end(),[](const Window& a,const Window& b){return a.lo<b.lo;});
        cells=std::move(both);
        if (cells.empty()) return cells;
    }
    return cells;
}
// The closed hull of support_cells (empty: no admissible orientation).
inline std::optional<b2_detail::ChartWindow> support_window(const std::vector<b2_detail::ChartWindow>& cells) {
    if (cells.empty()) return std::nullopt;
    b2_detail::ChartWindow hull{cells.front().lo,cells.front().hi};
    for (const auto& cell:cells) {
        hull.lo=std::min(hull.lo,cell.lo);
        if (!cell.hi) hull.hi.reset(); else if (hull.hi) hull.hi=std::max(*hull.hi,*cell.hi);
    }
    return hull;
}
// Branch and bound for a whole family branch. Every candidate of a regular
// branch is the curve z(t) at an admissible orientation, i.e. inside the
// support window, with area A(t)=(R-L)(T-B)/(1+t^2). Outward-rounded interval
// arithmetic on pieces of the window proves, for each piece, either
//   - no contained rectangle realizing the contacts: a support coordinate lies
//     certainly outside the polygon's extent in the rotated frame (near a pole
//     of z this is shown by |N| > M*|D|, without dividing), a contact corner
//     lies certainly outside its finite edge's extent, or a side-contact vertex
//     lies certainly beyond an end of its side; or
//   - an area strictly below a rectangle already proven contained.
// If every piece is settled, no candidate of the branch can be the answer.
// Undecided pieces are bisected a bounded number of times; failure to settle
// one leaves the branch to the exact evaluation. Singular orientations are
// evaluated separately and are not covered by this test.
inline bool family_branch_below_incumbent(const Polygon& polygon,const PaperContacts& contacts,
                                          const std::array<EventGerm,4>& z,unsigned quadrant,
                                          const std::vector<b2_detail::ChartWindow>& cells) {
    using containment_filter::Interval;
    auto* incumbent=active_area_incumbent();
    if (!incumbent) return false;
    const auto floor=incumbent->lower_bound();
    if (!floor) return false;
    auto coefficients=[](const polynomial_detail::Polynomial& p) {
        std::vector<Interval> out;
        for (const auto& c:p) {
            const auto bounds=exact_number::outward(c);
            out.push_back({bounds.first,bounds.second});
        }
        return out;
    };
    // Overflow can yield inf-inf or 0*inf; NaN must never settle a piece.
    auto valid=[](Interval v) {return !std::isnan(v.lo) && !std::isnan(v.hi);};
    auto horner=[](const std::vector<Interval>& p,Interval x) {
        Interval out{0,0};
        for (auto it=p.rbegin();it!=p.rend();++it) out=out*x+*it;
        return out;
    };
    auto magnitude=[](Interval v) {return std::max(std::abs(v.lo),std::abs(v.hi));};
    auto magnitude_floor=[](Interval v) {return v.lo>0 ? v.lo : v.hi<0 ? -v.hi : 0.0;};
    std::array<std::vector<Interval>,4> zn,zd;
    for (unsigned j=0;j<4;++j) {zn[j]=coefficients(z[j].numerator());zd[j]=coefficients(z[j].denominator());}
    const auto t=EventGerm::variable(EventAngle::cut(0,quadrant));
    const auto area=(z[1]-z[0])*(z[3]-z[2])/(1+t*t);
    const auto an=coefficients(area.numerator()),ad=coefficients(area.denominator());
    std::vector<std::pair<Interval,Interval>> vertices; // quarter coordinates (u,v)
    for (const auto& ring:std::vector<const Ring*>{&polygon.outer})
        for (const auto p:*ring) {
            // Quarter rotations of a double are exact doubles.
            const auto q=quarter_coordinates(event_geometry::exact(p),quadrant);
            const double u=q.x.convert_to<double>(),v=q.y.convert_to<double>();
            vertices.push_back({{u,u},{v,v}});
        }
    auto local=[&](Point p,Interval x) {
        const auto q=quarter_coordinates(event_geometry::exact(p),quadrant);
        const double u=q.x.convert_to<double>(),v=q.y.convert_to<double>();
        const Interval iu{u,u},iv{v,v};
        return std::pair<Interval,Interval>{iu+x*iv,iv-x*iu};
    };
    auto settled=[&](double a,double b) {
        const Interval x{a,b};
        std::array<std::optional<Interval>,4> support; // z_j where its denominator is nonzero
        for (unsigned j=0;j<4;++j) {
            const Interval d=horner(zd[j],x);
            if (valid(d) && (d.lo>0 || d.hi<0)) {
                const Interval q{1/d.hi,1/d.lo};
                const Interval value=horner(zn[j],x)*Interval{Interval::down(q.lo),Interval::up(q.hi)};
                if (valid(value)) support[j]=value;
            }
        }
        for (const auto c:contacts) {
            if (c.feature<4) {
                const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
                const auto [ax,ay]=local(edge.first,x);
                const auto [bx,by]=local(edge.second,x);
                if (!valid(ax) || !valid(ay) || !valid(bx) || !valid(by)) continue;
                const auto& zx=support[c.feature==0 || c.feature==3 ? 0 : 1];
                const auto& zy=support[c.feature<2 ? 2 : 3];
                if (zx && (zx->hi<std::min(ax.lo,bx.lo) || zx->lo>std::max(ax.hi,bx.hi))) return true;
                if (zy && (zy->hi<std::min(ay.lo,by.lo) || zy->lo>std::max(ay.hi,by.hi))) return true;
            } else {
                const auto [px,py]=local(interior_detail::vertex(polygon,{c.ring,c.index}),x);
                if (!valid(px) || !valid(py)) continue;
                const bool horizontal=c.feature==4 || c.feature==6;
                const Interval coordinate=horizontal ? px : py;
                const auto& low=support[horizontal ? 0 : 2];
                const auto& high=support[horizontal ? 1 : 3];
                if ((low && coordinate.hi<low->lo) || (high && coordinate.lo>high->hi)) return true;
            }
        }
        // Polygon extent in local coordinates over this piece.
        Interval xs{std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()},ys=xs;
        for (const auto& [u,v]:vertices) {
            const Interval lx=u+x*v,ly=v-x*u;
            if (!valid(lx) || !valid(ly)) return false;
            xs={std::min(xs.lo,lx.lo),std::max(xs.hi,lx.hi)};
            ys={std::min(ys.lo,ly.lo),std::max(ys.hi,ly.hi)};
        }
        const double mx=std::max(std::abs(xs.lo),std::abs(xs.hi)),my=std::max(std::abs(ys.lo),std::abs(ys.hi));
        for (unsigned j=0;j<4;++j) {
            const Interval n=horner(zn[j],x),d=horner(zd[j],x);
            const Interval& extent=j<2 ? xs : ys;
            if (!valid(n) || !valid(d)) continue;
            if (d.lo>0 || d.hi<0) {
                Interval q{1/d.hi,1/d.lo};
                const Interval value=n*Interval{Interval::down(q.lo),Interval::up(q.hi)};
                if (valid(value) && (value.hi<extent.lo || value.lo>extent.hi)) return true; // no contained rectangle
            } else if (magnitude_floor(n)>(j<2 ? mx : my)*magnitude(d)*(1+1e-12)) return true;
        }
        const Interval n=horner(an,x),d=horner(ad,x);
        if (!valid(n) || !valid(d) || !(d.lo>0 || d.hi<0)) return false;
        Interval q{1/d.hi,1/d.lo};
        const Interval value=n*Interval{Interval::down(q.lo),Interval::up(q.hi)};
        return valid(value) && std::isfinite(value.hi) && value.hi<*floor;
    };
    std::function<bool(double,double,unsigned)> below=[&](double a,double b,unsigned depth) {
        if (settled(a,b)) return true;
        if (depth==8) return false;
        const double middle=a+(b-a)/2;
        if (!(a<middle && middle<b)) return false;
        return below(a,middle,depth+1) && below(middle,b,depth+1);
    };
    // Every admissible cell must be settled.
    for (const auto& window:cells) {
        const double lo=exact_number::outward(window.lo).first;
        if (!std::isfinite(lo)) return false;
        if (window.hi) {
            const double hi=exact_number::outward(*window.hi).second;
            if (!std::isfinite(hi) || !below(std::max(lo,0.0),hi,0)) return false;
            continue;
        }
        // Unbounded cell: settle a growing finite prefix, then its tail as one
        // piece (interval arithmetic settles it only when a coordinate certainly
        // leaves the admissible extent).
        bool tail=false;
        for (double end=std::max(lo,1.0)*2;end<1e300 && !tail;end*=1024) {
            if (!below(std::max(lo,0.0),end,0)) return false;
            tail=settled(end,std::numeric_limits<double>::max());
        }
        if (!tail) return false;
    }
    return true;
}
// Bound at one fixed orientation. A candidate of paper_family_at_event is
// contained, so each coordinate lies within the polygon's extent in the local
// frame, and realizes the contacts, so a contact corner lies within its edge's
// extent and a side-contact vertex fixes that side. The box of these bounds
// therefore contains every candidate. Outward-rounded interval arithmetic
// widens the box, never narrows it. When it has no positive width or height,
// or an area certainly below the incumbent, candidate_contained would accept
// no candidate at this orientation, so pruning here changes no output.
inline bool fixed_angle_below_incumbent(const Polygon& polygon,const PaperContacts& contacts,
                                        const EventAngle& angle) {
    using containment_filter::Interval;
    auto* incumbent=active_area_incumbent();
    if (!incumbent) return false;
    const auto floor=incumbent->lower_bound();
    if (!floor) return false;
    const auto t=containment_filter::of(QuadraticValue::generator(angle.coordinate()));
    if (!std::isfinite(t.lo) || !std::isfinite(t.hi)) return false;
    auto local=[&](Point p) {
        // Quarter rotations of a double are exact doubles.
        const auto q=quarter_coordinates(event_geometry::exact(p),angle.quadrant());
        const Interval u=containment_filter::point(q.x.convert_to<double>()),v=containment_filter::point(q.y.convert_to<double>());
        return std::pair<Interval,Interval>{u+t*v,v-t*u};
    };
    constexpr double infinity=std::numeric_limits<double>::infinity();
    // Certain lower bounds of L,B (largest kept) and upper bounds of R,T (smallest kept).
    std::array<double,4> bound{infinity,-infinity,infinity,-infinity};
    for (const auto p:polygon.outer) {
        const auto [x,y]=local(p);
        bound[0]=std::min(bound[0],x.lo);bound[1]=std::max(bound[1],x.hi);
        bound[2]=std::min(bound[2],y.lo);bound[3]=std::max(bound[3],y.hi);
    }
    auto tighten=[&](unsigned j,double v) {bound[j]=j%2==0 ? std::max(bound[j],v) : std::min(bound[j],v);};
    for (const auto c:contacts) {
        if (c.feature<4) {
            const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
            const auto [ax,ay]=local(edge.first);
            const auto [bx,by]=local(edge.second);
            const unsigned jx=c.feature==0 || c.feature==3 ? 0 : 1,jy=c.feature<2 ? 2 : 3;
            tighten(jx,jx==0 ? std::min(ax.lo,bx.lo) : std::max(ax.hi,bx.hi));
            tighten(jy,jy==2 ? std::min(ay.lo,by.lo) : std::max(ay.hi,by.hi));
        } else {
            const auto [px,py]=local(interior_detail::vertex(polygon,{c.ring,c.index}));
            const unsigned j=std::array<unsigned,4>{2,1,3,0}.at(c.feature-4);
            const Interval& coordinate=j<2 ? px : py;
            tighten(j,j%2==0 ? coordinate.lo : coordinate.hi);
        }
    }
    for (const double b:bound) if (std::isnan(b) || !std::isfinite(b)) return false;
    if (bound[1]<=bound[0] || bound[3]<=bound[2]) {++incumbent->pruned;return true;}
    const Interval width=Interval{bound[1],bound[1]}-Interval{bound[0],bound[0]};
    const Interval height=Interval{bound[3],bound[3]}-Interval{bound[2],bound[2]};
    const Interval scale=Interval{1,1}+t*t;
    if (!(scale.lo>0)) return false;
    const double area=Interval::up((width*height).hi/scale.lo);
    if (!(std::isfinite(area) && area<*floor)) return false;
    ++incumbent->pruned;
    return true;
}
// Bound for a whole family, at every orientation. Any three corners P,Q,S of
// a rectangle span half of it, so its area is |cross(Q-P,S-P)|. Every
// candidate realizes its corner contacts, so P,Q,S lie on their closed edges.
// cross(Q-P,S-P) is affine in the position of each point along its edge, so
// its absolute value is largest at edge endpoints: the maximum over the eight
// endpoint choices bounds every candidate's area. Below the incumbent,
// candidate_contained would reject every candidate of the family.
inline bool corner_triangle_below_incumbent(const Polygon& polygon,const PaperContacts& contacts) {
    auto* incumbent=active_area_incumbent();
    if (!incumbent || !incumbent->best()) return false;
    std::vector<std::array<event_geometry::ExactPoint,2>> edges;
    for (const auto c:contacts) if (c.feature<4) {
        const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
        edges.push_back({event_geometry::exact(edge.first),event_geometry::exact(edge.second)});
    }
    std::optional<ExactRational> best;
    for (std::size_t i=0;i<edges.size();++i) for (std::size_t j=i+1;j<edges.size();++j)
        for (std::size_t k=j+1;k<edges.size();++k) {
            ExactRational bound=0;
            for (const auto& p:edges[i]) for (const auto& q:edges[j]) for (const auto& s:edges[k]) {
                const ExactRational cross=(q.x-p.x)*(s.y-p.y)-(q.y-p.y)*(s.x-p.x);
                bound=std::max(bound,cross<0 ? ExactRational(-cross) : cross);
            }
            if (!best || bound<*best) best=bound;
        }
    return best && area_below_incumbent(QuadraticValue(*best));
}
} // namespace paper_family_detail

inline std::vector<PaperCandidate> paper_family_at_event(const Polygon& polygon,const PaperFamily& family,
                                                        const EventAngle& angle) {
    using namespace paper_family_detail;
    std::vector<PaperCandidate> out;
    if (!corner_supports_admit(polygon,family.contacts,angle) ||
        fixed_angle_below_incumbent(polygon,family.contacts,angle)) return out;
    std::vector<Row<QuadraticValue>> rows,bounds,incidences;
    std::set<std::pair<unsigned,QuadraticValue>> unique_bounds;
    for (const auto c:family.contacts) {
        const auto symbolic=row(polygon,c,angle.quadrant());Row<QuadraticValue> r{};
        for (unsigned i=0;i<5;++i) r[i]=value(symbolic[i],angle.coordinate());
        rows.push_back(r);
        if (c.feature<4) {
            const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
            for (const auto endpoint:{edge.first,edge.second}) {
                const auto p=algebraic_local_point(endpoint,angle);
                unique_bounds.emplace(c.feature==0 || c.feature==3 ? 0 : 1,p.x);
                unique_bounds.emplace(c.feature<2 ? 2 : 3,p.y);
            }
        }
    }
    for (const auto& item:unique_bounds) {Row<QuadraticValue> r{};r[item.first]=1;r[4]=item.second;bounds.push_back(r);}
    auto boundary_rows=[&]() -> const std::vector<Row<QuadraticValue>>& {
        if (incidences.empty()) for (const auto& symbolic:incidence_rows(polygon,angle.quadrant())) {
            Row<QuadraticValue> r{};
            for (unsigned i=0;i<5;++i) r[i]=value(symbolic[i],angle.coordinate());
            incidences.push_back(std::move(r));
        }
        return incidences;
    };
    std::set<std::array<QuadraticValue,4>> seen;
    // A node is its base rows plus a SET of added restriction rows, keyed by
    // (list, index). Its solution set, maxima and children do not depend on
    // the order in which the rows were added, so each set is expanded once
    // rather than once per permutation.
    using Added=std::vector<std::pair<bool,std::size_t>>;
    std::set<Added> expanded;
    std::function<void(const std::vector<Row<QuadraticValue>>&,const Solution<QuadraticValue>&,bool,const Added&)> visit;
    visit=[&](const auto& equations,const auto& solution,bool endpoint_branch,const Added& added) {
        if (!solution.consistent) return;
        if (!expanded.insert(added).second) return;
        auto z=solution.point;
        bool maximum=solution.rank==4,feasible_maximum=false;
        if (solution.rank==3) {
            const auto& q=solution.direction;
            const auto dw=q[1]-q[0],dh=q[3]-q[2];
            if ((dw==0 && z[1]<=z[0]) || (dh==0 && z[3]<=z[2])) return;
            if (dw*dh<0) {
                const auto s=-((z[1]-z[0])*dh+(z[3]-z[2])*dw)/(2*dw*dh);
                for (unsigned j=0;j<4;++j) z[j]=z[j]+s*q[j];
                // The positive-width/height interval, when nonempty, contains
                // this concave maximum. Otherwise this line has no rectangle.
                if (!(z[0]<z[1] && z[2]<z[3])) return;
                maximum=true;
            }
        }
        if (maximum && z[0]<z[1] && z[2]<z[3]) {
            const AlgebraicRectangle r{angle,z[0],z[1],z[2],z[3]};
            // A concave rank-3 line peaks at z: every restriction below this
            // node lies on the line, so none can beat an incumbent above it.
            if (solution.rank==3 && area_below_incumbent(r.area())) return;
            feasible_maximum=realizes(polygon,family.contacts,r) && candidate_contained(polygon,r);
            if (feasible_maximum && seen.insert(z).second)
                out.push_back({family,r,false,true,endpoint_branch,additional_contacts(polygon,family.contacts,r)});
        }
        if (solution.rank==4) return;
        // With rank <= 2 an interior positive maximum has an area-preserving
        // translation direction: otherwise the free width/height image is
        // two-dimensional and both can increase. Move in that kernel to the
        // first incidence boundary. A linear/flat rank-3 objective likewise
        // reaches a boundary. A rejected concave optimum is clipped by one.
        // Thus incidence recursion closes every exceptional affine branch;
        // every recursive step strictly raises rank and there are at most 4.
        const auto& restrictions=feasible_maximum ? bounds : boundary_rows();
        for (std::size_t i=0;i<restrictions.size();++i) {
            auto key=added;key.emplace_back(!feasible_maximum,i);std::sort(key.begin(),key.end());
            if (expanded.count(key)) continue;
            auto restricted=equations;restricted.push_back(restrictions[i]);
            const auto next=solve(restricted);
            // A set that is inconsistent or adds no rank is never useful, in
            // any order: remember it so that other orders skip its solve.
            if (next.consistent && next.rank>solution.rank) visit(restricted,next,true,key);
            else expanded.insert(std::move(key));
        }
    };
    visit(rows,solve(rows),false,{});
    return out;
}

namespace paper_family_detail {
// Journal Figure 2 extra contacts per C/D/E subtype, in the frame the
// maintained generators use (reflex source on the top side), read from the
// inventory in docs/candidate-coverage.md. Corners BL,BR,TR,TL = 0..3;
// sides B,R,T,L = 4..7. F has its own reduced scan (Lemma 19).
inline IncidenceMask figure2_mask(PaperSubtype subtype) {
    constexpr auto B=incidence_bit(4),R=incidence_bit(5),T=incidence_bit(6),L=incidence_bit(7);
    constexpr auto BL=incidence_bit(0),TR=incidence_bit(2),TL=incidence_bit(3);
    switch (subtype) {
    case PaperSubtype::C1: return figure2_incidences(T);            // C1-1
    case PaperSubtype::C2: return figure2_incidences(T|TL);         // C2-1, C2-2
    case PaperSubtype::C3: return figure2_incidences(B);            // C3-1
    case PaperSubtype::D1: return figure2_incidences(T);            // D1-1
    case PaperSubtype::D2: return figure2_incidences(T|B|BL);       // D2-1..3
    case PaperSubtype::E1: return figure2_incidences(T);            // E1-1
    case PaperSubtype::E2: return figure2_incidences(T|L|TL|TR|R);  // E2-1..5
    case PaperSubtype::E3: return figure2_incidences(T|R|TR);       // E3-1..3
    default: return all_incidences;
    }
}
} // namespace paper_family_detail

// Compute the rational MC curve and finite-corner endpoint branches. Endpoint
// branches use one coordinate of that corner; its original edge equation fixes
// the other. They are candidates even where another branch dominates.
inline std::vector<PaperCandidate> certify_paper_family(const Polygon& polygon,const PaperFamily& family,
    const EventAngle& begin,const EventAngle& end,bool full_boundary_scan=true) {
    using namespace paper_family_detail;
    if (end<begin || begin.shifted_quarters(4)<end) throw std::invalid_argument("invalid paper family interval");
    if (begin==end) return paper_family_at_event(polygon,family,begin);
    if (corner_triangle_below_incumbent(polygon,family.contacts)) return {};
    // Test mode: a C/D/E family scans only its Figure 2 incidences plus the
    // finite-edge endpoint BCs, as F already does (see figure2_mask).
    const bool figure2=full_boundary_scan && paper_breaking_configurations() &&
        family.subtype!=PaperSubtype::F1 && family.subtype!=PaperSubtype::F2;
    const IncidenceMask figure2_features=figure2 ? figure2_mask(family.subtype) : all_incidences;
    std::vector<PaperCandidate> out;
    std::set<EventAngle> singular;
    // Support cells depend only on the contacts and the quadrant, not on the
    // endpoint branch, so they are computed once per quadrant.
    std::array<std::vector<b2_detail::ChartWindow>,4> quadrant_cells;
    std::array<std::optional<b2_detail::ChartWindow>,4> quadrant_window;
    for (unsigned quadrant=0;quadrant<4;++quadrant) {
        quadrant_cells[quadrant]=support_cells(polygon,family.contacts,quadrant);
        quadrant_window[quadrant]=support_window(quadrant_cells[quadrant]);
    }
    const int branches=family.contacts.size()==3 ? static_cast<int>(family.contacts.size()*2) : 0;
    for (int endpoint=-1;endpoint<branches;++endpoint) {
        if (endpoint>=0 && family.contacts[endpoint/2].feature>=4) continue;
        for (unsigned quadrant=0;quadrant<4;++quadrant) {
            const auto& cells=quadrant_cells[quadrant];
            const auto& window=quadrant_window[quadrant];
            if (!window) continue;
            std::vector<Row<EventGerm>> rows;
            for (const auto c:family.contacts) rows.push_back(row(polygon,c,quadrant));
            if (endpoint>=0) {
                const auto c=family.contacts[endpoint/2];
                const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
                const auto p=ray_shift_detail::local_point(endpoint%2 ? edge.second : edge.first,EventAngle::cut(0,quadrant));
                Row<EventGerm> bound{};bound[c.feature==0 || c.feature==3 ? 0 : 1]=1;bound[4]=p.x;
                rows.push_back(bound);
            }
            // Exceptional affine families must reach a finite incidence
            // boundary, not disappear on a rank/flatness test. At fixed theta
            // area is (R-L)(T-B). With >=2 free directions an interior maximum
            // either has a translation kernel or can increase a dimension;
            // with one flat/linear direction its supremum is at a boundary.
            // Restrict only such families and require rank to increase. These
            // are boundaries of a supplied DS, never new discovery bases.
            std::optional<std::vector<Row<EventGerm>>> restrictions;
            std::function<void(const std::vector<Row<EventGerm>>&,bool,bool)> evaluate_branch;
            evaluate_branch=[&](const auto& equations,bool constrained,bool exceptional) {
            auto solution=solve(equations);
            for (const auto& pivot:solution.rank_certificates) {
                b2_detail::roots(pivot.numerator(),quadrant,begin,end,singular,*window);
                b2_detail::roots(pivot.denominator(),quadrant,begin,end,singular,*window);
            }
            if (!solution.consistent) {
                for (const auto& residual:solution.residuals)
                    b2_detail::roots(residual.numerator(),quadrant,begin,end,singular,*window);
                return;
            }
            const auto dw=solution.direction[1]-solution.direction[0];
            const auto dh=solution.direction[3]-solution.direction[2];
            // Reusing one edge for adjacent corners often forces a zero
            // dimension throughout an open chart. Its positive rectangles
            // can only occur at the retained rank-change keys. Do not expand
            // incidence branches of an identically zero-area open family.
            if (solution.rank>=3 &&
                ((dw==0 && solution.point[1]==solution.point[0]) ||
                 (dh==0 && solution.point[3]==solution.point[2]))) return;
            if (solution.rank<3 || (solution.rank==3 && (dw*dh==0 || constrained))) {
                if (!restrictions) restrictions=incidence_rows(polygon,quadrant);
                for (const auto& bound:*restrictions) {
                    auto restricted=equations;restricted.push_back(bound);
                    const auto next=solve(restricted);
                    if (next.rank>solution.rank) evaluate_branch(restricted,true,true);
                }
                if (solution.rank<3 || dw*dh==0) return;
            }
            auto z=solution.point;
            if (solution.rank==3) {
                const auto& q=solution.direction;
                const auto s=-((z[1]-z[0])*dh+(z[3]-z[2])*dw)/(2*dw*dh);
                for (unsigned j=0;j<4;++j) z[j]+=s*q[j];
            }
            {
                if (family_branch_below_incumbent(polygon,family.contacts,z,quadrant,cells)) {
                    ++active_area_incumbent()->pruned;
                    return;
                }
            }
            std::set<EventAngle> stationary,boundary;
            // Section 7 needs only regular F MCs and finite-endpoint BCs;
            // its other BCs have D/E/F2 owners (Lemma 19). Exceptional affine
            // completion is outside that regular derivation and keeps every
            // feasibility boundary. Other consumers keep their full scans.
            rectangle_curve_critical_angles(polygon,z,quadrant,begin,end,stationary,boundary,
                                            full_boundary_scan || exceptional,*window,
                                            exceptional ? all_incidences : figure2_features);
            if ((!full_boundary_scan || figure2) && !exceptional) {
                // F2 is already determined at fixed orientation, so it has
                // no free-corner endpoint branches above. Lemma 19 still
                // requires its finite-edge endpoint BCs. Retain both endpoint
                // coordinates (one equality can persist at an aligned edge).
                for (const auto c:family.contacts) if (c.feature<4) {
                    const auto edge=interior_detail::edge(polygon,{c.ring,c.index});
                    for (const auto endpoint:{edge.first,edge.second}) {
                        const auto p=ray_shift_detail::local_point(endpoint,EventAngle::cut(0,quadrant));
                        b2_detail::roots((z[c.feature==0 || c.feature==3 ? 0 : 1]-p.x).numerator(),
                                         quadrant,begin,end,boundary,*window);
                        b2_detail::roots((z[c.feature<2 ? 2 : 3]-p.y).numerator(),
                                         quadrant,begin,end,boundary,*window);
                    }
                }
            }
            auto angles=stationary;angles.insert(boundary.begin(),boundary.end());angles.insert(begin);angles.insert(end);
            for (const auto& angle:angles) {
                if (angle.quadrant()!=quadrant) continue;
                std::array<QuadraticValue,4> values;
                bool pole=false;
                for (unsigned j=0;j<4;++j) {
                    if (b2_detail::evaluate(z[j].denominator(),angle.coordinate())==0) {pole=true;break;}
                    values[j]=value(z[j],angle.coordinate());
                }
                if (pole) {
                    if (corner_supports_admit(polygon,family.contacts,angle)) singular.insert(angle);
                    continue;
                }
                // These filters are pure, so their order does not change the
                // result; the most selective and cheapest run first. Corner
                // admission rejects few angles and costs most. Containment
                // runs last because a pass raises the incumbent.
                if (!(values[0]<values[1] && values[2]<values[3])) continue;
                const AlgebraicRectangle r{angle,values[0],values[1],values[2],values[3]};
                if (!realizes(polygon,family.contacts,r) || area_below_incumbent(r.area()) ||
                    !corner_supports_admit(polygon,family.contacts,angle) || !candidate_contained(polygon,r)) continue;
                out.push_back({family,r,stationary.count(angle)!=0,
                    angle==begin || angle==end || boundary.count(angle)!=0,constrained,additional_contacts(polygon,family.contacts,r)});
            }
            };
            evaluate_branch(rows,endpoint>=0,false);
        }
    }
    for (const auto& angle:singular) {
        auto candidates=paper_family_at_event(polygon,family,angle);
        out.insert(out.end(),std::make_move_iterator(candidates.begin()),std::make_move_iterator(candidates.end()));
    }
    return out;
}
} // namespace projectmir::detail::events
