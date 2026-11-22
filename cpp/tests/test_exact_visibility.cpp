#include "../src/exact_visibility.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace projectmir::detail::events;
namespace eg=projectmir::detail::event_geometry;
using projectmir::Polygon;
using projectmir::Ring;
using projectmir::paper::VertexRef;

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
const Ring& ring(const Polygon& p,std::size_t r) { return r ? p.holes.at(r-1) : p.outer; }
eg::ExactPoint source_point(const Polygon& p,VertexRef ref) { return eg::exact(ring(p,ref.ring).at(ref.vertex)); }
Polygon square() { return {{{0,0},{8,0},{8,8},{0,8}}, {}}; }
Polygon elbow() { return {{{0,0},{6,0},{6,2},{2,2},{2,6},{0,6}}, {}}; }
Polygon with_hole() { return {{{0,0},{10,0},{10,10},{0,10}}, {{{4,4},{4,6},{6,6},{6,4}}}}; }
Polygon with_needle() {
    return {{{0,0},{12,0},{12,4},{12,12},{0,12}},
            {{{8,4},{7,6},{9,6}},{{4,4},{5,2},{3,2}}}};
}
eg::ExactPoint midpoint(const eg::ExactPoint& a,const eg::ExactPoint& b) {
    return {(a.x+b.x)/2,(a.y+b.y)/2};
}
ExactRational area(const ExactVisibilityRegion& region) {
    ExactRational twice=0;
    for (const auto& piece:region.boundary()) twice+=eg::cross(piece.first,piece.last);
    require(twice>0,"regular visibility boundary must have positive CCW area");
    return twice/2;
}
bool same_segment(const eg::ExactPoint& a,const eg::ExactPoint& b,
                  const eg::ExactPoint& c,const eg::ExactPoint& d) {
    return (a==c && b==d) || (a==d && b==c);
}
bool has_window(const ExactVisibilityRegion& region,const eg::ExactPoint& a,const eg::ExactPoint& b) {
    return std::any_of(region.boundary().begin(),region.boundary().end(),[&](const VisibilityBoundaryPiece& piece) {
        return piece.radial_angle && !piece.edge && same_segment(piece.first,piece.last,a,b);
    });
}
bool oracle_contains(const eg::ExactDomain& domain,const eg::ExactPoint& origin,const eg::ExactPoint& point) {
    return point==origin || domain.first_exit(origin,eg::difference(point,origin)).parameter>=1;
}
std::size_t comparison_bound(const ExactVisibilityRegion& region) {
    std::size_t levels=1;
    for (auto size=region.ray_index().moments().size();size;size/=2) ++levels;
    return 2*(levels+1); // At most two binary searches, each with an equality comparison.
}
void checked_query(const ExactVisibilityRegion& region,const eg::ExactPoint& point,bool expected,
                   VisibilityQueryWork& work) {
    const auto comparisons=work.comparisons,intersections=work.edge_intersections;
    require(region.contains(point,&work)==expected,"visibility lookup disagrees with exact closed first-exit geometry");
    require(work.comparisons-comparisons<=comparison_bound(region),"visibility query exceeded its binary-search comparison bound");
    require(work.edge_intersections-intersections<=1,"visibility query scanned multiple polygon edges");
}

void known_regions_and_windows() {
    const auto box=square();
    const ExactVisibilityRegion convex(box,{0,0});
    require(convex.origin()==eg::ExactPoint{0,0} && convex.source()==VertexRef{0,0} &&
            convex.ray_index().source()==convex.source() && convex.ray_index().foot()==RayFootKind::left,
            "visibility region lost source identity or its directed ray index");
    require(area(convex)==64 && convex.needles().empty(),"convex square visibility must equal the entire square");
    for (const auto& piece:convex.boundary()) {
        const auto p=midpoint(piece.first,piece.last);
        require(p.x==0 || p.x==8 || p.y==0 || p.y==8,
                "convex square visibility invented an interior window or exterior boundary");
    }
    const ExactVisibilityRegion concave(elbow(),{0,1});
    require(area(concave)==13 && has_window(concave,{2,2},{0,3}),
            "L-polygon visibility has the wrong exact area or reflex-vertex window");
    require(concave.contains(eg::ExactPoint{1,ExactRational(5)/2}) &&
            !concave.contains(eg::ExactPoint{1,5}),"L-polygon window did not distinguish visible boundary from hidden interior");
    const auto polygon=with_hole();
    const ExactVisibilityRegion obstacle(polygon,{0,0});
    require(area(obstacle)==ExactRational(224)/3 &&
            has_window(obstacle,{6,4},{10,ExactRational(20)/3}) &&
            has_window(obstacle,{4,6},{ExactRational(20)/3,10}),
            "hole visibility has the wrong rational area or tangency windows");
    const eg::ExactDomain domain(polygon);
    for (const auto& piece:obstacle.boundary()) {
        if (!piece.radial_angle || piece.first==obstacle.origin() || piece.last==obstacle.origin()) continue;
        require(domain.contains(midpoint(piece.first,piece.last)),
                "hole visibility window crossed excluded hole interior");
    }
    require(obstacle.contains(eg::ExactPoint{4,4}) && !obstacle.contains(eg::ExactPoint{6,6}) &&
            !obstacle.contains(eg::ExactPoint{8,8}),"closed-domain membership was mistaken for visibility through a hole");
}

void audit_region(const Polygon& polygon,VertexRef source) {
    const eg::ExactDomain domain(polygon);
    const auto origin=source_point(polygon,source);
    const ExactVisibilityRegion region(polygon,source);
    VisibilityQueryWork work;
    checked_query(region,origin,true,work);
    const auto& boundary=region.boundary();
    require(!boundary.empty(),"visibility region has no regular boundary");
    for (std::size_t i=0;i<boundary.size();++i) {
        const auto& piece=boundary[i];
        require(!(piece.first==piece.last) && piece.last==boundary[(i+1)%boundary.size()].first,
                "visibility boundary contains a zero-length piece or is not a closed ordered chain");
        require(static_cast<bool>(piece.edge)!=static_cast<bool>(piece.radial_angle),
                "visibility boundary piece needs exactly one edge/radial provenance");
        for (const auto& p:{piece.first,midpoint(piece.first,piece.last),piece.last}) {
            require(oracle_contains(domain,origin,p),"reported boundary point is not actually visible");
            checked_query(region,p,true,work);
        }
        if (piece.edge) {
            const auto& r=ring(polygon,piece.edge->ring);
            const auto a=eg::exact(r.at(piece.edge->edge)),b=eg::exact(r.at((piece.edge->edge+1)%r.size()));
            const auto direction=eg::difference(b,a);
            for (const auto& p:{piece.first,piece.last}) {
                require(eg::cross(eg::difference(p,a),direction)==0 &&
                        std::min(a.x,b.x)<=p.x && p.x<=std::max(a.x,b.x) &&
                        std::min(a.y,b.y)<=p.y && p.y<=std::max(a.y,b.y),
                        "visible edge piece lost its exact finite polygon-edge provenance");
            }
        }
    }
    for (const auto& needle:region.needles()) {
        require(!(needle.first==needle.last) &&
                eg::cross(eg::difference(needle.first,origin),eg::difference(needle.last,origin))==0,
                "visibility needle must be a nonzero radial extension");
        for (const auto& p:{needle.first,midpoint(needle.first,needle.last),needle.last})
            checked_query(region,p,oracle_contains(domain,origin,p),work);
    }
    // Cover every directed source-to-vertex alignment, including hidden keys
    // that the index intentionally filters out, not just stored moments.
    for (std::size_t r=0;r<=polygon.holes.size();++r) for (std::size_t i=0;i<ring(polygon,r).size();++i) {
        const auto vertex=eg::exact(ring(polygon,r)[i]);
        if (vertex==origin) continue;
        const auto direction=eg::difference(vertex,origin);
        const auto exit=domain.first_exit(origin,direction);
        for (const auto& s:std::vector<ExactRational>{0,ExactRational(1)/2,1,ExactRational(3)/2,2,
                ExactRational(exit.parameter/2),exit.parameter,ExactRational(exit.parameter+ExactRational(1)/1024)}) {
            const auto p=eg::along(origin,direction,s);
            checked_query(region,p,s<=exit.parameter,work);
        }
    }
    // A broad rational grid includes exterior, hole interior, and points in
    // the polygon that are hidden behind an earlier exit along their ray.
    for (int x=-2;x<=26;x+=2) for (int y=-2;y<=26;y+=2) {
        const eg::ExactPoint p{ExactRational(x)/2,ExactRational(y)/2};
        const bool visible=oracle_contains(domain,origin,p);
        checked_query(region,p,visible,work);
        if (visible) for (const auto& s:std::vector<ExactRational>{ExactRational(1)/3,ExactRational(2)/3})
            checked_query(region,eg::along(origin,eg::difference(p,origin),s),true,work);
    }
    require(work.comparisons>0 && work.edge_intersections>0,"query audit did not exercise cell lookup/intersection paths");
}

void visibility_coverage_and_radial_monotonicity() {
    audit_region(square(),{0,0});
    audit_region(square(),{0,2});
    audit_region(elbow(),{0,1});
    audit_region(elbow(),{0,3}); // Reflex boundary source, not only convex vertices.
    audit_region(with_hole(),{0,0});
    audit_region(with_hole(),{1,0}); // Hole-boundary source with canonical clockwise ring.
    audit_region(with_needle(),{0,2}); // Collinear outer boundary source.
}

void zero_width_needles_and_quadratic_queries() {
    const ExactVisibilityRegion region(with_needle(),{0,2});
    require(region.needles().size()==1 && region.needles()[0].angle==EventAngle::begin() &&
            region.needles()[0].first==eg::ExactPoint{4,4} && region.needles()[0].last==eg::ExactPoint{0,4},
            "opposite tangent holes lost the exact excess ray beyond both one-sided foot limits");
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<200);
    require(region.contains(eg::ExactPoint{1,4}) && region.contains(eg::ExactPoint{0,4}) &&
            !region.contains(eg::ExactPoint{-1,4}) && !region.contains(eg::ExactPoint{1,4+tiny}) &&
            !region.contains(eg::ExactPoint{1,4-tiny}),"zero-width visibility needle was thickened, truncated or extended outside the shell");
    const auto radical=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require(region.contains(AlgebraicPoint{radical,4}) &&
            !region.contains(AlgebraicPoint{radical,QuadraticValue(4)+QuadraticValue(tiny)}) &&
            !region.contains(AlgebraicPoint{radical,QuadraticValue(4)-QuadraticValue(tiny)}),
            "quadratic point query lost exact event-only needle membership");
    const ExactVisibilityRegion concave(elbow(),{0,1});
    const auto window_y=QuadraticValue(3)-radical/QuadraticValue(2);
    require(concave.contains(AlgebraicPoint{radical,window_y}) &&
            concave.contains(AlgebraicPoint{radical,window_y-QuadraticValue(tiny)}) &&
            !concave.contains(AlgebraicPoint{radical,window_y+QuadraticValue(tiny)}) &&
            concave.contains(AlgebraicPoint{radical,1}) && !concave.contains(AlgebraicPoint{radical,5}),
            "quadratic visibility failed at a rational-direction window or inside an irrational-angle cell");
    const ExactVisibilityRegion obstacle(with_hole(),{0,0});
    require(!obstacle.contains(AlgebraicPoint{radical+QuadraticValue(4),5}) &&
            obstacle.contains(AlgebraicPoint{radical,5}),"quadratic visibility failed to respect an intervening hole");
}

void owned_geometry_after_polygon_destruction() {
    auto polygon=with_hole();
    const ExactVisibilityRegion region(polygon,{0,0});
    const auto boundary_count=region.boundary().size();
    polygon.outer.clear(); polygon.holes.clear();
    VisibilityQueryWork work;
    for (int repeat=0;repeat<5;++repeat) {
        checked_query(region,{1,1},true,work);
        checked_query(region,{4,4},true,work);
        checked_query(region,{8,8},false,work);
        checked_query(region,{10,ExactRational(20)/3},true,work);
    }
    require(region.boundary().size()==boundary_count && area(region)==ExactRational(224)/3,
            "visibility region retained an unsafe reference to caller-owned polygon storage");
}
} // namespace

int main() {
    std::string context;
    try {
        context="known regions and windows"; known_regions_and_windows();
        context="coverage and monotonicity"; visibility_coverage_and_radial_monotonicity();
        context="needles and quadratic queries"; zero_width_needles_and_quadratic_queries();
        context="owned geometry"; owned_geometry_after_polygon_destruction();
    } catch (const std::exception& error) {
        std::cerr<<"exact visibility ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"exact closed visibility region tests passed\n";
}
