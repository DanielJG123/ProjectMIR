#include "maintained_solver.hpp"
#include <chrono>
#include <cmath>

namespace projectmir::detail {
namespace {
// Exact selection precedes this final, explicitly inexact API conversion.
// Refine until the returned value is bracketed by adjacent representable
// doubles; no tolerance changes a contact, candidate order or event key.
double rounded_value(const events::QuadraticValue& value) {
    const auto root=value.as_root();auto bounds=root.bounds();
    const events::ExactRational limit=event_geometry::exact(std::numeric_limits<double>::max());
    for (;;) {
        if (bounds.first>limit || bounds.second< -limit)
            throw std::overflow_error("maintained result cannot be represented as a finite double");
        const double lo=bounds.first.convert_to<double>(),hi=bounds.second.convert_to<double>();
        if (std::isfinite(lo) && std::isfinite(hi) &&
            (lo==hi || std::nextafter(lo,std::numeric_limits<double>::infinity())>=hi)) {
            const events::ExactRational midpoint=(bounds.first+bounds.second)/2;
            return midpoint.convert_to<double>();
        }
        if (bounds.first==bounds.second) throw std::overflow_error("maintained result cannot be represented as a finite double");
        root.refine_bounds(bounds);
    }
}
ExtremalRectangle convert(const Polygon& polygon,const events::MaintainedCandidate& c,RectangleType type) {
    ExtremalRectangle out;out.type=type;out.rectangle.area=rounded_value(c.area);
    if (!(out.rectangle.area>0) || !std::isfinite(out.rectangle.area))
        throw std::range_error("maintained rectangle area cannot be represented by the public double API");
    const auto world=events::maintained_world_corners(c.rectangle);
    for (unsigned i=0;i<4;++i) out.rectangle.corners[i]={rounded_value(world[i].x),rounded_value(world[i].y)};
    for (unsigned i=0;i<4;++i) {
        const auto a=out.rectangle.corners[i],b=out.rectangle.corners[(i+1)%4],d=out.rectangle.corners[(i+2)%4];
        const long double cross=(static_cast<long double>(b.x)-a.x)*(static_cast<long double>(d.y)-b.y)-
                                (static_cast<long double>(b.y)-a.y)*(static_cast<long double>(d.x)-b.x);
        if (!(cross>0)) throw std::range_error("maintained rectangle collapses when converted to public double coordinates");
    }
    out.contacts=c.contacts;
    for (auto& contact:out.contacts)
        contact.point=contact.kind==ContactKind::side_at_reflex_vertex ? polygon.outer[contact.boundary_index] : out.rectangle.corners[contact.rectangle_index];
    return out;
}
}
MaintainedSearchResult maintained_search(const Polygon& input,const TypeMask& selected,bool collect,
                                         bool paper_breaking_configurations) {
    const auto started=std::chrono::steady_clock::now();
    const events::ScopedPaperBreakingConfigurations mode(paper_breaking_configurations);
    // Topological validity is a prerequisite of the exact solver's proof.
    const Polygon polygon=normalized_polygon(input,true);
    auto exact=events::solve_maintained(polygon,selected,collect);
    MaintainedSearchResult result;
    result.statistics=exact.statistics;result.matching=exact.matching;
    if (exact.best) {
        const auto type=static_cast<RectangleType>(std::find(exact.best->types.begin(),exact.best->types.end(),true)-exact.best->types.begin());
        const auto best=convert(polygon,*exact.best,type);
        result.best=RectangleSolution{best.rectangle,type};
    }
    for (unsigned i=0;i<6;++i) for (const auto& candidate:exact.candidates[i])
        result.candidates[i].push_back(convert(polygon,candidate,static_cast<RectangleType>(i)));
    result.statistics.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    return result;
}
} // namespace projectmir::detail
