#include "../src/source_ray_events.hpp"
#include "../src/endpoint_event_index.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

namespace {
using namespace projectmir::detail::events;
namespace eg=projectmir::detail::event_geometry;
using projectmir::Polygon;
using projectmir::Ring;
using projectmir::paper::VertexRef;
using projectmir::paper::EdgeRef;

void require(bool condition,const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
EventAngle at(ExactRational t,unsigned quadrant=0,std::int64_t lap=0) {
    return EventAngle::at(lap,quadrant,AlgebraicRoot::rational(std::move(t)));
}
const Ring& ring(const Polygon& polygon,std::size_t r) {
    return r==0 ? polygon.outer : polygon.holes.at(r-1);
}
eg::ExactPoint point(const Polygon& polygon,VertexRef ref) {
    return eg::exact(ring(polygon,ref.ring).at(ref.vertex));
}
std::vector<VertexRef> vertices(const Polygon& polygon) {
    std::vector<VertexRef> result;
    for (std::size_t r=0;r<=polygon.holes.size();++r)
        for (std::size_t v=0;v<ring(polygon,r).size();++v) result.push_back({r,v});
    return result;
}
// Written independently of the event-equation and source-ray helpers. The
// direction uses the same unnormalised world-ray parameter as ExactDomain.
eg::ExactPoint world_direction(unsigned q,const ExactRational& t,RayFootKind foot) {
    const eg::ExactPoint d=foot==RayFootKind::left ? eg::ExactPoint{-1,-t} : eg::ExactPoint{t,-1};
    switch (q) {
        case 0: return d;
        case 1: return {-d.y,d.x};
        case 2: return {-d.x,-d.y};
        default: return {d.y,-d.x};
    }
}
eg::ExactPoint fixed_coordinates(eg::ExactPoint d,unsigned q) {
    switch (q) {
        case 0: return d;
        case 1: return {d.y,-d.x};
        case 2: return {-d.x,-d.y};
        default: return {-d.y,d.x};
    }
}
using Partition=std::map<EventAngle,std::vector<VertexRef>>;
Partition partition(const Polygon& polygon,VertexRef source,RayFootKind foot) {
    Partition result;
    for (unsigned q=0;q<4;++q) result.emplace(at(0,q),std::vector<VertexRef>{});
    const auto u=point(polygon,source);
    for (const auto v:vertices(polygon)) {
        if (v==source) continue;
        const auto offset=eg::difference(point(polygon,v),u);
        for (unsigned q=0;q<4;++q) {
            const auto d=fixed_coordinates(offset,q);
            if (foot==RayFootKind::left && d.x<0 && d.y<=0)
                result[at(ExactRational(d.y/d.x),q)].push_back(v);
            if (foot==RayFootKind::down && d.y<0 && d.x>=0)
                result[at(ExactRational(-d.x/d.y),q)].push_back(v);
        }
    }
    return result;
}
std::vector<EventAngle> keys(const Partition& p) {
    std::vector<EventAngle> result;
    for (const auto& item:p) result.push_back(item.first);
    return result;
}
// Each cell contains NO source-to-vertex alignment; edge ownership is constant
// throughout it. These rational interior points are exact cell witnesses, not
// numerical epsilon offsets or a sampled-orientation correctness claim.
EventAngle cell_after(const std::vector<EventAngle>& angles,std::size_t i) {
    const auto& a=angles[i];
    const auto j=(i+1)%angles.size();
    if (j && angles[j].quadrant()==a.quadrant())
        return at(ExactRational((a.coordinate().rational_value()+angles[j].coordinate().rational_value())/2),a.quadrant());
    return at(ExactRational(a.coordinate().rational_value()+1),a.quadrant());
}
eg::ExactRayExit closed_exit(const eg::ExactDomain& domain,const Polygon& polygon,
                             VertexRef source,RayFootKind foot,const EventAngle& angle) {
    return domain.first_exit(point(polygon,source),
        world_direction(angle.quadrant(),angle.coordinate().rational_value(),foot));
}
SourceRaySide oracle_side(const eg::ExactDomain& domain,const Polygon& polygon,
                         VertexRef source,RayFootKind foot,const EventAngle& angle) {
    const auto exit=closed_exit(domain,polygon,source,foot,angle);
    if (exit.parameter==0) return {};
    require(exit.incident_edges.size()==1,"event-free ray must end strictly inside one edge");
    return {true,exit.incident_edges.front()};
}
bool same_exit(const eg::ExactRayExit& a,const eg::ExactRayExit& b) {
    return a.point==b.point && a.parameter==b.parameter && a.incident_edges==b.incident_edges;
}
std::vector<VertexRef> visible_vertices(const Polygon& polygon,VertexRef source,
    const EventAngle& angle,RayFootKind foot,const eg::ExactRayExit& exit) {
    const auto u=point(polygon,source);
    const auto direction=world_direction(angle.quadrant(),angle.coordinate().rational_value(),foot);
    std::vector<VertexRef> result;
    for (const auto v:vertices(polygon)) {
        if (v==source) continue;
        const auto delta=eg::difference(point(polygon,v),u);
        if (eg::cross(delta,direction)!=0) continue;
        const ExactRational parameter=direction.x!=0 ? ExactRational(delta.x/direction.x) : ExactRational(delta.y/direction.y);
        if (parameter>0 && parameter<=exit.parameter) result.push_back(v);
    }
    return result;
}

void audit_source(const Polygon& polygon,VertexRef source,RayFootKind foot) {
    const auto p=partition(polygon,source,foot);
    const auto angles=keys(p);
    const eg::ExactDomain domain(polygon);
    const SourceRayIndex index(polygon,source,foot);
    require(index.source()==source && index.foot()==foot,"source-ray index lost its identity");
    const auto n=vertices(polygon).size();
    require(index.moments().size()<=n-1,"source-ray moment count exceeds directed vertex-alignment bound");
    const auto& build=index.work();
    require(build.vertices==n && build.directed_alignments==n-1 &&
            build.hidden_moments+build.retained_moments==build.alignment_moments &&
            build.retained_moments==index.moments().size() &&
            build.side_edge_tests==2*n*build.alignment_moments,
            "source-ray build accounting does not cover each directed vertex alignment exactly once");
    std::vector<SourceRaySide> cells;
    for (std::size_t i=0;i<angles.size();++i)
        cells.push_back(oracle_side(domain,polygon,source,foot,cell_after(angles,i)));
    std::vector<EventAngle> expected_keys;
    SourceRayWork work;
    for (std::size_t i=0;i<angles.size();++i) {
        const auto& angle=angles[i];
        const auto before=cells[(i+cells.size()-1)%cells.size()];
        const auto after=cells[i];
        for (bool side:{false,true}) {
            const auto tested=work.edges_tested,compared=work.parameter_comparisons;
            require(source_ray_side(polygon,source,angle,foot,side,&work)==(side ? after : before),
                    "exact one-sided support disagrees with independent alignment-cell first exit");
            require(work.edges_tested-tested==n && work.parameter_comparisons-compared<=n,
                    "one-sided source-ray query exceeded its linear scan/comparison contract");
            require(index.side_at(angle,side)==(side ? after : before),
                    "indexed side lookup lost an alignment or directed quarter cut");
            require(index.side_at(cell_after(angles,i),side)==after,
                    "indexed side lookup disagrees inside a proven event-free cell");
        }
        const auto exit=closed_exit(domain,polygon,source,foot,angle);
        const auto visible=visible_vertices(polygon,source,angle,foot,exit);
        const bool retain=!p.at(angle).empty() && (!visible.empty() || before!=after);
        const auto stored=index.at_angle(angle);
        require(static_cast<bool>(stored)==retain,"index dropped a visible contact or retained a wholly hidden alignment");
        if (retain) {
            expected_keys.push_back(angle);
            require(stored->angle==angle && stored->before==before && stored->after==after,
                    "source-ray moment has wrong angle or one-sided supports");
            require(same_exit(stored->at,exit),"source-ray moment lost exact closed-domain event geometry");
            auto actual=stored->vertices;
            std::sort(actual.begin(),actual.end(),[](VertexRef a,VertexRef b) {
                return a.ring<b.ring || (a.ring==b.ring && a.vertex<b.vertex);
            });
            require(actual==visible,"source-ray moment lost/doubled visible tangent or collinear contacts");
        }
    }
    require(expected_keys.size()==index.moments().size(),"source-ray index invented an unpartitioned event");
    for (std::size_t i=0;i<expected_keys.size();++i)
        require(index.moments()[i].angle==expected_keys[i] && index.moments()[i].angle.lap()==0,
                "stored source-ray moments are not sorted canonical local keys");
}

void complete_alignment_partitions() {
    const Polygon square{{{0,0},{8,0},{8,8},{0,8}}, {}};
    const Polygon notch{{{0,0},{8,0},{8,6},{5,6},{4,3},{3,6},{0,6}}, {}};
    const Polygon flat{{{0,0},{4,0},{8,0},{8,6},{0,6},{0,3}}, {}};
    const Polygon hole{{{0,0},{12,0},{12,12},{0,12}}, {{{3,3},{3,5},{3,7},{7,7},{7,3}}}};
    const Polygon tangent{{{0,0},{12,0},{12,4},{12,12},{0,12}},
                          {{{8,4},{7,6},{9,6}},{{4,4},{3,6},{5,6}}}};
    const Polygon hidden{{{0,0},{12,0},{12,12},{0,12}}, {{{8,7},{8,9},{10,9},{10,7}}}};
    const std::vector<std::pair<Polygon,std::vector<VertexRef>>> fixtures{
        {square,{{0,0},{0,2}}}, {notch,{{0,4},{0,0}}}, {flat,{{0,1},{0,5}}},
        {hole,{{0,2},{1,0},{1,1}}}, {tangent,{{0,2}}}, {hidden,{{0,2}}}};
    for (std::size_t i=0;i<fixtures.size();++i)
        for (auto source:fixtures[i].second) for (auto foot:{RayFootKind::left,RayFootKind::down}) {
            try { audit_source(fixtures[i].first,source,foot); }
            catch (const std::exception& error) {
                throw std::runtime_error("fixture "+std::to_string(i)+", source "+std::to_string(source.ring)+":"+
                    std::to_string(source.vertex)+", foot "+std::to_string(static_cast<int>(foot))+": "+error.what());
            }
        }
}

void tangencies_overlaps_and_hidden_contacts() {
    const Polygon tangent{{{0,0},{12,0},{12,4},{12,12},{0,12}},
                          {{{8,4},{7,6},{9,6}},{{4,4},{3,6},{5,6}}}};
    const SourceRayIndex index(tangent,{0,2},RayFootKind::left);
    const auto moment=index.at_angle(at(0));
    require(moment && moment->vertices==std::vector<VertexRef>{{1,0},{2,0}},
            "multiple tangent hole vertices on the ray were not preserved together");
    require(moment->at.point==eg::ExactPoint{0,4} && moment->at.parameter==12 &&
            moment->at.incident_edges==std::vector<EdgeRef>{{0,4}},
            "tangent hit incorrectly became the closed-ray exit");
    require(moment->before.edge && moment->before.edge->ring==1 && moment->after.edge==EdgeRef{0,4},
            "first tangent obstacle did not own precisely the obstructed angular side");

    const Polygon overlap{{{0,0},{4,0},{8,0},{8,8},{0,8}}, {}};
    const auto boundary=SourceRayIndex(overlap,{0,2},RayFootKind::left).at_angle(at(0));
    require(boundary && boundary->vertices==std::vector<VertexRef>{{0,0},{0,1}} &&
            boundary->at.point==eg::ExactPoint{0,0},"closed boundary overlap lost intermediate and final vertices");
    require(boundary->before.active && !boundary->after.active,
            "source-edge alignment did not distinguish active from immediately outward rays");

    const Polygon hidden{{{0,0},{12,0},{12,12},{0,12}}, {{{8,7},{8,9},{10,9},{10,7}}}};
    const SourceRayIndex hidden_index(hidden,{0,2},RayFootKind::left);
    require(!hidden_index.at_angle(at(1)),"vertex hidden strictly behind a hole was incorrectly retained");
    require(hidden_index.side_at(at(1),false)==hidden_index.side_at(at(1),true) &&
            hidden_index.side_at(at(1),false).edge==EdgeRef{1,1},
            "hidden vertex changed first-exit support");

    // A ray can leave immediately at a boundary source, then meet the polygon
    // farther away. The latter intersection is never a valid initial foot.
    const Polygon reentry{{{0,0},{8,0},{8,6},{5,6},{4,3},{3,6},{0,6}}, {}};
    const auto outward=source_ray_side(reentry,{0,3},at(ExactRational(1)/8),RayFootKind::left,true);
    require(!outward.active && !outward.edge,"later reentry replaced an immediate source exit");
    const eg::ExactDomain reentry_domain(reentry);
    require(!reentry_domain.contains({4,ExactRational(47)/8}) &&
            reentry_domain.contains({2,ExactRational(45)/8}),
            "immediate-exit regression needs exterior followed by later domain reentry");
}

void transforms_irrational_queries_and_separation() {
    const Polygon original{{{0,0},{8,0},{8,6},{5,6},{4,3},{3,6},{0,6}}, {}};
    for (unsigned rotation=0;rotation<4;++rotation) {
        auto polygon=original;
        const double scale=rotation%2 ? 0.125 : 16.0;
        for (auto& p:polygon.outer) {
            for (unsigned q=0;q<rotation;++q) p={-p.y,p.x};
            p={scale*p.x+17,scale*p.y-11};
        }
        audit_source(polygon,{0,4},rotation%2 ? RayFootKind::down : RayFootKind::left);
    }
    const auto irrational=EventAngle::at(0,0,AlgebraicRoot::quadratic(32,0,-1,RootBranch::upper));
    require(!irrational.coordinate().is_rational(),"irrational query fixture was accidentally rational");
    const Polygon square{{{0,0},{8,0},{8,8},{0,8}}, {}};
    for (auto foot:{RayFootKind::left,RayFootKind::down}) {
        const SourceRayIndex index(square,{0,2},foot);
        const auto expected=oracle_side(eg::ExactDomain(square),square,{0,2},foot,at(ExactRational(1)/8));
        for (bool side:{false,true}) {
            require(source_ray_side(square,{0,2},irrational,foot,side)==expected,
                    "quadratic query gave a wrong exact one-sided support");
            require(index.side_at(irrational,side)==expected && !index.at_angle(irrational),
                    "index could not locate an irrational angle between rational source-ray keys");
            require(!index.closed_ray_at(irrational),"non-event query returned an exact-event closed ray");
        }
    }
    // Adjacent representable coordinates induce keys separated far below any
    // ordinary angular tolerance. Flat edges are intentional valid geometry.
    const double next=std::nextafter(4.0,8.0);
    const Polygon thin{{{0,0},{8,0},{8,4},{8,next},{8,8},{0,8}}, {}};
    audit_source(thin,{0,0},RayFootKind::left);
    const SourceRayIndex close(thin,{0,0},RayFootKind::left);
    const auto first=at(ExactRational(1)/2,2);
    const auto second=at(ExactRational(eg::exact(next)/8),2);
    require(first<second && close.at_angle(first) && close.at_angle(second),
            "distinct one-ULP-derived source-ray events were merged");
    require(close.next_after(first)->angle==second,"strict successor skipped a near-coincident visible event");
}

void periodic_queries_and_owned_records() {
    Polygon polygon{{{0,0},{12,0},{12,4},{12,12},{0,12}},
                    {{{8,4},{7,6},{9,6}},{{4,4},{3,6},{5,6}}}};
    const SourceRayIndex index(polygon,{0,2},RayFootKind::left);
    polygon.outer.clear(); polygon.holes.clear(); // All subsequent queries must use owned records.
    const auto& moments=index.moments();
    require(!moments.empty(),"periodic query fixture has no events");
    std::size_t bound=3;
    for (std::size_t n=moments.size();n;n/=2) ++bound;
    SourceRayIndexQueryWork work;
    for (bool right:{false,true}) for (std::int64_t lap:{-3,0,7})
        for (std::size_t i=0;i<moments.size();++i) {
            auto event=EventAngle::at(lap,moments[i].angle.quadrant(),moments[i].angle.coordinate());
            if (right) event=event.shifted_quarters(-1);
            auto comparisons=work.comparisons;
            const auto same=index.at_angle(event,right,&work);
            require(same && same->angle==event && same->vertices==moments[i].vertices &&
                    same_exit(same->at,moments[i].at),"periodic/right-chain query changed event geometry or contacts");
            require(work.comparisons-comparisons<=bound,"source-ray same-time lookup is not binary search");
            comparisons=work.comparisons;
            const auto borrowed=index.closed_ray_at(event,right,&work);
            require(borrowed==&moments[i].at,"closed-ray query must borrow the immutable record without copying contacts");
            require(work.comparisons-comparisons<=bound,"borrowed closed-ray lookup is not binary search");
            const auto j=(i+1)%moments.size();
            auto expected=EventAngle::at(lap+(j==0 ? 1 : 0),moments[j].angle.quadrant(),moments[j].angle.coordinate());
            if (right) expected=expected.shifted_quarters(-1);
            comparisons=work.comparisons;
            const auto next=index.next_after(event,right,&work);
            require(next && next->angle==expected && event<next->angle,"periodic strict successor lost a cut or turn");
            require(work.comparisons-comparisons<=bound,"source-ray successor is not binary search");
            for (bool after:{false,true}) {
                comparisons=work.comparisons;
                require(index.side_at(event,after,right,&work)==(after ? moments[i].after : moments[i].before),
                        "periodic/right-chain side lookup selected the wrong one-sided germ");
                require(work.comparisons-comparisons<=2*bound,"source-ray side lookup exceeded logarithmic comparison bound");
            }
        }
    const auto& last=moments.back().angle;
    bool overflow=false;
    try { (void)index.next_after(EventAngle::at(std::numeric_limits<std::int64_t>::max(),last.quadrant(),last.coordinate())); }
    catch (const std::overflow_error&) { overflow=true; }
    require(overflow,"source-ray successor silently overflowed the directed lap");
}

void endpoint_index_stability_regression() {
    const Polygon polygon{{{-10,-10},{0,3},{3,-10},{5,1},{10,-10},{12,14},{8,8},{2,12},{-2,4}},
                          {{{4,8},{3,9},{5,9}}}};
    const VertexRef source{0,6};
    const EdgeRef support{0,7};
    const auto endpoint=FixedSupportEndpointIndex(polygon,source,support,RayFootKind::left).at_angle(at(0));
    require(endpoint.has_value(),"mixed endpoint/source-ray regression lost its endpoint candidate");
    const SourceRayIndex rays(polygon,source,RayFootKind::left);
    const auto before=rays.side_at(at(0),false),after=rays.side_at(at(0),true);
    require(before.active && after.active && before.edge!=support && after.edge==support,
            "tangent hole did not invalidate fixed-support ownership on precisely the before side");
    require(!rays.stable_support(at(0),support),"mixed tangent event was promoted to stable fixed support");
    const auto ray=rays.at_angle(at(0));
    require(ray && ray->vertices==std::vector<VertexRef>{{1,0}} && ray->at.point==eg::ExactPoint{0,8},
            "source-ray index failed to expose the endpoint candidate's mixed tangent event");
}

void malformed_queries() {
    const Polygon square{{{0,0},{8,0},{8,8},{0,8}}, {}};
    auto rejects=[](const auto& call,const char* message) {
        try { call(); } catch (const std::invalid_argument&) { return; }
        throw std::runtime_error(message);
    };
    rejects([&] { (void)source_ray_side(square,{0,2},at(0),static_cast<RayFootKind>(99),true); },"invalid source-ray foot accepted");
    rejects([&] { (void)source_ray_side(square,{1,0},at(0),RayFootKind::left,true); },"invalid source ring accepted");
    rejects([&] { (void)source_ray_side(square,{0,99},at(0),RayFootKind::left,true); },"invalid source vertex accepted");
    auto invalid=square;
    invalid.outer[0]=invalid.outer[1];
    rejects([&] { (void)source_ray_side(invalid,{0,2},at(0),RayFootKind::left,true); },"non-source zero-length edge accepted");
    rejects([&] { (void)SourceRayIndex(square,{0,2},static_cast<RayFootKind>(99)); },"invalid indexed foot accepted");
}
} // namespace

int main() {
    std::string context;
    try {
        context="complete alignment partitions"; complete_alignment_partitions();
        context="tangency, overlap, hidden contacts"; tangencies_overlaps_and_hidden_contacts();
        context="transforms, irrational queries, close events"; transforms_irrational_queries_and_separation();
        context="periodic logarithmic queries"; periodic_queries_and_owned_records();
        context="endpoint support stability"; endpoint_index_stability_regression();
        context="malformed queries"; malformed_queries();
    } catch (const std::exception& error) {
        std::cerr<<"source-ray events ("<<context<<"): "<<error.what()<<'\n';
        return 1;
    }
    std::cout<<"complete source-ray event index tests passed\n";
}
