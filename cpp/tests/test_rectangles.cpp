#include "projectmir/rectangles.hpp"
#include "projectmir/paper_structures.hpp"
#include "../src/internal.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>

namespace {
void require(bool condition,const char* message) {
    if(!condition) throw std::runtime_error(message);
}

std::optional<double> brute_distance(const projectmir::Polygon& polygon,
                                     projectmir::Point source,
                                     projectmir::Point direction) {
    std::optional<double> best;
    auto ring=[&](const projectmir::Ring& vertices) {
        for(std::size_t i=0;i<vertices.size();++i) {
            const auto a=vertices[i],b=vertices[(i+1)%vertices.size()];
            const projectmir::Point edge{b.x-a.x,b.y-a.y};
            const projectmir::Point offset{a.x-source.x,a.y-source.y};
            const double denominator=direction.x*edge.y-direction.y*edge.x;
            if(std::abs(denominator)<1e-15) continue;
            const double t=(offset.x*edge.y-offset.y*edge.x)/denominator;
            const double u=(offset.x*direction.y-offset.y*direction.x)/denominator;
            if(t>1e-12&&u>=-1e-12&&u<=1+1e-12&&(!best||t<*best)) best=t;
        }
    };
    ring(polygon.outer);
    for(const auto& hole:polygon.holes) ring(hole);
    return best;
}

void compare_index_to_brute_force(const projectmir::Polygon& polygon) {
    const projectmir::paper::RayShootingIndex index(polygon);
    auto check_ring=[&](const projectmir::Ring& ring) {
        for(const auto source:ring) for(int degree=0;degree<360;++degree) {
            const double angle=degree*3.14159265358979323846/180.0;
            const projectmir::Point direction{std::cos(angle),std::sin(angle)};
            const auto expected=brute_distance(polygon,source,direction);
            const auto actual=index.shoot(source,direction);
            assert(expected.has_value()==actual.has_value());
            if(expected) assert(std::abs(*expected-actual->distance)<1e-8);
        }
    };
    check_ring(polygon.outer);
    for(const auto& hole:polygon.holes) check_ring(hole);
}

// The solver is exact and deterministic: shared and isolated searches round
// the same exact rectangle to the same doubles.
void same_rectangle(const projectmir::Rectangle& actual,
                    const projectmir::Rectangle& expected) {
    require(actual.area==expected.area,"shared and isolated searches disagree on area");
    for(std::size_t i=0;i<actual.corners.size();++i)
        require(actual.corners[i].x==expected.corners[i].x &&
                actual.corners[i].y==expected.corners[i].y,
                "shared and isolated searches disagree on corner order or geometry");
}

void same_extremal(const projectmir::ExtremalRectangle& actual,
                   const projectmir::ExtremalRectangle& expected) {
    require(actual.type==expected.type,"shared search changed a type label");
    same_rectangle(actual.rectangle,expected.rectangle);
    require(actual.contacts.size()==expected.contacts.size(),
            "shared search lost contact witnesses");
    for(std::size_t i=0;i<actual.contacts.size();++i) {
        const auto& a=actual.contacts[i];
        const auto& b=expected.contacts[i];
        require(a.kind==b.kind && a.rectangle_index==b.rectangle_index &&
                a.ring==b.ring && a.boundary_index==b.boundary_index &&
                a.point.x==b.point.x && a.point.y==b.point.y,
                "shared search changed contact witness identity");
    }
}

void check_event_map_reflex_reuse(const projectmir::Polygon& polygon,
                                 const std::vector<projectmir::paper::VertexRef>& reflex) {
    using namespace projectmir::paper;
    const EventMap classified(polygon,1e-10);
    const EventMap reused(polygon,1e-10,reflex);
    require(classified.reflex_vertices()==reflex,
            "reference reflex vertices disagree with event-map classification");
    require(reused.orientations()==classified.orientations() &&
            reused.events().size()==classified.events().size(),
            "reusing reflex vertices changed event-map orientations or event count");
    auto same_event=[](const Event& a,const Event& b) {
        require(a.orientation==b.orientation && a.kind==b.kind && a.source==b.source &&
                a.first==b.first && a.second==b.second && a.edge==b.edge &&
                a.witness.x==b.witness.x && a.witness.y==b.witness.y,
                "reusing reflex vertices changed event topology or witness geometry");
    };
    for(std::size_t i=0;i<reused.events().size();++i)
        same_event(reused.events()[i],classified.events()[i]);
    for(const auto source:reflex) {
        auto expected=classified.queue_for(source),actual=reused.queue_for(source);
        require(expected.size()==actual.size(),"reused classification changed source-event filtering");
        while(!expected.empty()) {
            same_event(actual.top(),expected.top());
            actual.pop();
            expected.pop();
        }
    }
}

void check_shared_search(const projectmir::Polygon& polygon) {
    using namespace projectmir;
    const SolverOptions options;
    const auto all=extremal_rectangles(polygon,options);
    const auto maxima=largest_rectangles_by_type(polygon,options);
    std::size_t candidate_index=0,maximum_index=0;
    std::optional<RectangleSolution> isolated_best;
    const std::array<std::optional<Rectangle> (*)(const Polygon&,const SolverOptions&),6>
        maximum_functions{largest_type_a,largest_type_b,largest_type_c,
                          largest_type_d,largest_type_e,largest_type_f};
    for(RectangleType type:{RectangleType::A,RectangleType::B,RectangleType::C,
                            RectangleType::D,RectangleType::E,RectangleType::F}) {
        const auto isolated=extremal_rectangles_of_type(polygon,type,options);
        for(const auto& candidate:isolated) {
            require(candidate_index<all.size(),"shared search lost a candidate");
            same_extremal(all[candidate_index++],candidate);
        }
        if(!isolated.empty()) {
            require(maximum_index<maxima.size(),"shared search lost a type maximum");
            same_extremal(maxima[maximum_index++],isolated.front());
        }
        const auto best=maximum_functions[static_cast<std::size_t>(type)](polygon,options);
        if(best && (!isolated_best || best->area>isolated_best->rectangle.area))
            isolated_best=RectangleSolution{*best,type};
    }
    require(candidate_index==all.size(),"shared search introduced extra candidates");
    require(maximum_index==maxima.size(),"shared search introduced extra type maxima");
    const auto best=find_largest_rectangle(polygon,options);
    require(best.has_value()==isolated_best.has_value(),
            "shared maximum availability differs from isolated solvers");
    if(best) {
        require(best->type==isolated_best->type,"shared maximum changed canonical tie order");
        same_rectangle(best->rectangle,isolated_best->rectangle);
    }
}
} // namespace

int main() {
    using namespace projectmir;
    Polygon grazing{{{0,0},{10,0},{10,4},{2.2,4},{2.2,2},{2.1,1},{2,2},{2,4},{0,4}}, {}};
    require(!detail::segment_in_polygon(grazing,{0,2},{10,2},1e-12),
            "vertex grazing hid a short exterior interval between fixed sample points");
    Polygon square{{{0,0},{4,0},{4,4},{0,4}}, {}};
    paper::RayShootingIndex rays(square);
    auto diagonal_hit=rays.shoot({0,0},{1,1});
    assert(diagonal_hit && std::abs(diagonal_hit->point.x-4.0)<1e-10 &&
           std::abs(diagonal_hit->point.y-4.0)<1e-10);
    auto edge_hit=rays.shoot({0,0},{2,1});
    assert(edge_hit && std::abs(edge_hit->point.x-4.0)<1e-10 &&
           std::abs(edge_hit->point.y-2.0)<1e-10);
    // Non-vertex sources remain supported by the documented linear fallback.
    auto interior_hit=rays.shoot({2,2},{1,0});
    assert(interior_hit && std::abs(interior_hit->point.x-4.0)<1e-10 &&
           std::abs(interior_hit->point.y-2.0)<1e-10);
    // `distance` is the parameter t in source + t*direction. Scaling the
    // direction therefore scales t inversely but leaves the hit point fixed.
    auto scaled_hit=rays.shoot({2,2},{2,0});
    assert(scaled_hit && std::abs(scaled_hit->point.x-4.0)<1e-10 &&
           std::abs(scaled_hit->distance-1.0)<1e-10);
    assert(!rays.shoot({2,2},{0,0}));
    // A ray aimed exactly at a polygon vertex must not be lost between its two
    // adjacent angular intervals.
    auto exact_vertex_hit=rays.shoot({0,0},{1,1});
    assert(exact_vertex_hit && std::abs(exact_vertex_hit->point.x-4.0)<1e-10 &&
           std::abs(exact_vertex_hit->point.y-4.0)<1e-10);

    Polygon with_hole{{{0,0},{5,0},{5,5},{0,5}},
                      {{{1,1},{1,3},{3,3},{3,1}}}};
    paper::RayShootingIndex hole_rays(with_hole);
    auto hole_hit=hole_rays.shoot({0,0},{1,2});
    assert(hole_hit && hole_hit->ring==1 &&
           std::abs(hole_hit->point.x-1.0)<1e-10 &&
           std::abs(hole_hit->point.y-2.0)<1e-10);
    compare_index_to_brute_force(square);
    compare_index_to_brute_force(with_hole);
    compare_index_to_brute_force(
        Polygon{{{0,0},{6,0},{6,5},{4,5},{4,2},{2,2},{2,5},{0,5}}, {}});

    // Visibility includes boundary-aligned and diagonal vertices in a convex
    // polygon, without repeating the source itself.
    const auto square_visibility=paper::visibility_region(square,rays,0,1e-10);
    require(square_visibility.visible_outer_vertices==std::vector<std::size_t>({1,2,3}),
            "convex visibility region missed a vertex");
    const auto rebuilt_visibility=paper::visibility_region(square,0,1e-10);
    require(rebuilt_visibility.visible_outer_vertices==square_visibility.visible_outer_vertices,
            "visibility overloads disagree");

    // The upper-right vertices are hidden behind the open notch, while the
    // reflex corners and both boundary chains remain visible from (0,0).
    Polygon visibility_notch{{{0,0},{6,0},{6,6},{4,6},{4,2},{2,2},{2,6},{0,6}}, {}};
    const auto notch_visibility=paper::visibility_region(visibility_notch,0,1e-10);
    require(notch_visibility.visible_outer_vertices==
                std::vector<std::size_t>({1,4,5,6,7}),
            "visibility region did not respect concave occlusion");
    const auto hole_visibility=paper::visibility_region(with_hole,0,1e-10);
    require(std::find(hole_visibility.visible_outer_vertices.begin(),
                      hole_visibility.visible_outer_vertices.end(),2)==
                hole_visibility.visible_outer_vertices.end(),
            "visibility region ignored a hole occluding the opposite vertex");
    bool invalid_vertex_threw=false;
    try { (void)paper::visibility_region(square,99,1e-10); }
    catch(const std::out_of_range&) { invalid_vertex_threw=true; }
    require(invalid_vertex_threw,"visibility region should reject an invalid source index");

    // A sloping polygon edge must appear as an oblique staircase segment;
    // the old vertex-only Pareto approximation could not represent this.
    Polygon trapezoid{{{2,0},{6,0},{6,4},{0,4}}, {}};
    const auto sloping=paper::staircase(trapezoid,{6,4},0.0,1e-10);
    require(sloping.vertices.size()==3,"sloping staircase should have three vertices");
    require(sloping.segments.size()==2,"sloping staircase should have two segments");
    require(sloping.segments[0].kind==paper::StaircaseSegmentKind::oblique,
            "polygon edge missing from staircase");
    require(sloping.segments[0].boundary_edge.has_value(),
            "oblique staircase segment lost its edge reference");
    require(sloping.segments[1].kind==paper::StaircaseSegmentKind::horizontal,
            "staircase should terminate along the down-foot level");

    // A hole causes a discontinuous change of the first-left-hit boundary.
    // The feasibility frontier therefore contains the expected horizontal
    // jump to the hole's right edge.
    Polygon staircase_hole{{{0,0},{6,0},{6,6},{0,6}},
                            {{{2,2},{2,4},{4,4},{4,2}}}};
    const auto around_hole=paper::staircase(staircase_hole,{6,6},0.0,1e-10);
    bool found_hole_jump=false;
    bool found_tip=false;
    for(const auto& vertex:around_hole.vertices) {
        require(vertex.is_tip==(vertex.kind==paper::StaircaseVertexKind::tip),
                "tip enum and convenience predicate disagree");
        found_tip=found_tip||vertex.kind==paper::StaircaseVertexKind::tip;
    }
    for(const auto& segment:around_hole.segments)
        if(segment.kind==paper::StaircaseSegmentKind::horizontal) {
            const auto a0=around_hole.vertices[segment.from].point;
            const auto b0=around_hole.vertices[segment.to].point;
            if(std::abs(a0.y-4.0)<1e-9 && std::abs(b0.x-a0.x)>3.9) found_hole_jump=true;
        }
    require(found_hole_jump,"hole boundary was not represented in staircase");
    require(found_tip,"reflex staircase vertex was not classified as a tip");

    Polygon notch{{{0,0},{6,0},{6,6},{4,6},{4,2},{2,2},{2,6},{0,6}}, {}};
    paper::EventMap map(notch,1e-10);
    require(map.reflex_vertices().size()==2,"event map missed reflex vertices");
    check_event_map_reflex_reuse(notch,{{0,4},{0,5}});
    check_event_map_reflex_reuse(with_hole,{{1,0},{1,1},{1,2},{1,3}});
    auto event_queue=map.queue_for(map.reflex_vertices().front());
    require(!event_queue.empty(),"event queue should contain critical orientations");
    double previous=-1.0;
    while(!event_queue.empty()) {
        require(event_queue.top().orientation+1e-14>=previous,
                "event queue is not in orientation order");
        previous=event_queue.top().orientation;
        event_queue.pop();
    }

    // --- Exact solver public API -------------------------------------------
    auto a=largest_type_a(square);
    require(a && a->area==16.0,"Type A failed for a CCW square");
    auto solution=find_largest_rectangle(square);
    require(solution && solution->rectangle.area==16.0,"classified API failed for a square");
    require(solution->type==RectangleType::A,"square should retain its Type-A classification");
    const auto inspected_a=extremal_rectangles_of_type(square,RectangleType::A);
    require(inspected_a.size()==1,"equivalent Type-A candidates should be deduplicated");
    require(inspected_a.front().rectangle.area==16.0,"Type-A inspection lost the maximum candidate");
    require(inspected_a.front().contacts.size()==4,
            "Type-A inspection should report four convex-corner contacts");
    for(const auto& contact:inspected_a.front().contacts)
        require(contact.kind==ContactKind::corner_at_convex_vertex,"unexpected Type-A contact kind");
    const auto square_profile=profile_rectangle_search_of_type(square,RectangleType::A);
    require(square_profile.found && square_profile.largest_area==16.0,
            "Type-A profiling changed the search result");
    require(square_profile.statistics.vertex_count==4 &&
            square_profile.statistics.convex_vertex_count==4 &&
            square_profile.statistics.unique_candidates==1,
            "Type-A profiling counters are inconsistent");
    const auto all_profiles=profile_rectangle_search(square);
    require(all_profiles.size()==6,"profiling should report all six contact classes");
    for(std::size_t index=0;index<all_profiles.size();++index)
        require(static_cast<std::size_t>(all_profiles[index].type)==index,
                "profile order should be A through F");

    Polygon clockwise_square{{{0,4},{4,4},{4,0},{0,0}}, {}};
    auto clockwise_a=largest_type_a(clockwise_square);
    require(clockwise_a && clockwise_a->area==16.0,"Type A failed for a clockwise square");

    // Any parallelogram in a triangle has at most half its area; a rectangle
    // on the longest side attains it.
    Polygon triangle{{{0,0},{6,0},{0,4}}, {}};
    require(!largest_type_a(triangle),"Type A should have no candidate in this triangle");
    auto f=largest_type_f(triangle);
    require(f && f->area==6.0,"Type F missed the half-area triangle optimum");

    // A concave, general-position hexagon exercises the staircase families.
    // Fusing the searches must preserve per-type deduplication, ordered
    // geometry/contact metadata and A--F tie order.
    Polygon concave{{{0,0},{7,1},{9,6},{5,4},{3,8},{-1,5}}, {}};
    check_shared_search(concave);

    SolverOptions selected;
    selected.enabled_types={RectangleType::F,RectangleType::C,RectangleType::F};
    const auto selected_profiles=profile_rectangle_search(concave,selected);
    require(selected_profiles.size()==2 && selected_profiles[0].type==RectangleType::C &&
            selected_profiles[1].type==RectangleType::F,
            "enabled types should be canonicalized and duplicates ignored");
    for(const auto& candidate:largest_rectangles_by_type(concave,selected))
        require(candidate.type==RectangleType::C || candidate.type==RectangleType::F,
                "per-type maximum search ignored enabled types");
    for(const auto& candidate:extremal_rectangles(concave,selected))
        require(candidate.type==RectangleType::C || candidate.type==RectangleType::F,
                "inspection leaked a disabled type");

    selected.enabled_types.clear();
    require(!find_largest_rectangle(square,selected) && !largest_rectangle(square,selected),
            "an empty type selection should have no global maximum");
    require(extremal_rectangles(square,selected).empty() &&
            largest_rectangles_by_type(square,selected).empty() &&
            profile_rectangle_search(square,selected).empty(),
            "an empty type selection should have no aggregate results");
    const auto empty_profile=profile_combined_rectangle_search(square,selected);
    require(empty_profile.types.empty() && empty_profile.statistics.candidate_tests==0,
            "empty type selection should perform no candidate work");
    require(largest_type_a(square,selected).has_value() &&
            largest_rectangle_of_type(square,RectangleType::A,selected).has_value() &&
            extremal_rectangles_of_type(square,RectangleType::A,selected).size()==1 &&
            profile_rectangle_search_of_type(square,RectangleType::A,selected).found,
            "an explicit type request must override enabled types");

    // Out-of-scope input is rejected, never answered approximately.
    for(const auto& unsupported:{with_hole}) {
        bool rejected=false;
        try { (void)find_largest_rectangle(unsupported); }
        catch(const std::invalid_argument&) { rejected=true; }
        require(rejected,"unsupported input must raise rather than return an unverified answer");
    }
    // Non-adjacent collinear vertices (y = 6) are in scope and answered.
    require(find_largest_rectangle(notch).has_value(),"collinear input must be answered");
    std::cout << "native rectangle tests passed\n";
}
