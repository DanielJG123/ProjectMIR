#include "../src/maintained_solver.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir;
using namespace projectmir::detail;
using namespace projectmir::detail::events;
void require(bool value,const char* message) {if (!value) throw std::runtime_error(message);}
EventAngle at(const ExactRational& t) {return EventAngle::at(0,0,AlgebraicRoot::rational(t));}
const TypeMask all{true,true,true,true,true,true};

template<class Candidates>
std::set<std::array<QuadraticValue,8>> geometries(const Candidates& candidates) {
    std::set<std::array<QuadraticValue,8>> result;
    for (const auto& candidate:candidates) result.insert(maintained_geometry_key(candidate.rectangle));
    return result;
}
void shared_topology_and_seam() {
    const Polygon p{{{-11,-9},{1,0},{12,-10},{2,2},{13,11},{0,3},{-10,12},{-2,0}}, {}};
    const auto begin=at(ExactRational(1)/3);
    const auto routes=prepare_e_routes(p,begin);
    const paper::VertexRef source{0,5};
    const auto intervals=source_active_intervals(p,source,begin,begin.shifted_quarters(4));
    require(intervals.size()==2,"shared seam fixture must split an active interval");
    for (const auto& interval:intervals) {
        MaintainedFamiliesSweep shared(p,source,interval,routes);
        require(&shared.sweep()==&shared.b1().sweep() && &shared.sweep()==&shared.b2().sweep() &&
                &shared.sweep()==&shared.cde().sweep(),"consumers did not share one topology owner");
        while(shared.advance()) {}
        const auto result=shared.result();
        require(result.initial_frontier_builds==2,"shared consumers rebuilt startup chains");
        require(shared.position()==interval.end,"shared consumer failed to flush the terminal cut");
        MaintainedB1Sweep b1(p,source,interval);while(b1.advance()) {}
        MaintainedB2Sweep b2(p,source,interval);while(b2.advance()) {}
        MaintainedCdeSweep cde(p,source,interval,routes);while(cde.advance()) {}
        require(geometries(result.b1.candidates)==geometries(b1.result().candidates),"shared scheduling changed B1 geometry");
        require(geometries(result.b2.candidates)==geometries(b2.result().candidates),"shared scheduling changed B2 geometry");
        require(geometries(result.cde.candidates)==geometries(cde.result().candidates),"shared scheduling changed C/D/E geometry");
        require(result.topology_batches==b1.result().batches,"shared topology batches were counted more than once");
    }
    std::cout<<"shared consumers and seam passed\n"<<std::flush;
}
void exact_squares_and_geometry_keys() {
    const Polygon p{{{0,0},{3,4},{-1,7},{-4,3}}, {}}; // square, area25
    auto result=solve_maintained(p,{true,false,false,false,false,false},true);
    require(result.best && result.best->area==25,"exact Type A square was not integrated");
    require(result.candidates[0].size()==1,"opposite diagonals were not deduplicated exactly");
    require(result.statistics.event_count==0,"A-only request ran the staircase");
    const auto& r=result.best->rectangle;
    const auto world=maintained_world_corners(r);
    for (const auto& c:world) require(c.x.as_root().is_rational() && c.y.as_root().is_rational(),"rational square acquired irrational coordinates");
    std::cout<<"exact Type A passed\n"<<std::flush;
}
void analytic_convex_and_public_paths() {
    // Any parallelogram in a triangle has at most half its area; the rectangle
    // with a side on this base attains it. This bound is independent of discovery.
    const Polygon p{{{0,0},{6,0},{1,4}}, {}};
    const auto exact=solve_maintained(p,all,true);
    require(exact.best && exact.best->area==6,"A--F missed the analytic triangle optimum");
    require(exact.statistics.event_count==0 && exact.statistics.staircase_snapshots==0,
            "convex input incorrectly required a reflex staircase");
    for (const auto& bucket:exact.candidates) for (const auto& c:bucket)
        require(c.area<=6 && algebraic_rectangle_contained(p,c.rectangle),"triangle bound/containment violated");
    SolverOptions options;
    const auto best=find_largest_rectangle(p,options);
    require(best && best->rectangle.area==6,"public maximum did not dispatch maintained engine");
    const auto inspection=extremal_rectangles(p,options);
    require(!inspection.empty(),"public maintained inspection was empty");
    double maximum=0;
    for (const auto& c:inspection) {maximum=std::max(maximum,c.rectangle.area);require(!c.contacts.empty(),"exact witnesses lost during conversion");}
    require(maximum==best->rectangle.area,"max and inspection disagree");
    options.enabled_types={RectangleType::F};
    const auto f=largest_rectangle_of_type(p,RectangleType::F,options);
    require(f && f->rectangle.area==6,"F-only filtered out the triangle maximum");
    const auto profile=profile_combined_rectangle_search(p,options);
    require(profile.statistics.contact_signature_evaluations>0,
            "profile indicates no exact classification");
    require(profile.types.size()==1 && profile.types[0].largest_area==6,"maintained per-type reduction failed");
    Polygon rotated=p;for(auto& q:rotated.outer) q={1024+3*q.x-4*q.y,-512+4*q.x+3*q.y};
    const auto transformed=solve_maintained(rotated,all,false,at(ExactRational(1)/3));
    require(transformed.best && transformed.best->area==150,"directed cut or rational rotation changed optimum");
    std::cout<<"analytic convex and public API passed\n"<<std::flush;
}
void concave_end_to_end() {
    const Polygon p{{{-11,-9},{1,0},{12,-10},{2,2},{13,11},{0,3},{-10,12},{-2,0}}, {}};
    const auto result=solve_maintained(p,all,true);
    require(result.best && result.statistics.event_count>0,"concave all-source engine did not run");
    const auto b1=QuadraticValue::generator(AlgebraicRoot::quadratic(1,-14,-1,RootBranch::upper));
    require(!result.candidates[1].empty() && result.candidates[1].front().area>=b1,
            "full solver lost the constructed exact B1 optimum");
    for (const auto& bucket:result.candidates) for (const auto& c:bucket) {
        require(c.area<=result.best->area,"global reducer lost a larger type candidate");
        require(algebraic_rectangle_contained(p,c.rectangle),"combined solver emitted an exterior candidate");
    }
    const auto f=solve_maintained(p,{false,false,false,false,false,true},false);
    require(f.best && !result.candidates[5].empty() && f.best->area==result.candidates[5].front().area,
            "F-only producer dependency closure differs from all-types inspection");
    std::cout<<"concave A--F and F dependency closure passed\n"<<std::flush;
}
void scope_errors() {
    SolverOptions options;options.enabled_types.clear();
    for (const auto& p:std::vector<Polygon>{
        {{{0,0},{5,0},{5,5},{0,5}},{{{1,1},{1,2},{2,2},{2,1}}}},
        {{{0,0},{4,4},{0,4},{3,0}}, {}}}) {
        bool rejected=false;try {(void)find_largest_rectangle(p,options);} catch (const std::invalid_argument&) {rejected=true;}
        require(rejected,"unsupported scope silently accepted or fell back");
    }
    const Polygon p{{{0,0},{6,0},{1,4}}, {}};
    require(!find_largest_rectangle(p,options),"empty type selection ran a search");
    // Non-adjacent collinear vertices are in scope: no error, and no search here.
    const Polygon collinear{{{0,0},{6,0},{6,6},{3,3},{0,6}}, {}};
    require(!find_largest_rectangle(collinear,options),"collinear input was rejected or searched");
}
}
int main() {
    try {scope_errors();exact_squares_and_geometry_keys();shared_topology_and_seam();analytic_convex_and_public_paths();concave_end_to_end();}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
