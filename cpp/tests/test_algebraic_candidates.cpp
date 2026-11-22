#include "../src/exact_b1_optimization.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
void field_arithmetic() {
    const auto cubic=QuadraticValue::generator(AlgebraicRoot::real_roots({-2,0,0,1}).front());
    require(cubic*cubic*cubic==2 && cubic/cubic==1 && 2/cubic==cubic*cubic &&
            (cubic+1)/(cubic+1)==1 && cubic>1 && cubic<2,
            "cubic event geometry arithmetic failed");
    const auto rational_in_cubic=QuadraticValue::generator(AlgebraicRoot::real_roots({2,-2,-1,1})[1]);
    require(rational_in_cubic==1 && 1/(rational_in_cubic+2)==QuadraticValue(ExactRational(1)/3),
            "reducible cubic arithmetic must use the selected root, not other factors");
    const auto quadratic_in_cubic=QuadraticValue::generator(AlgebraicRoot::real_roots({2,-2,-1,1})[2]);
    const auto quadratic=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require(quadratic_in_cubic==quadratic && quadratic_in_cubic+quadratic==2*quadratic &&
            1/(quadratic_in_cubic-1)==quadratic+1,
            "equal generators with different certificates lost arithmetic identity");
    bool pole_rejected=false;
    try { (void)(1/(rational_in_cubic-1)); } catch (const std::domain_error&) { pole_rejected=true; }
    require(pole_rejected,"cubic zero denominator was not rejected");
    const auto root=AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper);
    const auto s=QuadraticValue::generator(root);
    require(s*s==2 && (s+1)*(s-1)==1,"quadratic reduction failed");
    require(1/(s+1)==s-1 && s/s==1,"field inverse failed");
    require((-s).as_root()==AlgebraicRoot::quadratic(1,0,-2,RootBranch::lower),
            "negative multiplier lost root branch");
    const auto alternate=QuadraticValue::generator(
        AlgebraicRoot::quadratic(1,-2,-1,RootBranch::upper));
    require(s+1==alternate,"equal values in different generators compared unequal");
    const auto sqrt3=QuadraticValue::generator(
        AlgebraicRoot::quadratic(1,0,-3,RootBranch::upper));
    require(s<sqrt3 && -sqrt3<-s && sqrt3<s+1,
            "ordering across distinct quadratic fields failed");
    const ExactRational tiny=ExactRational(1)/ExactRational(ExactInteger(1)<<200);
    require(s+QuadraticValue(tiny)>s,"sub-double difference erased");
    bool rejected=false;
    try { (void)(s+alternate); } catch (const std::invalid_argument&) { rejected=true; }
    require(rejected,"mixed-generator arithmetic silently accepted");
    rejected=false;
    try { (void)(s/(s-s)); } catch (const std::domain_error&) { rejected=true; }
    require(rejected,"division by exact zero accepted");
}

projectmir::Polygon notches() {
    return {{{-10,-10},{0,-10},{1,0},{2,-10},{10,-10},{10,1},
             {2,2},{10,3},{10,10},{1,10},{0,3},{-1,10},
             {-10,10},{-10,1},{-2,0},{-10,-1}}, {}};
}
void irrational_b1_and_boundaries() {
    auto polygon=notches();
    const ExactB1Contacts contacts{{0,10},{0,14},{0,2},{0,6}};
    const ExactB1StructuralInterval interval{contacts,
        EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(1)/4)),
        EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(3)/4))};
    const auto candidates=certify_b1_interval_candidates(polygon,interval);
    require(candidates.size()==3,"contained B1 MC and both endpoints not retained");
    const auto& optimum=candidates[1];
    require(!optimum.interval_boundary && candidates.front().interval_boundary &&
            candidates.back().interval_boundary,"MC/endpoint provenance lost");
    require(optimum.rectangle.angle.coordinate()==
        AlgebraicRoot::quadratic(1,2,-1,RootBranch::upper),"wrong irrational MC angle");
    require(optimum.rectangle.area().as_root()==
        AlgebraicRoot::quadratic(1,-14,-1,RootBranch::upper),"area is not exactly 7+5 sqrt(2)");
    require(optimum.rectangle.area()>candidates.front().rectangle.area() &&
            optimum.rectangle.area()>candidates.back().rectangle.area(),"interior maximum lost");
    polygon.holes.push_back({{0,1},{0,1.125},{0.125,1.125},{0.125,1}});
    require(!algebraic_rectangle_contained(polygon,optimum.rectangle),
            "irrational rectangle enclosing an off-center hole accepted");
    // Rotate the rational polygon by exact quarter turns. The same chart and
    // extents must certify in each directed quadrant, including the last one.
    for (unsigned quadrant=1;quadrant<4;++quadrant) {
        auto rotated=notches();
        for (auto& p:rotated.outer) {
            const auto q=inverse_quarter_coordinates(projectmir::detail::event_geometry::exact(p),quadrant);
            p={q.x.convert_to<double>(),q.y.convert_to<double>()};
        }
        auto rectangle=optimum.rectangle;
        rectangle.angle=rectangle.angle.shifted_quarters(static_cast<int>(quadrant));
        require(algebraic_rectangle_contained(rotated,rectangle),
                "irrational candidate failed exact quarter-turn invariance");
    }
}
void closed_contacts_at_boundary() {
    const projectmir::Polygon cross{{{0,2},{2,2},{2,0},{4,0},{4,2},{6,2},
        {6,4},{4,4},{4,6},{2,6},{2,4},{0,4}}, {}};
    const ExactB1Contacts contacts{{0,10},{0,1},{0,4},{0,7}};
    const auto rectangle=b1_rectangle_at_event(cross,contacts,EventAngle::begin());
    require(rectangle && rectangle->area()==4 && algebraic_rectangle_contained(cross,*rectangle),
            "limiting B1 contacts at rectangle corners were discarded");
    // Rational and algebraic predicates must agree at rational orientations.
    for (const ExactRational& t:std::vector<ExactRational>{ExactRational(1)/2,1,2}) {
        const auto angle=EventAngle::at(0,0,AlgebraicRoot::rational(t));
        const auto candidate=b1_rectangle_at_event(cross,contacts,angle);
        if (candidate) require(algebraic_rectangle_contained(cross,*candidate)==
            b1_feasible_at_rational(cross,contacts,0,t),"rational containment paths disagree");
    }
}

void actual_staircase_lifetimes_reach_the_irrational_maximum() {
    const auto polygon=notches();
    const ExactEventCatalogue catalogue(polygon);
    const auto candidates=certify_b1_source_candidates(polygon,{0,10},catalogue);
    const auto best=largest_certified_b1_candidate(candidates);
    require(best.has_value(),"polygon-driven B1 certification produced no rectangles");
    require(candidates[*best].rectangle.area().as_root()==
        AlgebraicRoot::quadratic(1,-14,-1,RootBranch::upper),
        "staircase-derived lifetimes missed the constructed irrational B1 maximum");
    require(!largest_certified_b1_candidate({}),"empty candidate collection has a maximum");
}

void hole_forces_an_internal_breaking_configuration() {
    auto polygon=notches();
    polygon.holes.push_back({{-2,2},{-2,2.125},{-1.875,2.125},{-1.875,2}});
    const ExactB1Contacts contacts{{0,10},{0,14},{0,2},{0,6}};
    const ExactB1StructuralInterval interval{contacts,
        EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(1)/4)),
        EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(3)/4))};
    const ExactEventCatalogue catalogue(polygon);
    const auto candidates=certify_b1_interval_candidates(polygon,interval,&catalogue);
    const auto best=largest_certified_b1_candidate(candidates);
    require(best.has_value(),"hole-clipped B1 family has no certified candidates");
    const auto& rectangle=candidates[*best];
    require(rectangle.rectangle.angle.coordinate()==AlgebraicRoot::rational(ExactRational(8)/15),
            "internal feasibility boundary was missed by MC/interval-endpoint scheduling");
    require(rectangle.rectangle.area()==QuadraticValue(ExactRational(4028)/289),
            "wrong area at analytically constructed hole boundary");
    require(rectangle.catalogue_event && !rectangle.interval_boundary,
            "internal breaking configuration provenance was lost");
}
}
int main() {
    try {
        field_arithmetic(); irrational_b1_and_boundaries(); closed_contacts_at_boundary();
        actual_staircase_lifetimes_reach_the_irrational_maximum();
        hole_forces_an_internal_breaking_configuration();
        std::cout << "algebraic B1 candidate certification tests passed\n";
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
