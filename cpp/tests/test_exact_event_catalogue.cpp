#include "../src/exact_event_catalogue.hpp"

#include <iostream>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
using projectmir::Polygon;
using ev::AlgebraicRoot;
using ev::EventAngle;
using ev::ExactRational;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void exact_cell_witnesses() {
    const ExactRational tiny=ExactRational(1)/(ev::ExactInteger(1)<<200);
    const EventAngle lower=EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(1)/3));
    const EventAngle upper=EventAngle::at(0,0,AlgebraicRoot::rational(ExactRational(1)/3+tiny));
    const auto witness=ev::rational_chart_between(lower,upper);
    require(AlgebraicRoot::rational(witness) > lower.coordinate() &&
            AlgebraicRoot::rational(witness) < upper.coordinate(),
            "nearby event roots have no exact rational cell witness");

    const auto irrational=AlgebraicRoot::quadratic(1,-2,-1,ev::RootBranch::upper);
    const auto next=AlgebraicRoot::quadratic(1,-4,2,ev::RootBranch::upper);
    const EventAngle a=EventAngle::at(0,1,irrational);
    const EventAngle b=EventAngle::at(0,1,next);
    require(a<b,"irrational test roots are not ordered");
    const auto interior=ev::rational_chart_between(a,b);
    require(AlgebraicRoot::rational(interior)>irrational &&
            AlgebraicRoot::rational(interior)<next,
            "irrational-bounded cell witness is not strictly interior");
    const auto final=ev::rational_chart_between(b,EventAngle::cut(0,2));
    require(AlgebraicRoot::rational(final)>next,
            "unbounded chart cell witness did not pass lower event");
}

void polygon_catalogue_and_snapshots() {
    const Polygon polygon{{{0,0},{8,0},{8,2},{3,2},{3,6},{0,6}}, {}};
    const ev::ExactEventCatalogue catalogue(polygon);
    const auto& moments=catalogue.moments();
    require(moments.size()>5,"global polygon event catalogue unexpectedly empty");
    require(moments.front().angle==EventAngle::begin() &&
            moments.back().angle==EventAngle::cut(1,0),
            "full directed turn cuts missing");
    bool found_alignment=false, found_hinge=false, found_coincident=false;
    for (std::size_t i=0; i<moments.size(); ++i) {
        if (i) require(moments[i-1].angle<moments[i].angle,
                       "exact event catalogue contains duplicate or unordered moments");
        found_coincident |= moments[i].possibilities.size()>1;
        for (const auto& event : moments[i].possibilities) {
            found_alignment |= event.kind==ev::PossibilityKind::horizontal_alignment ||
                               event.kind==ev::PossibilityKind::vertical_alignment;
            found_hinge |= event.kind==ev::PossibilityKind::hinge_edge;
        }
        if (i+1==moments.size()) continue;
        const auto snapshot=ev::exact_staircase_in_cell(polygon,{0,3},moments[i],moments[i+1]);
        require(snapshot.nodes.front().point==snapshot.left_foot &&
                snapshot.nodes.back().point==snapshot.down_foot,
                "event-cell snapshot lost its ray endpoints");
    }
    require(found_alignment && found_hinge && found_coincident,
            "catalogue lost alignment, hinge-edge or same-time batch witnesses");
}

void hole_references_are_not_dropped() {
    const Polygon polygon{{{0,0},{10,0},{10,10},{0,10}},
                          {{{3,3},{3,6},{6,6},{6,3}}}};
    const ev::ExactEventCatalogue catalogue(polygon);
    bool hole_alignment=false, hole_edge=false;
    for (const auto& moment : catalogue.moments())
        for (const auto& feature : moment.possibilities) {
            hole_alignment |= feature.kind!=ev::PossibilityKind::hinge_edge &&
                              (feature.first.ring==1 || feature.second.ring==1);
            hole_edge |= feature.edge && feature.edge->ring==1;
        }
    require(hole_alignment && hole_edge,"hole vertices/edges absent from exact event possibilities");
}
} // namespace

int main() {
    exact_cell_witnesses();
    polygon_catalogue_and_snapshots();
    hole_references_are_not_dropped();
    std::cout << "exact event catalogue and cell snapshot tests passed\n";
}
