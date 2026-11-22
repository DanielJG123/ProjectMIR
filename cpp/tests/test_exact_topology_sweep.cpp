#include "../src/exact_topology_sweep.hpp"

#include <iostream>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
using projectmir::Polygon;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void expect_ordered_real_polygon_trace(const Polygon& polygon,
                                       projectmir::paper::VertexRef source,
                                       bool right) {
    const ev::ExactEventCatalogue catalogue(polygon);
    const auto trace=ev::sweep_exact_staircase_topology(polygon,source,catalogue,right);
    require(trace.size()+2==catalogue.moments().size(),
            "geometric sweep skipped a catalogue moment");
    // Three exact rational probes in every cell are a useful missing-event
    // regression check. They are evidence, not a proof of catalogue coverage.
    const auto& moments=catalogue.moments();
    for (std::size_t i=0; i+1<moments.size(); ++i) {
        const auto& a=moments[i].angle;
        const auto& b=moments[i+1].angle;
        const auto middle=ev::rational_chart_between(a,b);
        const auto m=ev::EventAngle::at(a.lap(),a.quadrant(),
                                        ev::AlgebraicRoot::rational(middle));
        const auto left=ev::rational_chart_between(a,m);
        const auto right_sample=ev::rational_chart_between(m,b);
        const unsigned quadrant=(a.quadrant()+(right ? 1u : 0u))%4;
        const auto first=ev::step_topology(ev::exact_staircase(polygon,source,quadrant,left));
        const auto second=ev::step_topology(ev::exact_staircase(polygon,source,quadrant,middle));
        const auto third=ev::step_topology(ev::exact_staircase(polygon,source,quadrant,right_sample));
        require(first==second && second==third,
                "staircase topology changed inside a supposed event-free cell");
    }
    bool changed=false, no_change=false, coincident=false;
    for (std::size_t i=0; i<trace.size(); ++i) {
        const auto& event=trace[i];
        require(event.angle==catalogue.moments()[i+1].angle,
                "geometric transaction committed at the wrong angle");
        require(event.transaction.batch.angle==event.angle &&
                event.transaction.batch.certificates.size()==1,
                "same-time geometric probe was not an atomic transaction");
        require(!event.after.empty(),"geometric event has an empty after-chain");
        changed |= event.changed;
        no_change |= !event.changed;
        coincident |= event.possibility_count>1;
    }
    require(changed,"real polygon produced no staircase step changes");
    require(no_change,"catalogue possibilities were incorrectly all treated as active events");
    require(coincident,"same-time polygon event witnesses were not grouped");
}

void exercise_merge_split_and_oblique_edits() {
    const ev::ChainKey owner{{0,3},false};
    ev::InstanceId id=1;
    const auto left=ev::Endpoint::left(), down=ev::Endpoint::down();
    const auto tip=ev::Endpoint::at_vertex({0,3});
    const auto before=ev::instantiate_steps({{left,tip,std::nullopt},
                                              {tip,down,std::nullopt}},id);
    const auto merged=ev::topology_edit(owner,before,{{left,down,std::nullopt}},id);
    require(merged.rewrite && merged.rewrite->kind==ev::TransitionKind::merge,
            "geometric step merge not classified");
    const auto split=ev::topology_edit(owner,
        ev::instantiate_steps({{left,down,std::nullopt}},id),
        {{left,tip,std::nullopt},{tip,down,std::nullopt}},id);
    require(split.rewrite && split.rewrite->kind==ev::TransitionKind::split,
            "geometric step split not classified");
    const auto oblique=ev::topology_edit(owner,before,
        {{left,tip,projectmir::paper::EdgeRef{0,1}},
         {tip,down,std::nullopt}},id);
    require(oblique.rewrite && oblique.rewrite->kind==ev::TransitionKind::oblique,
            "geometric oblique support change not classified");
}

void double_staircase_batches_both_chains() {
    const Polygon polygon{{{0,0},{8,0},{8,2},{3,2},{3,6},{0,6}}, {}};
    const projectmir::paper::VertexRef source{0,3};
    const ev::ExactEventCatalogue catalogue(polygon);
    const auto left=ev::sweep_exact_staircase_topology(polygon,source,catalogue,false);
    const auto right=ev::sweep_exact_staircase_topology(polygon,source,catalogue,true);
    const auto both=ev::sweep_exact_double_staircase_topology(polygon,source,catalogue);
    require(left.size()==both.size() && right.size()==both.size(),
            "double sweep omitted a directed event moment");
    bool left_changed=false,right_changed=false;
    for (std::size_t i=0; i<both.size(); ++i) {
        require(both[i].left_after==left[i].after && both[i].right_after==right[i].after,
                "batched double staircase disagrees with independently rebuilt chains");
        require(both[i].transaction.batch.certificates.size()==2,
                "left and right chains were not in one exact-time batch");
        left_changed |= both[i].left_changed;
        right_changed |= both[i].right_changed;
    }
    require(left_changed && right_changed,"double staircase did not exercise both chains");
}
} // namespace

int main() {
    exercise_merge_split_and_oblique_edits();
    double_staircase_batches_both_chains();
    expect_ordered_real_polygon_trace(
        {{{0,0},{8,0},{8,2},{3,2},{3,6},{0,6}},{}},{0,3},false);
    expect_ordered_real_polygon_trace(
        {{{-5,-3},{0,-5},{5,-3},{6,4},{1,4},{0,3},{-1,4},{-6,4}},{}},
        {0,5},true);
    std::cout << "exact polygon topology sweep tests passed\n";
}
