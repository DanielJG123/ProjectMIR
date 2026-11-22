#pragma once

// EXPERIMENTAL AUDIT, not the maintained engine (docs/staircase-code-map.md).
// Experimental geometric bridge: rebuild exact rational staircases on both
// sides of each catalogue moment, then commit their step-topology difference
// atomically. This is deliberately a slow audit sweep, not the paper's
// maintained C/L priority queues or the production rectangle candidate path.
#include "event_engine.hpp"
#include "exact_event_catalogue.hpp"

#include <functional>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace projectmir::detail::events {

struct TopologyEdit {
    std::optional<ChainRewrite> rewrite;
    InstanceId next_id;
};

inline TopologyEdit topology_edit(ChainKey owner,
                                  const std::vector<StepSpec>& before,
                                  const std::vector<StepTopology>& after,
                                  InstanceId next_id) {
    auto matches = [](const StepSpec& a, const StepTopology& b) {
        return StepTopology{a.first,a.last,a.oblique}==b;
    };
    std::size_t prefix=0;
    while (prefix<before.size() && prefix<after.size() &&
           matches(before[prefix],after[prefix])) ++prefix;
    std::size_t suffix=0;
    while (suffix<before.size()-prefix && suffix<after.size()-prefix &&
           matches(before[before.size()-suffix-1],after[after.size()-suffix-1])) ++suffix;
    if (prefix==before.size() && prefix==after.size()) return {std::nullopt,next_id};
    const std::size_t old_end=before.size()-suffix,new_end=after.size()-suffix;
    if (prefix==old_end || prefix==new_end)
        throw std::logic_error("step topology edit has an empty side");
    ChainRewrite rewrite;
    rewrite.chain=owner;
    const std::size_t out_count=old_end-prefix,in_count=new_end-prefix;
    rewrite.kind=out_count==2 && in_count==1 ? TransitionKind::merge :
                 out_count==1 && in_count==2 ? TransitionKind::split :
                 out_count==1 && in_count==1 ? TransitionKind::oblique :
                 TransitionKind::compound;
    for (std::size_t i=prefix; i<old_end; ++i)
        rewrite.outgoing.push_back(before[i].id);
    for (std::size_t i=prefix; i<new_end; ++i)
        rewrite.incoming.push_back({next_id++,after[i].first,after[i].last,after[i].oblique});
    // Only a genuine support replacement gets the stricter oblique tag.
    if (rewrite.kind==TransitionKind::oblique &&
        before[prefix].oblique==after[prefix].oblique)
        rewrite.kind=TransitionKind::compound;
    return {std::move(rewrite),next_id};
}

struct GeometricTopologyEvent {
    EventAngle angle;
    std::size_t possibility_count{};
    bool changed{};
    std::vector<StepTopology> after;
    BatchResult transaction;
};

struct GeometricDoubleEvent {
    EventAngle angle;
    std::size_t possibility_count{};
    std::vector<StepTopology> left_after, right_after;
    bool left_changed{}, right_changed{};
    BatchResult transaction;
};

// Both directed staircases of one reflex source share ONE event transaction.
// In particular, coincident left/right rewrites see the same immutable
// before-state. Cross-staircase determining relations can be added to the
// BatchPlan once their geometric guards and lifetime rules are implemented.
inline std::vector<GeometricDoubleEvent> sweep_exact_double_staircase_topology(
    const Polygon& polygon, paper::VertexRef source,
    const ExactEventCatalogue& catalogue) {
    const auto& moments=catalogue.moments();
    if (moments.size()<2) return {};
    const ChainKey left_key{source,false}, right_key{source,true};
    auto topology_at = [&](std::size_t cell, bool right) {
        const auto& begin=moments[cell];
        const auto& end=moments[cell+1];
        const auto t=rational_chart_between(begin.angle,end.angle);
        const unsigned quadrant=(begin.angle.quadrant()+(right ? 1u : 0u))%4;
        return step_topology(exact_staircase(polygon,source,quadrant,t));
    };
    InstanceId next_id=1;
    auto initial_left=instantiate_steps(topology_at(0,false),next_id);
    auto initial_right=instantiate_steps(topology_at(0,true),next_id);
    EventEngine engine(initial_event_state(moments.front().angle,
        {{left_key,initial_left},{right_key,initial_right}}),
        moments.front().angle,moments.back().angle);
    std::vector<GeometricDoubleEvent> trace;
    trace.reserve(moments.size()-2);
    for (std::size_t i=1; i+1<moments.size(); ++i) {
        const auto left=topology_at(i,false);
        const auto right=topology_at(i,true);
        const auto& before=engine.state().chains;
        const auto left_edit=topology_edit(left_key,before.at(left_key),left,next_id);
        const auto right_edit=topology_edit(right_key,before.at(right_key),right,
                                             left_edit.next_id);
        engine.register_certificate({static_cast<CertificateId>(2*i-1),moments[i].angle,
                                     CertificateKind::step,left_key,
                                     {before.at(left_key).front().id}});
        engine.register_certificate({static_cast<CertificateId>(2*i),moments[i].angle,
                                     CertificateKind::step,right_key,
                                     {before.at(right_key).front().id}});
        const auto result=engine.advance([&](const EventState&,const EventBatch&) {
            BatchPlan plan;
            if (left_edit.rewrite) plan.chains.push_back(*left_edit.rewrite);
            if (right_edit.rewrite) plan.chains.push_back(*right_edit.rewrite);
            return plan;
        });
        if (!result || result->batch.certificates.size()!=2)
            throw std::logic_error("double-staircase event was not batched atomically");
        next_id=right_edit.next_id;
        trace.push_back({moments[i].angle,moments[i].possibilities.size(),
                         left,right,left_edit.rewrite.has_value(),
                         right_edit.rewrite.has_value(),*result});
    }
    engine.finish();
    return trace;
}

// Rebuilds O(number of catalogue cells) exact snapshots for one source.
// The catalogue is an over-approximation, so a moment with no actual chain
// change still advances as an audit probe. The source's right-hand staircase
// is obtained by passing (quadrant+1)%4 separately, not by canonicalising the
// directed orientation modulo pi/2.
inline std::vector<GeometricTopologyEvent> sweep_exact_staircase_topology(
    const Polygon& polygon, paper::VertexRef source,
    const ExactEventCatalogue& catalogue, bool right=false) {
    const auto& moments=catalogue.moments();
    if (moments.size()<2) return {};
    auto snapshot = [&](std::size_t cell) {
        const auto& begin=moments[cell];
        const auto& end=moments[cell+1];
        const ExactRational t=rational_chart_between(begin.angle,end.angle);
        const unsigned quadrant=(begin.angle.quadrant()+(right ? 1u : 0u))%4;
        return exact_staircase(polygon,source,quadrant,t);
    };
    const ChainKey owner{source,right};
    InstanceId next_id=1;
    auto initial=instantiate_steps(step_topology(snapshot(0)),next_id);
    EventEngine engine(initial_event_state(moments.front().angle,{{owner,initial}}),
                       moments.front().angle,moments.back().angle);
    std::vector<GeometricTopologyEvent> trace;
    trace.reserve(moments.size()-2);
    for (std::size_t i=1; i+1<moments.size(); ++i) {
        const auto after=step_topology(snapshot(i));
        const auto edit=topology_edit(owner,engine.state().chains.at(owner),after,next_id);
        engine.register_certificate({static_cast<CertificateId>(i),moments[i].angle,
                                     CertificateKind::step,owner,
                                     {engine.state().chains.at(owner).front().id}});
        const auto result=engine.advance([&](const EventState&,const EventBatch&) {
            BatchPlan plan;
            if (edit.rewrite) plan.chains.push_back(*edit.rewrite);
            return plan;
        });
        if (!result) throw std::logic_error("geometric probe certificate was not consumed");
        next_id=edit.next_id;
        trace.push_back({moments[i].angle,moments[i].possibilities.size(),
                         edit.rewrite.has_value(),after,*result});
    }
    engine.finish();
    return trace;
}

} // namespace projectmir::detail::events
