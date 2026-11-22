#include "../src/event_engine.hpp"

#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace projectmir::detail::events;

namespace {
// These are symbolic transaction traces. Their steps represent already guarded
// certificates, not a claim that arbitrary listed transitions occur in a
// particular polygon or that the production event catalogue is complete.
void require(bool condition, const char* message) {
    if (!condition) { std::cerr << message << '\n'; std::exit(1); }
}
template<class Exception = std::invalid_argument, class Action>
void rejects(Action action, const char* message) {
    try { action(); }
    catch (const Exception&) { return; }
    catch (...) { require(false, "unexpected exception type"); }
    require(false, message);
}

const ChainKey left{{0, 0}, false};
const ChainKey right{{0, 0}, true};
Endpoint tip(std::size_t id) { return Endpoint::at_vertex({0, id}); }
StepSpec step(InstanceId id, Endpoint first, Endpoint last) {
    return {id, first, last, std::nullopt};
}
EventAngle at(long long numerator, long long denominator = 1) {
    return EventAngle::at(0, 0,
        AlgebraicRoot::rational(ExactRational(numerator) / denominator));
}
FamilySpec family(FamilyId id, std::vector<InstanceId> dependencies) {
    return {id, std::move(dependencies), {{true, 2, true, 0, 0}}};
}
RelationSpec relation(InstanceId id, ChainKey chain, std::vector<InstanceId> dependencies) {
    return {id, chain, RelationKind::opposite_tip, {{0, 1}}, {}, std::move(dependencies)};
}
EventCertificate certificate(CertificateId id, EventAngle angle,
                             std::vector<InstanceId> dependencies,
                             ChainKey owner = left,
                             CertificateKind kind = CertificateKind::step) {
    return {id, std::move(angle), kind, owner, std::move(dependencies)};
}
EventState single(const EventAngle& begin = EventAngle::begin()) {
    return initial_event_state(begin,
        {{left, {step(1, Endpoint::left(), Endpoint::down())}}}, {}, {family(100, {1})});
}
std::vector<InstanceId> chain_ids(const EventState& state, const ChainKey& key = left) {
    std::vector<InstanceId> result;
    for (const auto& item : state.chains.at(key)) result.push_back(item.id);
    return result;
}
std::vector<CertificateId> certificate_ids(const EventBatch& batch) {
    std::vector<CertificateId> result;
    for (const auto& item : batch.certificates) result.push_back(item.id);
    return result;
}
BatchPlan no_changes(const EventState&, const EventBatch&) { return {}; }
const ClosedFamily& closed_family(const std::vector<ClosedFamily>& closed, FamilyId id) {
    for (const auto& item : closed) if (item.spec.id == id) return item;
    require(false, "expected closed family is absent");
    throw std::logic_error("unreachable");
}

void exact_batching() {
    EventEngine engine(single(), EventAngle::begin(), EventAngle::cut(0, 1));
    const ExactRational tiny = ExactRational(1) / ExactRational(ExactInteger(1) << 1024);
    const auto near = EventAngle::at(0, 0, AlgebraicRoot::rational(1 + tiny));
    const auto irrational = EventAngle::at(0, 0,
        AlgebraicRoot::quadratic(1, 0, -2, RootBranch::upper));
    engine.register_certificate(certificate(4, EventAngle::at(0, 0,
        AlgebraicRoot::quadratic(-3, 0, 6, RootBranch::upper)), {1}));
    engine.register_certificate(certificate(3, irrational, {1}));
    engine.register_certificate(certificate(2, near, {1}));
    engine.register_certificate(certificate(1, at(1), {1}));

    const auto first = engine.advance(no_changes);
    require(first && first->batch.angle == at(1) && certificate_ids(first->batch) == std::vector<CertificateId>{1},
            "earliest exact rational event must be its own batch");
    const auto second = engine.advance(no_changes);
    require(second && second->batch.angle == near && certificate_ids(second->batch) == std::vector<CertificateId>{2},
            "arbitrarily close distinct event must not merge");
    const auto third = engine.advance(no_changes);
    require(third && third->batch.angle == irrational &&
            certificate_ids(third->batch) == std::vector<CertificateId>({3, 4}),
            "independent algebraically equal certificates must share one batch");
    require(!engine.advance(no_changes), "each scheduled certificate is consumed once");
    const auto closed = engine.finish();
    require(closed.size() == 1 && closed.front().begin == EventAngle::begin() &&
            closed.front().end == EventAngle::cut(0, 1), "unaffected family survives intervening batches");
}

void automatic_dependency_retirement() {
    auto initial = initial_event_state(EventAngle::begin(), {
        {left, {step(1, Endpoint::left(), tip(1)), step(2, tip(1), tip(2)), step(3, tip(2), Endpoint::down())}},
        {right, {step(4, Endpoint::left(), tip(3)), step(5, tip(3), Endpoint::down())}}},
        {relation(10, left, {2, 4})}, {family(100, {10}), family(101, {2}), family(200, {4})});
    EventEngine engine(std::move(initial), EventAngle::begin(), EventAngle::cut(0, 1));
    engine.register_certificate(certificate(1, at(1, 4), {2}));
    engine.register_certificate(certificate(2, at(1, 2), {2}));
    engine.register_certificate(certificate(3, at(1, 2), {10}, left, CertificateKind::alignment));
    engine.register_certificate(certificate(4, at(3, 4), {4}, right));

    const auto merged = engine.advance([](const EventState& before, const EventBatch&) {
        require(before.live(2) && before.live(10), "planner sees old step and dependent relation");
        BatchPlan plan;
        plan.chains.push_back({left, TransitionKind::merge, {1, 2}, {step(6, Endpoint::left(), tip(2))}});
        // Deliberately omit retire_relations: generation loss must propagate.
        return plan;
    });
    require(merged && chain_ids(engine.state()) == std::vector<InstanceId>({6, 3}), "merge retains ordered untouched suffix");
    require(!engine.state().live(2) && !engine.state().live(10) && engine.state().relations.empty(),
            "retired step automatically invalidates its supported relation");
    require(merged->closed.size() == 2 && closed_family(merged->closed, 100).end == at(1, 4) &&
            closed_family(merged->closed, 101).end == at(1, 4), "direct and transitive families close at loss event");
    require(engine.state().families.count(200) == 1, "independent chain family must stay active");
    const auto next = engine.advance(no_changes);
    require(next && next->stale_certificates == 2 && next->batch.angle == at(3, 4),
            "step and relation certificates become stale without epsilon-time rules");
    require(certificate_ids(next->batch) == std::vector<CertificateId>{4}, "stale certificates never reach planner");
    engine.finish();
}

void ordered_chain_transactions() {
    EventEngine engine(single(), EventAngle::begin(), EventAngle::cut(0, 1));
    auto apply = [&](unsigned id, std::vector<InstanceId> dependencies, ChainRewrite rewrite) {
        engine.register_certificate(certificate(id, at(id), std::move(dependencies)));
        const auto batch = engine.advance([&](const EventState&, const EventBatch&) {
            BatchPlan plan;
            plan.chains.push_back(rewrite);
            return plan;
        });
        require(batch.has_value(), "expected chain transition batch");
    };
    apply(1, {1}, {left, TransitionKind::split, {1}, {
        step(2, Endpoint::left(), tip(1)), step(3, tip(1), Endpoint::down())}});
    require(chain_ids(engine.state()) == std::vector<InstanceId>({2, 3}), "split installs two adjacent ordered steps");
    auto oblique = step(4, Endpoint::left(), tip(1));
    oblique.oblique = projectmir::paper::EdgeRef{0, 7};
    apply(2, {2}, {left, TransitionKind::oblique, {2}, {oblique}});
    require(engine.state().chains.at(left).front().oblique == projectmir::paper::EdgeRef{0, 7},
            "hinge-to-oblique change installs support and a new generation");
    require(!engine.state().live(2) && engine.state().born.at(4) == at(2), "oblique replacement resets lifetime");
    apply(3, {4, 3}, {left, TransitionKind::ray, {4, 3}, {
        step(5, Endpoint::left(), tip(2)), step(6, tip(2), tip(3)), step(7, tip(3), Endpoint::down())}});
    require(chain_ids(engine.state()) == std::vector<InstanceId>({5, 6, 7}), "ray batch installs every induced shift");
    apply(4, {5, 6, 7}, {left, TransitionKind::compound, {5, 6, 7}, {
        step(8, Endpoint::left(), tip(4)), step(9, tip(4), Endpoint::down())}});
    require(chain_ids(engine.state()) == std::vector<InstanceId>({8, 9}), "compound edit replaces one contiguous before-state range");
    apply(5, {8, 9}, {left, TransitionKind::merge, {8, 9}, {step(10, Endpoint::left(), Endpoint::down())}});
    require(chain_ids(engine.state()) == std::vector<InstanceId>{10}, "merge can restore a single endpoint step");
    require(engine.state().used.size() == 10 && engine.state().born.size() == 1,
            "retired generations remain forbidden even after topology returns");
    engine.finish();
}

void rollback_and_retry() {
    EventEngine engine(single(), EventAngle::begin(), EventAngle::cut(0, 1));
    engine.register_certificate(certificate(1, at(1), {1}));
    rejects([&] {
        engine.advance([](const EventState&, const EventBatch&) {
            BatchPlan plan;
            plan.chains.push_back({left, TransitionKind::compound, {1}, {step(2, Endpoint::left(), Endpoint::down())}});
            plan.open_families.push_back(family(200, {999})); // Fails after staged chain edits.
            return plan;
        });
    }, "unknown family dependency must reject transaction");
    require(engine.position() == EventAngle::begin() && chain_ids(engine.state()) == std::vector<InstanceId>{1},
            "failed application rolls back chain and event position");
    require(engine.state().families.count(100) && !engine.state().used.count(2),
            "failed application rolls back closures and consumed generations");
    const auto retried = engine.advance([](const EventState&, const EventBatch&) {
        BatchPlan plan;
        plan.chains.push_back({left, TransitionKind::compound, {1}, {step(2, Endpoint::left(), Endpoint::down())}});
        plan.open_families.push_back(family(100, {2}));
        return plan;
    });
    require(retried && certificate_ids(retried->batch) == std::vector<CertificateId>{1},
            "failed application must not consume the queued certificate");
    require(retried->closed.size() == 1 && retried->closed.front().begin == EventAngle::begin() &&
            engine.state().families.at(100).begin == at(1), "retry closes old family before reopening identity");
    engine.register_certificate(certificate(2, at(2), {2}));
    rejects<std::runtime_error>([&] {
        engine.advance([](const EventState&, const EventBatch&) -> BatchPlan { throw std::runtime_error("planner failure"); });
    }, "planner failure must propagate without commit");
    require(engine.position() == at(1), "throwing planner cannot advance event time");
    require(engine.advance(no_changes)->batch.angle == at(2), "processing guard permits retry after planner exception");
    engine.finish();
}

void simultaneous_disjoint_rewrites() {
    auto initial = initial_event_state(EventAngle::begin(), {{left, {
        step(1, Endpoint::left(), tip(1)), step(2, tip(1), tip(2)), step(3, tip(2), Endpoint::down())}}});
    EventEngine engine(std::move(initial), EventAngle::begin(), EventAngle::cut(0, 1));
    engine.register_certificate(certificate(1, at(1), {1, 3}));
    auto first = step(4, Endpoint::left(), tip(1));
    first.oblique = projectmir::paper::EdgeRef{0, 8};
    auto last = step(5, tip(2), Endpoint::down());
    last.oblique = projectmir::paper::EdgeRef{0, 9};
    engine.advance([&](const EventState&, const EventBatch&) {
        BatchPlan plan;
        // The application order is deliberately reversed. Both ranges are
        // located in the same immutable chain, not a partially edited chain.
        plan.chains = {{left, TransitionKind::oblique, {3}, {last}},
                       {left, TransitionKind::oblique, {1}, {first}}};
        return plan;
    });
    require(chain_ids(engine.state()) == std::vector<InstanceId>({4, 2, 5}) && engine.state().born.at(2) == EventAngle::begin(),
            "disjoint simultaneous edits preserve chain order and untouched step history");
    engine.register_certificate(certificate(2, at(2), {4, 5}));
    rejects([&] {
        engine.advance([](const EventState&, const EventBatch&) {
            BatchPlan plan;
            plan.chains.push_back({left, TransitionKind::merge, {4, 5},
                                   {step(6, Endpoint::left(), Endpoint::down())}});
            return plan;
        });
    }, "noncontiguous outgoing range must not silently delete its intervening step");
    require(chain_ids(engine.state()) == std::vector<InstanceId>({4, 2, 5}) && engine.position() == at(1),
            "noncontiguous rewrite rejection rolls back the whole batch");
    engine.advance(no_changes);
    engine.finish();
}

void deferred_old_state_closure() {
    auto initial = initial_event_state(EventAngle::begin(), {
        {left, {step(1, Endpoint::left(), Endpoint::down())}},
        {right, {step(2, Endpoint::left(), Endpoint::down())}}},
        {relation(10, right, {2})}, {family(100, {1}), family(101, {10})});
    EventEngine engine(std::move(initial), EventAngle::begin(), EventAngle::cut(0, 1));
    engine.register_certificate(certificate(1, at(1), {1}));
    engine.register_certificate(certificate(2, at(1), {10}, right, CertificateKind::cross_source), false);
    unsigned calls = 0;
    const auto result = engine.advance([&](const EventState& before, const EventBatch& batch) {
        ++calls;
        require(before.live(1) && before.live(2) && before.live(10) && !before.live(3),
                "every fixed-point pass sees immutable before-state");
        require(before.families.size() == 2, "same-time discovery cannot close families prematurely");
        BatchPlan plan;
        plan.derived = {2};
        plan.chains.push_back({left, TransitionKind::compound, {1}, {step(3, Endpoint::left(), Endpoint::down())}});
        if (batch.certificates.size() == 1) return plan;
        plan.chains.push_back({right, TransitionKind::ray, {2}, {step(4, Endpoint::left(), Endpoint::down())}});
        plan.create_relations.push_back(relation(11, right, {4}));
        plan.open_families = {family(100, {3}), family(101, {11})};
        plan.boundary_instances = {90};
        auto boundary = family(999, {1, 4, 10, 11, 90});
        boundary.contacts.push_back({true, 2, true, 0, 8});
        plan.event_only.push_back(boundary);
        return plan;
    });
    require(result && calls == 2 && result->closure_passes == 2 && result->batch.certificates.size() == 2,
            "deferred certificate enlarges and closes the exact-time batch before commit");
    require(result->closed.size() == 3 && closed_family(result->closed, 101).end == at(1),
            "newly discovered retiring dependencies still close old-state family");
    const auto& boundary = closed_family(result->closed, 999);
    require(boundary.event_only && boundary.begin == at(1) && boundary.end == at(1) && boundary.spec.contacts.size() == 2,
            "zero-duration candidates preserve repeated-side contact witnesses");
    require(engine.state().used.count(90) && !engine.state().live(90),
            "event-only witness is consumed but never lives in either open interval");
    require(engine.state().families.at(100).begin == at(1) && engine.state().families.at(101).begin == at(1),
            "right-limit families start only after batch closure");
    require(!engine.advance(no_changes), "derived certificate is not processed twice");
    engine.finish();
}

void family_gaps_and_terminal_cut() {
    auto initial = initial_event_state(EventAngle::begin(),
        {{left, {step(1, Endpoint::left(), Endpoint::down())}}},
        {relation(10, left, {1})}, {family(100, {10})});
    EventEngine engine(std::move(initial), EventAngle::begin(), EventAngle::cut(0, 1));
    engine.register_certificate(certificate(1, at(1), {10}));
    const auto first = engine.advance([](const EventState&, const EventBatch&) {
        BatchPlan plan;
        plan.retire_relations = {10};
        return plan;
    });
    require(first && first->closed.size() == 1 && engine.state().families.empty(), "family disappears with relation");
    engine.register_certificate(certificate(2, at(2), {1}));
    engine.advance([](const EventState&, const EventBatch&) {
        BatchPlan plan;
        plan.create_relations.push_back(relation(11, left, {1}));
        plan.open_families.push_back(family(100, {11}));
        return plan;
    });
    const auto end = EventAngle::cut(0, 1);
    engine.register_certificate(certificate(3, end, {1}));
    rejects([&] { engine.finish(); }, "terminal geometric event must run before terminal flush");
    require(engine.position() == at(2), "rejected finish leaves histories unchanged");
    engine.advance([](const EventState&, const EventBatch&) {
        BatchPlan plan;
        plan.open_families.push_back(family(200, {1}));
        return plan;
    });
    const auto closed = engine.finish();
    require(closed.size() == 2 && closed_family(closed, 100).begin == at(2) && closed_family(closed, 100).end == end,
            "reappearing family must not span its infeasible gap");
    require(closed_family(closed, 200).begin == end && closed_family(closed, 200).end == end,
            "terminal zero-duration family is not discarded");
    require(engine.position() == end && engine.state().families.empty(), "terminal cut flushes active histories");
    rejects([&] { engine.finish(); }, "cannot finish twice");
    rejects([&] { engine.advance(no_changes); }, "cannot advance after terminal commit");
    rejects([&] { engine.register_certificate(certificate(4, end, {1})); }, "cannot register after terminal commit");
}

void directed_chart_order() {
    const auto begin = EventAngle::cut(-1, 3);
    EventEngine engine(single(begin), begin, EventAngle::begin(1));
    engine.register_certificate(certificate(2, EventAngle::cut(0, 1), {1}));
    engine.register_certificate(certificate(1, EventAngle::begin(), {1}));
    const auto first = engine.advance(no_changes);
    const auto second = engine.advance(no_changes);
    require(first && second && first->batch.angle == EventAngle::begin() && second->batch.angle == EventAngle::cut(0, 1),
            "equal local coordinates in different directed quarters are separate events");
    const auto closed = engine.finish();
    require(closed.front().begin == begin && closed.front().end == EventAngle::begin(1),
            "lifetime records unwrapped negative and positive laps");
}

void rejected_inputs_and_plans() {
    const auto begin = EventAngle::begin();
    const auto end = EventAngle::cut(0, 1);
    rejects([&] { EventEngine invalid(single(), begin, begin); }, "zero-duration engine interval rejected");
    rejects([&] {
        initial_event_state(begin, {{left, {step(1, Endpoint::left(), tip(1)), step(2, tip(2), Endpoint::down())}}});
    }, "disconnected chain rejected");
    rejects([&] {
        initial_event_state(begin, {{left, {step(1, Endpoint::left(), Endpoint::down())}}},
                            {relation(10, left, {1}), relation(11, left, {10})});
    }, "relations cannot depend on other relations");
    auto bad_family = family(100, {1});
    bad_family.contacts.clear();
    rejects([&] {
        initial_event_state(begin, {{left, {step(1, Endpoint::left(), Endpoint::down())}}}, {}, {bad_family});
    }, "empty family contact list rejected");
    auto advanced_history = single();
    advanced_history.born.at(1) = at(1);
    rejects([&] { EventEngine invalid(advanced_history, begin, end); }, "preparation cannot advance production histories");
    auto forged_relation = single();
    forged_relation.relations.emplace(0, relation(0, left, {1}));
    forged_relation.born.emplace(0, begin);
    forged_relation.used.insert(0);
    rejects([&] { EventEngine invalid(forged_relation, begin, end); }, "manually built state cannot bypass zero-generation rejection");

    EventEngine engine(single(), begin, end);
    rejects([&] { engine.register_certificate(certificate(1, at(1), {})); }, "geometric event needs supporting generations");
    rejects([&] { engine.register_certificate(certificate(1, at(1), {999})); }, "unknown certificate generation rejected");
    rejects([&] { engine.register_certificate(certificate(1, at(1), {1}, {{0, 99}, false})); }, "unknown certificate owner rejected");
    rejects([&] { engine.register_certificate(certificate(1, EventAngle::cut(-1, 3), {1})); }, "past event rejected");
    rejects([&] { engine.register_certificate(certificate(1, EventAngle::cut(0, 2), {1})); }, "event after terminal cut rejected");
    engine.register_certificate(certificate(1, at(1), {1}));
    rejects([&] { engine.register_certificate(certificate(1, at(2), {1})); }, "certificate identity cannot be reused");
    auto rejected_plan = [&](BatchPlan plan, const char* message) {
        rejects([&] { engine.advance([&](const EventState&, const EventBatch&) { return plan; }); }, message);
        require(engine.position() == begin && chain_ids(engine.state()) == std::vector<InstanceId>{1},
                "every invalid plan leaves transaction retryable");
    };
    BatchPlan reused;
    reused.chains.push_back({left, TransitionKind::compound, {1}, {step(1, Endpoint::left(), Endpoint::down())}});
    rejected_plan(reused, "step generation cannot be reused");
    BatchPlan wrong_merge;
    wrong_merge.chains.push_back({left, TransitionKind::merge, {1}, {step(2, Endpoint::left(), Endpoint::down())}});
    rejected_plan(wrong_merge, "merge cardinality must be two to one");
    BatchPlan unchanged_oblique;
    unchanged_oblique.chains.push_back({left, TransitionKind::oblique, {1}, {step(2, Endpoint::left(), Endpoint::down())}});
    rejected_plan(unchanged_oblique, "oblique transition must change support");
    BatchPlan overlap;
    overlap.chains = {
        {left, TransitionKind::compound, {1}, {step(2, Endpoint::left(), Endpoint::down())}},
        {left, TransitionKind::compound, {1}, {step(3, Endpoint::left(), Endpoint::down())}}};
    rejected_plan(overlap, "overlapping rewrites must use one compound transaction");
    BatchPlan unknown_boundary;
    unknown_boundary.event_only.push_back(family(999, {999}));
    rejected_plan(unknown_boundary, "event-only witness must exist before, after or at boundary");
    BatchPlan unknown_derived;
    unknown_derived.derived = {999};
    rejected_plan(unknown_derived, "derived event must already be registered");
    engine.register_certificate(certificate(2, at(2), {1}), false);
    BatchPlan wrong_time;
    wrong_time.derived = {2};
    rejected_plan(wrong_time, "derived event must have the same exact time");
    rejects([&] {
        engine.advance([&](const EventState&, const EventBatch&) {
            engine.register_certificate(certificate(3, at(3), {1}));
            return BatchPlan{};
        });
    }, "certificate registration during transaction forbidden");
    require(engine.advance(no_changes).has_value(), "valid retry succeeds after all rejected plans");
    rejects([&] { engine.register_certificate(certificate(4, at(1), {1})); }, "same-time event cannot arrive after commit");
    engine.finish();
}
}

int main() {
    exact_batching();
    automatic_dependency_retirement();
    ordered_chain_transactions();
    rollback_and_retry();
    simultaneous_disjoint_rewrites();
    deferred_old_state_closure();
    family_gaps_and_terminal_cut();
    directed_chart_order();
    rejected_inputs_and_plans();
    std::cout << "symbolic event-engine transaction tests passed\n";
}
