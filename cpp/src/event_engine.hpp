#pragma once

// SHARED TYPES + EXPERIMENTAL REFERENCE TRANSACTIONS (docs/staircase-code-map.md).
// Step/rewrite/certificate records and validation helpers below are necessary
// to the maintained path. EventEngine itself is the vector-based reference;
// AutonomousStaircaseSweep uses MovingStaircaseState/LiveCertificateQueue,
// not this class's registered-certificate closure or family histories.
// Private, staged implementation of the event transaction/lifetime contract.
// This consumes geometrically guarded certificates; it does not discover the
// paper's complete C/L/visibility event catalogue or generate rectangles.
#include "event_angle.hpp"
#include "projectmir/paper_structures.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace projectmir::detail::events {

using InstanceId = std::uint64_t;
using CertificateId = std::uint64_t;
using FamilyId = std::uint64_t;

struct ChainKey {
    paper::VertexRef source;
    bool right{};
    friend bool operator<(const ChainKey& a, const ChainKey& b) {
        return std::tie(a.source.ring, a.source.vertex, a.right) <
               std::tie(b.source.ring, b.source.vertex, b.right);
    }
};

enum class EndpointKind { left_foot, vertex, down_foot };
struct Endpoint {
    EndpointKind kind{EndpointKind::vertex};
    paper::VertexRef vertex{};
    // Extremal polygon vertices include convex boundary turns; only reflex
    // extremal vertices are tips in the paper's terminology.
    static Endpoint at_vertex(paper::VertexRef vertex) { return {EndpointKind::vertex, vertex}; }
    static Endpoint left() { return {EndpointKind::left_foot, {}}; }
    static Endpoint down() { return {EndpointKind::down_foot, {}}; }
    friend bool operator==(const Endpoint& a, const Endpoint& b) {
        return a.kind == b.kind && (a.kind != EndpointKind::vertex || a.vertex == b.vertex);
    }
    friend bool operator!=(const Endpoint& a, const Endpoint& b) { return !(a == b); }
};

struct StepSpec {
    InstanceId id{};
    Endpoint first, last;
    std::optional<paper::EdgeRef> oblique;
};

enum class RelationKind { opposite_tip, visible_edge, ray_foot_edge, oblique_overlap };
struct RelationSpec {
    InstanceId id{};
    ChainKey chain;
    RelationKind kind{};
    std::vector<paper::VertexRef> vertices;
    std::vector<paper::EdgeRef> edges;
    std::vector<InstanceId> dependencies; // Live step generations, not other relations.
};

// A vector deliberately permits two witnesses on one rectangle feature.
struct DirectedContact {
    bool side{};
    unsigned feature{}; // BL,BR,TR,TL or bottom,right,top,left
    bool polygon_vertex{};
    std::size_t ring{}, index{};
};
struct FamilySpec {
    FamilyId id{}; // Stable determining-family identity, reusable after a gap.
    std::vector<InstanceId> dependencies;
    std::vector<DirectedContact> contacts;
};
struct ActiveFamily {
    FamilySpec spec;
    EventAngle begin;
};
struct ClosedFamily {
    FamilySpec spec;
    EventAngle begin, end;
    bool event_only{};
};

struct EventState {
    std::map<ChainKey, std::vector<StepSpec>> chains;
    std::map<InstanceId, RelationSpec> relations;
    std::map<InstanceId, EventAngle> born;
    std::set<InstanceId> used; // Instance generations are never reused.
    std::map<FamilyId, ActiveFamily> families;

    bool live(InstanceId id) const { return born.count(id) != 0; }
};

enum class TransitionKind { merge, split, oblique, endpoint, ray, compound };
struct ChainRewrite {
    ChainKey chain;
    TransitionKind kind{};
    std::vector<InstanceId> outgoing; // One contiguous range in the BEFORE chain.
    std::vector<StepSpec> incoming;
};
enum class CertificateKind { step, ray, alignment, visibility, cross_source, cut };
struct EventCertificate {
    CertificateId id{};
    EventAngle angle;
    CertificateKind kind{};
    ChainKey owner;
    std::vector<InstanceId> dependencies;
};
struct BatchPlan {
    std::vector<CertificateId> derived; // Registered, possibly deferred same-time certificates.
    std::vector<ChainRewrite> chains;
    std::vector<InstanceId> retire_relations;
    std::vector<RelationSpec> create_relations;
    std::vector<FamilySpec> open_families;
    std::vector<FamilySpec> event_only;
    // Witness instances that exist only at the event, never in either limit.
    std::vector<InstanceId> boundary_instances;
};
struct EventBatch {
    EventAngle angle;
    std::vector<EventCertificate> certificates;
};
struct BatchResult {
    EventBatch batch;
    std::vector<ClosedFamily> closed;
    std::vector<InstanceId> retired, created;
    std::size_t closure_passes{};
    std::size_t stale_certificates{};
};

namespace engine_detail {
inline void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
inline void validate_chain(const std::vector<StepSpec>& chain) {
    require(!chain.empty(), "event chain must contain its endpoint step");
    require(chain.front().first == Endpoint::left() && chain.back().last == Endpoint::down(),
            "event chain must run from local left foot to local down foot");
    std::set<std::pair<std::size_t, std::size_t>> vertices;
    for (std::size_t i = 0; i < chain.size(); ++i) {
        const auto& step = chain[i];
        require(step.id != 0 && step.first != step.last, "invalid step identity or endpoints");
        if (i != 0) {
            require(chain[i-1].last == step.first, "disconnected event chain");
            require(step.first.kind == EndpointKind::vertex, "ray foot in chain interior");
            require(vertices.emplace(step.first.vertex.ring, step.first.vertex.vertex).second,
                    "repeated extremal vertex in chain");
        }
    }
}
inline void add_instance(EventState& state, InstanceId id, const EventAngle& angle) {
    require(id != 0 && state.used.insert(id).second, "step/relation instance generation reused");
    state.born.emplace(id, angle);
}
inline void validate_family(const FamilySpec& family) {
    require(family.id != 0 && !family.dependencies.empty() && !family.contacts.empty(),
            "family needs identity, contacts and dependencies");
    for (const auto& contact : family.contacts) {
        require(contact.feature < 4, "rectangle contact feature out of range");
        require(!contact.side || contact.polygon_vertex, "side contact must reference a polygon vertex");
    }
    std::set<InstanceId> unique(family.dependencies.begin(), family.dependencies.end());
    require(unique.size() == family.dependencies.size(), "repeated family dependency");
}
inline void validate_relation(const EventState& state, const RelationSpec& relation) {
    require(relation.id != 0 && state.chains.count(relation.chain) != 0 && !relation.dependencies.empty(),
            "relation needs an owner chain and supporting step instances");
    for (auto id : relation.dependencies)
        require(state.live(id) && state.relations.count(id) == 0,
                "relation dependency must be a live step instance");
}
inline void open_family(EventState& state, const FamilySpec& family, const EventAngle& angle) {
    validate_family(family);
    for (auto dependency : family.dependencies)
        require(state.live(dependency), "family references a retired or unknown instance");
    require(state.families.emplace(family.id, ActiveFamily{family, angle}).second,
            "family is already active");
}
} // namespace engine_detail

// Chains and relations are geometrically validated by the caller. This checks
// combinatorial consistency and initializes independent production histories.
inline EventState initial_event_state(
    const EventAngle& begin,
    std::map<ChainKey, std::vector<StepSpec>> chains,
    const std::vector<RelationSpec>& relations = {},
    const std::vector<FamilySpec>& families = {}) {
    EventState state;
    state.chains = std::move(chains);
    for (const auto& item : state.chains) {
        engine_detail::validate_chain(item.second);
        for (const auto& step : item.second) engine_detail::add_instance(state, step.id, begin);
    }
    for (const auto& relation : relations) {
        engine_detail::validate_relation(state, relation);
        engine_detail::add_instance(state, relation.id, begin);
        state.relations.emplace(relation.id, relation);
    }
    for (const auto& family : families) engine_detail::open_family(state, family, begin);
    return state;
}

// Finite registered-certificate closure: a planner can reveal deferred IDs,
// but cannot register new IDs while a transaction runs. Each extra pass must
// enlarge the batch, giving a finite bound without an iteration tolerance.
// The planner must be a pure function of the immutable before-state and batch.
class EventEngine {
public:
    using Planner = std::function<BatchPlan(const EventState&, const EventBatch&)>;

    EventEngine(EventState initial, EventAngle begin, EventAngle end)
        : state_(std::move(initial)), now_(std::move(begin)), end_(std::move(end)) {
        engine_detail::require(now_ < end_, "event engine needs a nonempty directed interval");
        std::set<InstanceId> live;
        for (const auto& chain : state_.chains) {
            engine_detail::validate_chain(chain.second);
            for (const auto& step : chain.second)
                engine_detail::require(live.insert(step.id).second, "duplicate live instance");
        }
        for (const auto& relation : state_.relations) {
            engine_detail::validate_relation(state_, relation.second);
            engine_detail::require(relation.first == relation.second.id &&
                                   state_.chains.count(relation.second.chain) != 0 &&
                                   live.insert(relation.first).second, "invalid initial relation");
        }
        engine_detail::require(live.size() == state_.born.size(), "initial live/history mismatch");
        for (auto id : live)
            engine_detail::require(state_.live(id) && state_.used.count(id), "missing initial generation");
        for (const auto& instance : state_.born)
            engine_detail::require(instance.second == now_, "production histories must start at begin");
        for (const auto& family : state_.families) {
            engine_detail::validate_family(family.second.spec);
            engine_detail::require(family.first == family.second.spec.id, "initial family identity mismatch");
            for (auto id : family.second.spec.dependencies)
                engine_detail::require(state_.live(id), "initial family dependency is not live");
            engine_detail::require(family.second.begin == now_, "family history advanced during preparation");
        }
    }

    const EventState& state() const { return state_; }
    const EventAngle& position() const { return now_; }

    void register_certificate(EventCertificate certificate, bool scheduled = true) {
        engine_detail::require(!processing_ && !finished_, "cannot register during/after a transaction");
        engine_detail::require(certificate.id != 0, "certificate needs an identity");
        if (certificate.kind != CertificateKind::cut)
            engine_detail::require(state_.chains.count(certificate.owner) != 0 &&
                                   !certificate.dependencies.empty(),
                                   "geometric certificate needs an owner and live-generation witnesses");
        engine_detail::require(!(certificate.angle < now_) && !(end_ < certificate.angle),
                               "certificate outside remaining directed interval");
        engine_detail::require(!advanced_ || now_ < certificate.angle,
                               "same-time event must join the open batch, not arrive after commit");
        for (auto id : certificate.dependencies)
            engine_detail::require(state_.live(id), "certificate dependency is unknown or already retired");
        const auto id = certificate.id;
        engine_detail::require(catalog_.emplace(id, certificate).second, "certificate identity reused");
        if (scheduled) pending_[certificate.angle].push_back(id);
    }

    std::optional<BatchResult> advance(const Planner& planner) {
        engine_detail::require(!processing_ && !finished_, "event engine already processing or finished");
        struct ProcessingGuard {
            bool& flag;
            explicit ProcessingGuard(bool& value) : flag(value) { flag = true; }
            ~ProcessingGuard() { flag = false; }
        } guard(processing_);
        auto pending = pending_; // Queue and geometry commit together, or neither does.
        std::size_t stale = 0;
        std::set<CertificateId> batch_ids;
        std::optional<EventAngle> angle;
        while (!pending.empty() && batch_ids.empty()) {
            const auto first = pending.begin();
            angle = first->first;
            for (auto id : first->second) {
                if (valid(catalog_.at(id))) batch_ids.insert(id);
                else ++stale;
            }
            pending.erase(first);
        }
        if (batch_ids.empty()) {
            pending_ = std::move(pending); // Only stale certificates were discarded.
            return std::nullopt;
        }
        EventBatch batch{*angle, {}};
        BatchPlan plan;
        std::size_t passes = 0;
        for (;;) {
            batch.certificates.clear();
            for (auto id : batch_ids) batch.certificates.push_back(catalog_.at(id));
            plan = planner(state_, batch);
            ++passes;
            bool grew = false;
            for (auto id : plan.derived) {
                const auto found = catalog_.find(id);
                engine_detail::require(found != catalog_.end(), "derived certificate was not registered");
                engine_detail::require(found->second.angle == batch.angle,
                                       "derived certificate belongs to a different event time");
                if (valid(found->second)) grew = batch_ids.insert(id).second || grew;
            }
            if (!grew) break;
        }
        BatchResult result{batch, {}, {}, {}, passes, stale};
        EventState staged = state_;
        apply(staged, plan, result);
        state_ = std::move(staged);
        pending_ = std::move(pending);
        for (auto id : batch_ids) consumed_.insert(id);
        now_ = batch.angle;
        advanced_ = true;
        return result;
    }

    // Terminal CUT. Geometric events at the cut must be processed first.
    std::vector<ClosedFamily> finish() {
        engine_detail::require(!processing_ && !finished_, "event engine already processing or finished");
        for (const auto& entry : pending_) for (auto id : entry.second)
            engine_detail::require(!valid(catalog_.at(id)), "unprocessed geometric event before terminal cut");
        std::vector<ClosedFamily> closed;
        for (const auto& item : state_.families)
            closed.push_back({item.second.spec, item.second.begin, end_, false});
        state_.families.clear();
        pending_.clear();
        now_ = end_;
        finished_ = true;
        return closed;
    }

private:
    bool valid(const EventCertificate& certificate) const {
        if (consumed_.count(certificate.id)) return false;
        return std::all_of(certificate.dependencies.begin(), certificate.dependencies.end(),
                          [&](auto id) { return state_.live(id); });
    }

    void apply(EventState& staged, const BatchPlan& plan, BatchResult& result) const {
        using engine_detail::require;
        const auto& angle = result.batch.angle;
        struct Located { std::size_t begin, end; const ChainRewrite* rewrite; };
        std::map<ChainKey, std::vector<Located>> edits;
        for (const auto& rewrite : plan.chains) {
            const auto original = state_.chains.find(rewrite.chain);
            require(original != state_.chains.end(), "rewrite has unknown chain");
            const auto& chain = original->second;
            require(!rewrite.outgoing.empty() && !rewrite.incoming.empty(), "empty chain rewrite");
            const auto first = std::find_if(chain.begin(), chain.end(), [&](const StepSpec& step) {
                return step.id == rewrite.outgoing.front();
            });
            require(first != chain.end(), "rewrite references retired step");
            const std::size_t start = static_cast<std::size_t>(first-chain.begin());
            require(rewrite.outgoing.size() <= chain.size()-start, "rewrite extends past chain");
            for (std::size_t i = 0; i < rewrite.outgoing.size(); ++i)
                require(chain[start+i].id == rewrite.outgoing[i], "rewrite range is not contiguous");
            const auto stop = start + rewrite.outgoing.size();
            require(chain[start].first == rewrite.incoming.front().first &&
                    chain[stop-1].last == rewrite.incoming.back().last,
                    "rewrite changed its external extremal endpoints");
            if (rewrite.kind == TransitionKind::merge)
                require(rewrite.outgoing.size() == 2 && rewrite.incoming.size() == 1,
                        "merge must replace two steps by one");
            if (rewrite.kind == TransitionKind::split)
                require(rewrite.outgoing.size() == 1 && rewrite.incoming.size() == 2,
                        "split must replace one step by two");
            if (rewrite.kind == TransitionKind::oblique) {
                require(rewrite.outgoing.size() == 1 && rewrite.incoming.size() == 1,
                        "oblique change must replace one step");
                require(!(chain[start].oblique == rewrite.incoming.front().oblique),
                        "oblique event did not change its support");
            }
            edits[rewrite.chain].push_back({start, stop, &rewrite});
        }
        for (auto& entry : edits) {
            auto& ranges = entry.second;
            std::sort(ranges.begin(), ranges.end(), [](const Located& a, const Located& b) {
                return a.begin < b.begin;
            });
            const auto& original = state_.chains.at(entry.first);
            std::vector<StepSpec> replacement;
            std::size_t cursor = 0;
            for (const auto& range : ranges) {
                require(range.begin >= cursor, "overlapping edits need one compound batch rewrite");
                replacement.insert(replacement.end(), original.begin()+cursor, original.begin()+range.begin);
                for (auto id : range.rewrite->outgoing) {
                    staged.born.erase(id);
                    result.retired.push_back(id);
                }
                for (const auto& step : range.rewrite->incoming) {
                    engine_detail::add_instance(staged, step.id, angle);
                    replacement.push_back(step);
                    result.created.push_back(step.id);
                }
                cursor = range.end;
            }
            replacement.insert(replacement.end(), original.begin()+cursor, original.end());
            engine_detail::validate_chain(replacement);
            staged.chains.at(entry.first) = std::move(replacement);
        }
        for (auto id : plan.retire_relations) {
            require(staged.relations.erase(id) == 1, "retiring unknown/repeated relation");
            staged.born.erase(id);
            result.retired.push_back(id);
        }
        // A relation cannot outlive its supporting step generations, even if
        // a handler forgot to explicitly list it among the retiring relations.
        for (auto it = staged.relations.begin(); it != staged.relations.end();) {
            const auto& dependencies = it->second.dependencies;
            const bool lost_support = std::any_of(dependencies.begin(), dependencies.end(),
                                                  [&](auto id) { return !staged.live(id); });
            if (!lost_support) { ++it; continue; }
            staged.born.erase(it->first);
            result.retired.push_back(it->first);
            it = staged.relations.erase(it);
        }
        for (const auto& relation : plan.create_relations) {
            engine_detail::validate_relation(staged, relation);
            engine_detail::add_instance(staged, relation.id, angle);
            staged.relations.emplace(relation.id, relation);
            result.created.push_back(relation.id);
        }
        for (auto it = staged.families.begin(); it != staged.families.end();) {
            const auto& family = it->second;
            const bool retired = std::any_of(family.spec.dependencies.begin(), family.spec.dependencies.end(),
                                            [&](auto id) { return !staged.live(id); });
            if (!retired) { ++it; continue; }
            result.closed.push_back({family.spec, family.begin, angle, false});
            it = staged.families.erase(it);
        }
        std::set<InstanceId> boundary;
        for (auto id : plan.boundary_instances) {
            require(id != 0 && staged.used.insert(id).second, "boundary instance generation reused");
            boundary.insert(id);
        }
        std::set<FamilyId> point_families;
        for (const auto& family : plan.event_only) {
            engine_detail::validate_family(family);
            require(point_families.insert(family.id).second, "duplicate event-only family");
            for (auto id : family.dependencies)
                require(state_.live(id) || staged.live(id) || boundary.count(id),
                        "event-only family lost its before/after/boundary witness");
            result.closed.push_back({family, angle, angle, true});
        }
        for (const auto& family : plan.open_families)
            engine_detail::open_family(staged, family, angle);
    }

    EventState state_;
    EventAngle now_, end_;
    std::map<CertificateId, EventCertificate> catalog_;
    std::map<EventAngle, std::vector<CertificateId>> pending_;
    std::set<CertificateId> consumed_;
    bool processing_{}, advanced_{}, finished_{};
};

} // namespace projectmir::detail::events
