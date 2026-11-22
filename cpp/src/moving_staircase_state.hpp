#pragma once

// Private maintained topology and live-certificate storage. Geometry handlers
// supply guarded local ChainRewrites; this layer never rebuilds a staircase or
// enumerates polygon features. The deliberately slower EventEngine remains an
// independent transaction/reference implementation.
#include "event_engine.hpp"

#include <boost/intrusive/avltree.hpp>

#include <iterator>
#include <limits>
#include <list>

namespace projectmir::detail::events {

struct LocalUpdateWork {
    std::size_t chain_lookups{}, step_lookups{}, old_steps_visited{};
    std::size_t new_steps_validated{}, vertex_lookups{}, erased{}, inserted{};
};
struct LocalUpdateResult {
    std::vector<InstanceId> retired, created;
    LocalUpdateWork work;
};

class MovingStaircaseState {
    using VertexKey = std::pair<std::size_t, std::size_t>;
    struct StoredStep : StepSpec, boost::intrusive::avl_set_base_hook<> {
        StoredStep(const StepSpec& step) : StepSpec(step) {}
    };
    // Elements are equivalent under the storage comparator. Only positional
    // insertion is used; the meaningful order is the maintained chain order.
    // Geometry queries use an external monotone predicate, never mutable keys.
    struct Equivalent {
        bool operator()(const StoredStep&,const StoredStep&) const noexcept { return false; }
    };
    using Order = boost::intrusive::avltree<StoredStep,boost::intrusive::compare<Equivalent>>;
    using Steps = std::list<StoredStep>;
    struct Chain {
        ChainKey key;
        Steps steps;
        Order order; // Destroy/unlink the intrusive tree before its owning list.
        // Each interior extremal vertex owns the step starting at that vertex.
        std::map<VertexKey, InstanceId> tips;
    };
    struct Location { Chain* chain; Steps::iterator step; };
    static VertexKey vertex_key(const Endpoint& endpoint) {
        return {endpoint.vertex.ring, endpoint.vertex.vertex};
    }

public:
    explicit MovingStaircaseState(
        const std::map<ChainKey, std::vector<StepSpec>>& initial,
        EventAngle begin = EventAngle::begin()) : now_(std::move(begin)) {
        for (const auto& entry : initial) {
            engine_detail::validate_chain(entry.second);
            auto& chain = chains_.try_emplace(entry.first).first->second;
            chain.key = entry.first;
            for (const auto& step : entry.second) {
                chain.steps.push_back(step);
                auto it = std::prev(chain.steps.end());
                chain.order.insert_before(chain.order.end(),*it);
                engine_detail::require(index_.emplace(step.id, Location{&chain,it}).second,
                                       "duplicate initial step generation");
                if (step.first.kind == EndpointKind::vertex)
                    chain.tips.emplace(vertex_key(step.first), step.id);
                highest_generation_ = std::max(highest_generation_, step.id);
            }
        }
    }
    MovingStaircaseState(const MovingStaircaseState&) = delete;
    MovingStaircaseState& operator=(const MovingStaircaseState&) = delete;
    MovingStaircaseState(MovingStaircaseState&&) = delete;
    MovingStaircaseState& operator=(MovingStaircaseState&&) = delete;

    bool has_chain(const ChainKey& key) const { return chains_.count(key) != 0; }
    bool live(InstanceId id) const { return index_.count(id) != 0; }
    std::size_t size() const { return index_.size(); }
    std::size_t size(const ChainKey& key) const { return chains_.at(key).steps.size(); }
    const EventAngle& position() const { return now_; }
    InstanceId next_generation() const {
        if (highest_generation_ == std::numeric_limits<InstanceId>::max())
            throw std::overflow_error("step generations exhausted");
        return highest_generation_ + 1;
    }
    const StepSpec& step(InstanceId id) const { return *index_.at(id).step; }
    // Each interior extremal vertex owns its outgoing step. This lookup is
    // independent of chain traversal and remains valid until that step retires.
    std::optional<InstanceId> step_from_vertex(const ChainKey& key,paper::VertexRef vertex) const {
        const auto& tips=chains_.at(key).tips;
        const auto found=tips.find({vertex.ring,vertex.vertex});
        return found==tips.end() ? std::nullopt : std::optional<InstanceId>{found->second};
    }
    const ChainKey& owner(InstanceId id) const { return index_.at(id).chain->key; }
    InstanceId front(const ChainKey& key) const { return chains_.at(key).steps.front().id; }
    InstanceId back(const ChainKey& key) const { return chains_.at(key).steps.back().id; }
    std::optional<InstanceId> predecessor(InstanceId id) const {
        const auto& location = index_.at(id);
        if (location.step == location.chain->steps.begin()) return std::nullopt;
        return std::prev(location.step)->id;
    }
    std::optional<InstanceId> successor(InstanceId id) const {
        const auto& location = index_.at(id);
        const auto next = std::next(location.step);
        if (next == location.chain->steps.end()) return std::nullopt;
        return next->id;
    }

    // A query on the paper's ordered T: predicate must be false, then true,
    // along this one-sided chain (e.g. descending endpoint height <= query).
    // Exactly one AVL root-to-leaf path is visited, O(log n) predicates. The
    // caller supplies the directed geometry; there is no key relabelling or
    // all-step coordinate update when the orientation changes.
    template<class Predicate>
    std::optional<InstanceId> first_satisfying(const ChainKey& key,Predicate predicate,
                                               std::size_t* visited=nullptr) const {
        const auto& order=chains_.at(key).order;
        if (order.empty()) return std::nullopt;
        auto cursor=order.croot();
        std::optional<InstanceId> result;
        while (cursor) {
            if (visited) ++*visited;
            if (predicate(static_cast<const StepSpec&>(*cursor))) {
                result=cursor->id;
                cursor.go_left();
            } else cursor.go_right();
        }
        return result;
    }

    // All logical validation observes one immutable before-state, including
    // both chains. O(k log(n+k)) work/storage for k outgoing/incoming steps;
    // no full state copy, order scan, generation history or whole-chain check.
    // The AVL order index is spliced at the same stable handles; unaffected
    // nodes retain identity and only rebalancing paths are visited.
    // Invalid batches leave state unchanged. As for ordinary STL mutation,
    // allocation failure during the commit does not have a rollback guarantee.
    LocalUpdateResult apply(const EventAngle& angle,
                            const std::vector<ChainRewrite>& rewrites) {
        using engine_detail::require;
        require(!(angle < now_), "local update travels backwards in time");
        struct Prepared {
            Chain* chain;
            Steps::iterator first;
            const ChainRewrite* rewrite;
            Steps incoming;
        };
        std::vector<Prepared> prepared;
        prepared.reserve(rewrites.size());
        std::set<InstanceId> retired, created;
        std::map<ChainKey, std::set<VertexKey>> new_tips;
        LocalUpdateResult result;
        InstanceId highest = highest_generation_;
        for (const auto& rewrite : rewrites) {
            ++result.work.chain_lookups;
            const auto owner = chains_.find(rewrite.chain);
            require(owner != chains_.end(), "rewrite has unknown chain");
            auto& chain = owner->second;
            require(!rewrite.outgoing.empty() && !rewrite.incoming.empty(), "empty local rewrite");
            ++result.work.step_lookups;
            const auto first = index_.find(rewrite.outgoing.front());
            require(first != index_.end() && first->second.chain == &chain,
                    "rewrite references retired or wrong-chain generation");
            auto cursor = first->second.step;
            for (auto id : rewrite.outgoing) {
                ++result.work.old_steps_visited;
                require(cursor != chain.steps.end() && cursor->id == id,
                        "local rewrite range is not contiguous");
                require(retired.insert(id).second, "overlapping rewrites need one compound edit");
                ++cursor;
            }
            const auto last = std::prev(cursor);
            require(first->second.step->first == rewrite.incoming.front().first &&
                    last->last == rewrite.incoming.back().last,
                    "local rewrite changed its external endpoints");
            if (rewrite.kind == TransitionKind::merge)
                require(rewrite.outgoing.size() == 2 && rewrite.incoming.size() == 1,
                        "merge must replace two steps by one");
            if (rewrite.kind == TransitionKind::split)
                require(rewrite.outgoing.size() == 1 && rewrite.incoming.size() == 2,
                        "split must replace one step by two");
            if (rewrite.kind == TransitionKind::oblique) {
                require(rewrite.outgoing.size() == 1 && rewrite.incoming.size() == 1,
                        "oblique change must replace one step");
                require(first->second.step->oblique != rewrite.incoming.front().oblique,
                        "oblique event did not change its support");
            }
            for (std::size_t i = 0; i < rewrite.incoming.size(); ++i) {
                const auto& step = rewrite.incoming[i];
                ++result.work.new_steps_validated;
                require(step.id > highest_generation_ && created.insert(step.id).second,
                        "new step generation must exceed all previously used generations");
                require(step.first != step.last, "step has equal endpoints");
                if (i != 0)
                    require(rewrite.incoming[i-1].last == step.first &&
                            step.first.kind == EndpointKind::vertex,
                            "disconnected local rewrite or interior ray foot");
                if (step.first.kind == EndpointKind::vertex)
                    require(new_tips[rewrite.chain].insert(vertex_key(step.first)).second,
                            "incoming rewrites repeat an extremal vertex");
                highest = std::max(highest, step.id);
            }
            prepared.push_back({&chain, first->second.step, &rewrite, {}});
        }
        // Test changed vertex ownership only after collecting every outgoing
        // range: a simultaneous edit may legally transfer an existing vertex.
        for (const auto& entry : new_tips) {
            const auto& tips = chains_.at(entry.first).tips;
            for (const auto& vertex : entry.second) {
                ++result.work.vertex_lookups;
                const auto found = tips.find(vertex);
                require(found == tips.end() || retired.count(found->second),
                        "local rewrite repeats an unaffected extremal vertex");
            }
        }
        result.retired.reserve(retired.size());
        result.created.reserve(created.size());
        for (auto& edit : prepared)
            edit.incoming.assign(edit.rewrite->incoming.begin(), edit.rewrite->incoming.end());

        // No logical failure remains beyond this point. Erase vertex ownership
        // for all edits before inserting replacements, so order is irrelevant.
        for (const auto& edit : prepared) {
            auto cursor = edit.first;
            for (std::size_t i = 0; i < edit.rewrite->outgoing.size(); ++i, ++cursor)
                if (cursor->first.kind == EndpointKind::vertex)
                    edit.chain->tips.erase(vertex_key(cursor->first));
        }
        for (auto& edit : prepared) {
            for (auto it = edit.incoming.begin(); it != edit.incoming.end(); ++it) {
                index_.emplace(it->id, Location{edit.chain,it});
                edit.chain->order.insert_before(edit.chain->order.iterator_to(*edit.first),*it);
                if (it->first.kind == EndpointKind::vertex)
                    edit.chain->tips.emplace(vertex_key(it->first), it->id);
                result.created.push_back(it->id);
                ++result.work.inserted;
            }
            edit.chain->steps.splice(edit.first, edit.incoming);
            auto cursor = edit.first;
            for (auto id : edit.rewrite->outgoing) {
                index_.erase(id);
                edit.chain->order.erase(edit.chain->order.iterator_to(*cursor));
                cursor = edit.chain->steps.erase(cursor);
                result.retired.push_back(id);
                ++result.work.erased;
            }
        }
        highest_generation_ = highest;
        now_ = angle;
        return result;
    }

private:
    std::map<ChainKey, Chain> chains_;
    std::map<InstanceId, Location> index_;
    InstanceId highest_generation_{};
    EventAngle now_;
};

struct LiveQueueStatistics {
    std::size_t scheduled{}, cancelled{}, popped{}, stale{}, peak_size{};
    std::size_t dependency_links{}, dependency_visits{};
};

class LiveCertificateQueue {
    using Bucket = std::map<CertificateId, EventCertificate>;
    using Times = std::map<EventAngle, Bucket>;
    using Slot = std::pair<InstanceId, CertificateKind>;
    struct Location { Times::iterator time; Bucket::iterator certificate; Slot slot; };

public:
    explicit LiveCertificateQueue(MovingStaircaseState& state)
        : state_(state), now_(state.position()) {}
    LiveCertificateQueue(const LiveCertificateQueue&) = delete;
    LiveCertificateQueue& operator=(const LiveCertificateQueue&) = delete;

    std::size_t size() const { return index_.size(); }
    bool empty() const { return index_.empty(); }
    const LiveQueueStatistics& statistics() const { return stats_; }
    const EventAngle& position() const { return now_; }
    std::optional<EventAngle> next_angle() const {
        if (pending_.empty()) return std::nullopt;
        return pending_.begin()->first;
    }
    std::optional<EventBatch> next_batch() const {
        if (pending_.empty()) return std::nullopt;
        const auto& first = *pending_.begin();
        EventBatch result{first.first,{}};
        result.certificates.reserve(first.second.size());
        for (const auto& entry : first.second) result.certificates.push_back(entry.second);
        return result;
    }
    bool contains(CertificateId id) const { return index_.count(id) != 0; }

    // One live certificate per (owner generation, kind). The first dependency
    // identifies that owner; other dependencies are generation witnesses.
    // CUT has a single special slot. Replacing a slot deletes its old queue
    // record immediately, including all reverse links. Retired certificate IDs
    // cannot be reused; an active ID may be rescheduled in place.
    // This is a successor-certificate queue, not the source-level preseeded
    // cross-chain alignment stream from Section 4.3. That stream needs its
    // own cursor/identity independent of transient step generations.
    void schedule(EventCertificate certificate) {
        using engine_detail::require;
        switch (certificate.kind) {
            case CertificateKind::step: case CertificateKind::ray:
            case CertificateKind::alignment: case CertificateKind::visibility:
            case CertificateKind::cross_source: case CertificateKind::cut: break;
            default: throw std::invalid_argument("unknown certificate kind");
        }
        require(certificate.id != 0 &&
                (contains(certificate.id) || certificate.id > highest_certificate_),
                "certificate identity reused");
        require(!(certificate.angle < now_) && !(certificate.angle < state_.position()),
                "certificate is in the past");
        if (certificate.kind != CertificateKind::cut)
            require(state_.has_chain(certificate.owner) && !certificate.dependencies.empty(),
                    "geometric certificate needs an owner and live witnesses");
        else require(certificate.dependencies.empty(), "cut certificate cannot own step witnesses");
        std::set<InstanceId> dependencies;
        for (auto id : certificate.dependencies)
            require(state_.live(id) && dependencies.insert(id).second,
                    "certificate has stale or duplicate dependency");
        if (!certificate.dependencies.empty()) {
            const auto& owner = state_.owner(certificate.dependencies.front());
            require(owner.source == certificate.owner.source && owner.right == certificate.owner.right,
                    "certificate owner differs from its first dependency's chain");
        }
        const Slot slot{certificate.dependencies.empty() ? 0 : certificate.dependencies.front(),
                        certificate.kind};
        const auto previous = slots_.find(slot);
        const auto displaced = previous == slots_.end() ? 0 : previous->second;
        cancel(certificate.id);
        if (displaced != certificate.id) cancel(displaced);
        const auto id = certificate.id;
        auto time = pending_.try_emplace(certificate.angle).first;
        auto entry = time->second.emplace(id, std::move(certificate)).first;
        index_.emplace(id, Location{time,entry,slot});
        slots_.emplace(slot,id);
        for (auto dependency : entry->second.dependencies) {
            dependents_[dependency].insert(id);
            ++stats_.dependency_links;
        }
        highest_certificate_ = std::max(highest_certificate_,id);
        ++stats_.scheduled;
        stats_.peak_size = std::max(stats_.peak_size,size());
    }

    bool cancel(CertificateId id) {
        const auto found = index_.find(id);
        if (found == index_.end()) return false;
        const auto location = found->second;
        for (auto dependency : location.certificate->second.dependencies) {
            ++stats_.dependency_visits;
            const auto refs = dependents_.find(dependency);
            refs->second.erase(id);
            if (refs->second.empty()) dependents_.erase(refs);
            --stats_.dependency_links;
        }
        slots_.erase(location.slot);
        location.time->second.erase(location.certificate);
        if (location.time->second.empty()) pending_.erase(location.time);
        index_.erase(found);
        ++stats_.cancelled;
        return true;
    }
    void cancel_dependencies(const std::vector<InstanceId>& generations) {
        for (auto generation : generations) {
            for (;;) {
                const auto found = dependents_.find(generation);
                if (found == dependents_.end()) break;
                cancel(*found->second.begin());
            }
        }
    }

    // Mutate active topology through this wrapper so retired generations also
    // retire every owned or dependent certificate, maintaining O(n) live slots.
    // There is no queue scan or stale-event catalogue. Same-time closure is the
    // caller's responsibility: schedule/pop again before advancing the angle.
    LocalUpdateResult apply(const EventAngle& angle,
                            const std::vector<ChainRewrite>& rewrites) {
        engine_detail::require(!(angle < now_), "queue update travels backwards");
        engine_detail::require(pending_.empty() || !(pending_.begin()->first < angle),
                               "topology update skipped a pending event");
        auto result = state_.apply(angle, rewrites);
        cancel_dependencies(result.retired);
        now_ = angle;
        return result;
    }

    std::optional<EventBatch> pop_next() {
        while (!pending_.empty()) {
            const auto angle = pending_.begin()->first;
            EventBatch result{angle,{}};
            result.certificates.reserve(pending_.begin()->second.size());
            while (!pending_.empty() && pending_.begin()->first == angle) {
                const auto& certificate = pending_.begin()->second.begin()->second;
                const auto id = certificate.id;
                bool valid = !(angle < state_.position());
                for (auto dependency : certificate.dependencies) {
                    ++stats_.dependency_visits;
                    valid = state_.live(dependency) && valid;
                }
                if (valid) result.certificates.push_back(certificate);
                else ++stats_.stale;
                cancel(id);
            }
            if (!result.certificates.empty()) {
                now_ = angle;
                stats_.popped += result.certificates.size();
                return result;
            }
        }
        return std::nullopt;
    }

private:
    MovingStaircaseState& state_;
    EventAngle now_;
    Times pending_;
    std::map<CertificateId,Location> index_;
    std::map<Slot,CertificateId> slots_;
    std::map<InstanceId,std::set<CertificateId>> dependents_;
    CertificateId highest_certificate_{};
    LiveQueueStatistics stats_;
};

} // namespace projectmir::detail::events
