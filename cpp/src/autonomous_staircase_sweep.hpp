#pragma once

// NECESSARY / EXPERIMENTAL: the maintained moving-staircase integration owner.
// Scoped topology coverage: docs/staircase-completeness.md.
// Dependencies and pending rectangle integration: docs/staircase-code-map.md.
// Not the floating-point visualisation snapshots in paper_structures.cpp or the
// reference reconstruction sweep in exact_topology_sweep.hpp.
// Automatically discover, apply and replace local
// staircase certificates through source-active intervals. No MIR optimization.
// Discovery queries fixed-pair maps and certifies ACTIVE steps against features;
// it does not enumerate rectangles,
// build the global audit catalogue, or reconstruct whole frontiers after startup.
#include "exact_staircase.hpp"
#include "endpoint_event_index.hpp"
#include "ray_step_events.hpp"
#include "two_foot_step_events.hpp"
#include "germ_staircase.hpp"
#include "source_active_intervals.hpp"
#include "compound_step_events.hpp"
#include "double_staircase_events.hpp"
#include "fixed_step_event_index.hpp"

#include <memory>
#include <functional>
#include <string>
#include <type_traits>
#include <variant>

namespace projectmir::detail::events {

struct SweepContact {
    ChainKey chain;
    InstanceId step;
    EventAngle angle;
    std::string reason; // Contact-only when unresolved==false; never silently discarded.
    bool unresolved{};
    std::optional<paper::VertexRef> vertex;
    std::optional<paper::EdgeRef> edge;
    std::optional<RayFootKind> foot;
    bool repair{}; // Live-step validity failure: use the complete compound patch.
};
using SweepEvent=std::variant<InteriorStepEvent,EndpointStepEvent,EndpointVertexEvent,EndpointSplitEvent,
                              DownRayShiftEvent,LeftRayShiftEvent,SweepContact,TwoFootStepEvent,StepVertexContactEvent>;
struct AutonomousSweepWork {
    std::size_t initial_frontier_builds{}, discoveries{}, equations{}, roots{}, containment_queries{};
    std::size_t endpoint_indices{}, batches{}, retired_steps{}, created_steps{}, helper_builds{};
    std::size_t compound_patches{}, compound_old_steps{}, compound_edges{};
    std::size_t ray_patch_queries{},ray_patch_edges_tested{};
    std::size_t step_patch_queries{},step_patch_edges_tested{};
    std::size_t range_expanded_steps{},range_closure_edge_tests{};
    std::size_t completeness_checks{},completeness_repairs{};
    std::size_t ray_validation_edges_tested{};
    std::size_t closed_patches{},closed_patch_edge_tests{};
    std::size_t boundary_frontier_builds{};
    std::size_t double_staircase_pairs{};
    std::size_t visibility_regions{},fixed_step_indices{},fixed_step_moments_tested{};
};
struct SweepRayContact {
    ChainKey chain;
    RayFootKind foot;
    SourceRayMoment geometry; // Before/AT/after, including all closed-ray vertices.
};
struct OppositeStep {
    InstanceId step;
    Endpoint upper; // Upper endpoint in the source's global frame.
    bool upper_is_tip{}; // f(t)'s side-contact role requires a reflex tip.
};
struct AutonomousSweepTrace {
    EventAngle angle;
    std::vector<SweepEvent> events;
    std::vector<StepSpec> retired;
    std::vector<ChainRewrite> rewrites;
    std::vector<SweepRayContact> rays;
    std::vector<ClosedStaircasePatch> closed;
    std::vector<DoubleStaircasePair> alignments;
};

struct SweepIntervalLimits {
    bool after_begin{}; // Initialize the exact right limit, including activation.
    bool before_end{};  // Close on the left limit at deactivation.
};

// Scope: a valid canonical HOLE-FREE polygon, both directed chains active in
// the source tangent interval, and a requested interval of at most one turn.
// Isolated events, connected step batches and compound ray ranges are supported.
// Regular rational initialization is the default; one-sided limits
// support source_active_intervals() and exact activation/deactivation cuts.
// The scoped first-change argument is in docs/staircase-completeness.md.
// Conservative validity certificates supplement guarded paper queries.
// Moving-foot hinge events use exact cubic keys and finite/visibility guards.
//
// One initial static construction per chain; ordinary changes use local kernels.
// Each live step owns at most one next-event slot. Only replacement steps and
// their immediate neighbors are rediscovered. Cached fixed-pair discovery,
// scanning endpoint discovery, active-step certificates and containment
// is deliberately slower than the paper's C/L binary queries; NO paper sweep
// complexity or complete rectangle-coverage claim is made for this slice.
class AutonomousStaircaseSweep {
    struct Pending { EventAngle angle; std::vector<SweepEvent> events; };
    struct Scheduled { CertificateId id; Pending pending; };
public:
    AutonomousStaircaseSweep(Polygon polygon,paper::VertexRef source,EventAngle begin,EventAngle end,
                             SweepIntervalLimits limits={})
        : polygon_(std::move(polygon)),source_(source),end_(std::move(end)),
          left_(polygon_,source,RayFootKind::left),down_(polygon_,source,RayFootKind::down),
          double_events_(polygon_,left_),limits_(limits) {
        if (!polygon_.holes.empty()) throw std::invalid_argument("autonomous integration slice currently requires a hole-free polygon");
        if ((!limits_.after_begin && !begin.coordinate().is_rational()) || !(begin<end_) || begin.shifted_quarters(4)<end_)
            throw std::invalid_argument("autonomous sweep requires a rational begin and an increasing interval of at most one turn");
        interior_detail::supported(source_locally_supports_rectangle(polygon_,source_,begin,true),
                                   "initial orientation is outside the source tangent interval");
        std::map<ChainKey,std::vector<StepSpec>> initial;
        InstanceId next=1;
        for (bool right:{false,true}) {
            const ChainKey chain{source,right};
            for (const auto* rays:{&left_,&down_}) {
                if (!limits_.after_begin && rays->at_angle(begin,right))
                    throw UnresolvedStepEvent("initial orientation must not be a source-ray contact");
                interior_detail::supported(rays->side_at(begin,true,right).active,
                                            "initial double staircase is not active");
            }
            const auto local=right ? begin.shifted_quarters(1) : begin;
            const auto topology=limits_.after_begin ? initial_staircase_after(polygon_,source,
                *left_.side_at(begin,true,right).edge,*down_.side_at(begin,true,right).edge,local) :
                step_topology(exact_staircase(polygon_,source,local.quadrant(),local.coordinate().rational_value()));
            initial.emplace(chain,instantiate_steps(topology,next));
            ++work_.initial_frontier_builds;
        }
        state_=std::make_unique<MovingStaircaseState>(initial,begin);
        queue_=std::make_unique<LiveCertificateQueue>(*state_);
        for (const auto& chain:initial) for (const auto& step:chain.second) {
            auto pending=discover(chain.first,step,begin,!limits_.after_begin);
            if (pending && pending->angle==begin)
                throw UnresolvedStepEvent("initial orientation is a step event; choose a regular initial orientation");
            schedule(chain.first,step.id,std::move(pending));
        }
        initial_closed_=closed_boundary(begin);
    }

    const MovingStaircaseState& state() const { return *state_; }
    const std::vector<AutonomousSweepTrace>& trace() const { return trace_; }
    const AutonomousSweepWork& work() const { return work_; }
    const LiveQueueStatistics& queue_statistics() const { return queue_->statistics(); }
    std::optional<EventAngle> next_angle() const {
        if (finished_) return std::nullopt;
        const auto structural=queue_->next_angle();
        const auto alignment=next_double_event(structural);
        return alignment ? std::optional<EventAngle>{alignment->angle} : structural;
    }
    bool finished() const { return finished_; }
    const std::vector<ClosedStaircasePatch>& initial_closed() const { return initial_closed_; }
    const std::vector<ClosedStaircasePatch>& terminal_closed() const { return terminal_closed_; }

    // Section 4.4: the opposite step at a left tip's height. Its chain order
    // is monotone in global Y (right-local X). Exact germs choose the proper
    // side at an alignment; no orientation perturbation or chain scan.
    // The current topology must represent the requested side. Query outgoing
    // structural relations before commit; alignment-only events retain both.
    std::optional<OppositeStep> f(paper::VertexRef tip,bool after=true,std::size_t* visited=nullptr) const {
        if (!double_events_.is_tip(tip) || !state_->step_from_vertex({source_,false},tip))
            throw std::invalid_argument("f query requires a live left-chain reflex tip");
        const auto angle=state_->position();
        const auto target=ray_shift_detail::local_point(interior_detail::vertex(polygon_,tip),angle,after).y;
        const auto source_y=ray_shift_detail::local_point(interior_detail::vertex(polygon_,source_),angle,after).y;
        const auto found=state_->first_satisfying({source_,true},[&](const StepSpec& step) {
            return step.last==Endpoint::down() ? source_y>target :
                ray_shift_detail::local_point(interior_detail::vertex(polygon_,step.last.vertex),angle,after).y>target;
        },visited);
        if (!found) return std::nullopt;
        const auto upper=state_->step(*found).last;
        return OppositeStep{*found,upper,upper.kind==EndpointKind::vertex && double_events_.is_tip(upper.vertex)};
    }

    // Also available at activation/deactivation or caller-imposed boundaries,
    // which are not ordinary open-interval batches. These are exact closed
    // rays, not a reconstruction of the staircase or its rectangle families.
    std::vector<SweepRayContact> ray_contacts_at(const EventAngle& angle) const {
        std::vector<SweepRayContact> result;
        for (bool right:{false,true}) for (const auto* rays:{&left_,&down_})
            if (auto moment=rays->at_angle(angle,right))
                result.push_back({{source_,right},rays->foot(),std::move(*moment)});
        return result;
    }

    // Peek -> plan ALL witnesses -> prepare replacement discoveries -> commit.
    // Unsupported geometry leaves topology, generations and pending batch intact.
    // Contact-only batches are retained in the trace, but generate no rectangles.
    // Optional rectangle consumers evaluate outgoing families against this
    // immutable before-state, after geometric planning and before any commit.
    // The terminal notification flushes caller-clipped lifetimes too. Throwing
    // from the callback leaves topology and the pending batch unchanged.
    using BeforeCommit = std::function<void(const AutonomousSweepTrace&,bool terminal)>;
    bool advance(const BeforeCommit& before_commit={}) {
        if (finished_) return false;
        auto batch=queue_->next_batch();
        const auto alignment=next_double_event(batch ? std::optional<EventAngle>{batch->angle} : std::nullopt);
        if (alignment && (!batch || alignment->angle<batch->angle)) batch=EventBatch{alignment->angle,{}};
        if (!batch) {
            auto closed=closed_boundary(end_);
            if (before_commit) before_commit(AutonomousSweepTrace{end_,{},{},{},{},closed,{}},true);
            queue_->apply(end_,{});
            terminal_closed_=std::move(closed); finished_=true; return false;
        }
        AutonomousSweepTrace record{batch->angle,{},{},{},{},{},{}};
        if (alignment && alignment->angle==batch->angle) record.alignments=alignment->pairs;
        // Retain each (chain,foot) once, even when several step certificates
        // witness the same ray contact. The two local roles of the shared
        // physical down ray remain distinct.
        record.rays=ray_contacts_at(batch->angle);
        auto generation=state_->next_generation();
        std::set<InstanceId> retired,refresh;
        std::map<InstanceId,std::pair<ChainKey,StepSpec>> replacements;
        std::size_t helpers=0,patches=0,patch_steps=0,patch_edges=0,ray_queries=0,ray_edges=0,ray_validation=0;
        std::size_t step_queries=0,step_edges=0;
        std::size_t range_added=0,range_tests=0;
        auto feasible=[&](const ChainRewrite& rewrite) {
            const auto l=left_.side_at(batch->angle,true,rewrite.chain.right);
            const auto d=down_.side_at(batch->angle,true,rewrite.chain.right);
            interior_detail::supported(l.active && d.active && l.edge && d.edge,"proposal has inactive feet");
            return compound_detail::ray_proposal_feasible(polygon_,rewrite,batch->angle,*l.edge,*d.edge,ray_validation);
        };
        auto isolated=[&](const SweepEvent& item)->std::optional<ChainRewrite> {
            return std::visit([&](const auto& event)->std::optional<ChainRewrite> {
                using T=std::decay_t<decltype(event)>;
                if constexpr (std::is_same_v<T,InteriorStepEvent>) {
                    const auto next=state_->successor(event.step);
                    if (event.kind==InteriorEventKind::merge && next && state_->step(*next).last==Endpoint::down())
                        return plan_terminal_merge(polygon_,*state_,event,generation);
                    return plan_interior_step_event(polygon_,*state_,event,generation);
                }
                else if constexpr (std::is_same_v<T,EndpointStepEvent>)
                    return plan_endpoint_step_event(polygon_,*state_,event,generation);
                else if constexpr (std::is_same_v<T,EndpointVertexEvent>)
                    return plan_endpoint_vertex_event(polygon_,*state_,event,generation);
                else if constexpr (std::is_same_v<T,EndpointSplitEvent>)
                    return plan_endpoint_split_event(polygon_,*state_,event,generation);
                else if constexpr (std::is_same_v<T,TwoFootStepEvent>)
                    return plan_two_foot_step_event(polygon_,*state_,event,generation);
                else if constexpr (std::is_same_v<T,DownRayShiftEvent>)
                    return plan_down_ray_shift(polygon_,*state_,down_,event,generation).rewrite;
                else if constexpr (std::is_same_v<T,LeftRayShiftEvent>) {
                    const auto plan=plan_left_ray_shift(polygon_,*state_,left_,event,generation);
                    helpers+=plan.work.helper_builds;
                    return plan.rewrite;
                } else if constexpr (std::is_same_v<T,SweepContact>) {
                    if (event.unresolved) throw UnresolvedStepEvent(event.reason);
                    return std::nullopt;
                } else throw UnresolvedStepEvent("corner requires the local compound planner");
            },item);
        };
        auto append=[&](const std::optional<ChainRewrite>& rewrite) {
            if (!rewrite) return;
            for (const auto id:rewrite->outgoing) {
                interior_detail::supported(retired.insert(id).second,"overlapping event rewrites require a compound planner");
                record.retired.push_back(state_->step(id));
            }
            if (const auto id=state_->predecessor(rewrite->outgoing.front())) refresh.insert(*id);
            if (const auto id=state_->successor(rewrite->outgoing.back())) refresh.insert(*id);
            for (const auto& step:rewrite->incoming) {
                if (step.id==std::numeric_limits<InstanceId>::max()) throw std::overflow_error("sweep generations exhausted");
                generation=step.id+1;
                replacements.emplace(step.id,std::make_pair(rewrite->chain,step));
            }
            record.rewrites.push_back(*rewrite);
        };
        // Bundle by intersecting BEFORE ranges, not by certificate arrival or
        // event kind. A merge and a split on its disappearing neighbor belong
        // to the same transaction. Contact-only witnesses remain in the trace.
        struct Request {
            std::size_t event;
            CompoundStepWitness witness;
            bool ray{};
            bool expanded{};
        };
        std::vector<Request> requests;
        std::map<std::pair<ChainKey,bool>,std::size_t> ray_requests;
        for (const auto& certificate:batch->certificates) {
            const auto owner=certificate.dependencies.front();
            refresh.insert(owner);
            for (const auto& item:scheduled_.at(owner).pending.events) {
                record.events.push_back(item);
                Request request{record.events.size()-1,{state_->owner(owner),{owner},{},{}},{}};
                bool structural=true;
                std::visit([&](const auto& event) {
                    using T=std::decay_t<decltype(event)>;
                    auto neighbor=[&](std::optional<InstanceId> id,bool before) {
                        interior_detail::supported(id.has_value(),"compound change has no required neighbor");
                        if (before) request.witness.outgoing.insert(request.witness.outgoing.begin(),*id);
                        else request.witness.outgoing.push_back(*id);
                    };
                    if constexpr (std::is_same_v<T,SweepContact>) {
                        if (event.unresolved) throw UnresolvedStepEvent(event.reason);
                        structural=event.repair;
                    } else if constexpr (std::is_same_v<T,InteriorStepEvent>) {
                        if (event.kind==InteriorEventKind::merge) neighbor(state_->successor(owner),false);
                        if (event.vertex) request.witness.vertices.push_back(*event.vertex);
                        if (event.edge) request.witness.edges.push_back(*event.edge);
                    } else if constexpr (std::is_same_v<T,EndpointVertexEvent>) {
                        request.witness.vertices.push_back(event.vertex);
                        if (event.kind==EndpointVertexKind::loss)
                            neighbor(event.foot==RayFootKind::left ? state_->successor(owner) : state_->predecessor(owner),
                                     event.foot==RayFootKind::down);
                    } else if constexpr (std::is_same_v<T,EndpointSplitEvent> || std::is_same_v<T,StepVertexContactEvent>) {
                        request.witness.vertices.push_back(event.vertex);
                    } else if constexpr (std::is_same_v<T,EndpointStepEvent>) {
                        request.witness.edges.push_back(event.oblique_edge.value_or(event.foot_edge));
                    } else if constexpr (std::is_same_v<T,TwoFootStepEvent>) {
                        if (event.vertex) request.witness.vertices.push_back(*event.vertex);
                        if (event.oblique) request.witness.edges.push_back(*event.oblique);
                    } else {
                        constexpr bool left=std::is_same_v<T,LeftRayShiftEvent>;
                        const auto previous=ray_requests.emplace(std::make_pair(event.chain,left),requests.size());
                        if (!previous.second) {
                            requests[previous.first->second].witness.vertices.push_back(event.vertex);
                            structural=false;
                            return; // Retain every trace witness, collect the range only once.
                        }
                        request.ray=true;
                        request.witness.vertices.push_back(event.vertex);
                        const auto& index=left ? left_ : down_;
                        const auto after=index.side_at(batch->angle,true,event.chain.right);
                        interior_detail::supported(after.active && after.edge,"ray batch has no after support");
                        const auto local=event.chain.right ? batch->angle.shifted_quarters(1) : batch->angle;
                        const auto foot=compound_detail::foot_limit(polygon_,source_,*after.edge,local,left);
                        const auto u=algebraic_local_point(interior_detail::vertex(polygon_,source_),local);
                        // Strict limits keep every tied boundary tip inside
                        // the patch. Testing after-germ coordinates in the old
                        // search tree would not be monotone at an aligned run.
                        const auto cut=state_->first_satisfying(event.chain,[&](const StepSpec& step) {
                            if (step.last==Endpoint::down()) return true;
                            const auto p=algebraic_local_point(interior_detail::vertex(polygon_,step.last.vertex),local);
                            return left ? foot.x<p.x && p.y<u.y : p.y<=foot.y || u.x<=p.x;
                        });
                        interior_detail::supported(cut.has_value(),"ray batch has no finite changing range");
                        request.witness.outgoing.clear();
                        for (std::optional<InstanceId> id=left ? state_->front(event.chain) : *cut;
                             id;id=state_->successor(*id)) {
                            request.witness.outgoing.push_back(*id);
                            if (left && *id==*cut) break;
                        }
                    }
                },item);
                if (structural) requests.push_back(std::move(request));
            }
        }
        // A same-time change can invalidate an endpoint of another request.
        // Close each range against actual after-state feasibility first, then
        // union overlaps (including overlaps introduced by this closure).
        for (auto& request:requests) {
            const auto added=compound_detail::close_changing_range(
                polygon_,*state_,request.witness,batch->angle,range_tests);
            request.expanded=added!=0; range_added+=added;
        }
        // Union overlapping ranges in near-linear container work, including
        // transitive overlap. IDs are used only as deterministic tie breakers.
        std::vector<std::size_t> parent(requests.size());
        for (std::size_t i=0;i<parent.size();++i) parent[i]=i;
        auto root=[&](std::size_t i) { while (parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; } return i; };
        std::map<InstanceId,std::size_t> owners;
        for (std::size_t i=0;i<requests.size();++i) for (const auto id:requests[i].witness.outgoing) {
            const auto entry=owners.emplace(id,i);
            if (!entry.second) { const auto a=root(i),b=root(entry.first->second); parent[std::max(a,b)]=std::min(a,b); }
        }
        std::map<std::size_t,std::vector<std::size_t>> groups;
        for (std::size_t i=0;i<requests.size();++i) groups[root(i)].push_back(i);
        for (const auto& group:groups) {
            const auto& first=requests[group.second.front()];
            const auto* generic=std::get_if<SweepContact>(&record.events[first.event]);
            if (group.second.size()==1 && !first.expanded && !(generic && generic->repair) &&
                !std::holds_alternative<StepVertexContactEvent>(record.events[first.event])) {
                if (first.ray) {
                    // Keep the specialized isolated shift path. A tied cut or
                    // simultaneous opposite owner needs the complete ray patch
                    // below; no state has been changed by a rejected plan.
                    std::optional<ChainRewrite> rewrite;
                    try { rewrite=isolated(record.events[first.event]); }
                    catch (const UnresolvedStepEvent&) {}
                    if (rewrite) {
                        const auto l=left_.side_at(batch->angle,true,rewrite->chain.right);
                        const auto d=down_.side_at(batch->angle,true,rewrite->chain.right);
                        interior_detail::supported(l.active && d.active && l.edge && d.edge,"ray proposal has inactive feet");
                        if (compound_detail::ray_proposal_feasible(polygon_,*rewrite,batch->angle,*l.edge,*d.edge,ray_validation)) {
                            append(rewrite); continue;
                        }
                    }
                } else {
                    std::optional<ChainRewrite> rewrite;
                    try { rewrite=isolated(record.events[first.event]); }
                    catch (const UnresolvedStepEvent&) {}
                    if (rewrite && feasible(*rewrite)) { append(rewrite); continue; }
                    // A specialized proposal can omit a simultaneous support.
                    // Resolve its complete range below before committing.
                }
            }
            std::vector<InteriorStepEvent> pure;
            bool merges=true,splits=true,has_ray=false;
            CompoundStepWitness witness{first.witness.chain,{},{},{}};
            std::set<InstanceId> affected;
            for (const auto index:group.second) {
                const auto& request=requests[index];
                has_ray=has_ray || request.ray;
                affected.insert(request.witness.outgoing.begin(),request.witness.outgoing.end());
                witness.vertices.insert(witness.vertices.end(),request.witness.vertices.begin(),request.witness.vertices.end());
                witness.edges.insert(witness.edges.end(),request.witness.edges.begin(),request.witness.edges.end());
                const auto* event=std::get_if<InteriorStepEvent>(&record.events[request.event]);
                merges=merges && !request.expanded && event && event->kind==InteriorEventKind::merge;
                splits=splits && !request.expanded && event && event->kind==InteriorEventKind::split;
                if (event) pure.push_back(*event);
            }
            auto head=*affected.begin();
            for (const auto id:affected) { const auto prev=state_->predecessor(id); if (!prev || !affected.count(*prev)) { head=id; break; } }
            for (std::optional<InstanceId> id=head;id && affected.count(*id);id=state_->successor(*id)) witness.outgoing.push_back(*id);
            interior_detail::supported(witness.outgoing.size()==affected.size(),"compound ranges are disconnected");
            const auto& upper=state_->step(witness.outgoing.front());
            const auto& lower=state_->step(witness.outgoing.back());
            bool resolved=false;
            if ((merges && upper.first.kind==EndpointKind::vertex && lower.last.kind==EndpointKind::vertex) || splits) {
                try {
                    const auto rewrites=merges ? plan_interior_merge_batch(polygon_,*state_,pure,generation).rewrites :
                                                plan_interior_split_batch(polygon_,*state_,pure,generation).rewrites;
                    if (std::all_of(rewrites.begin(),rewrites.end(),feasible)) {
                        for (const auto& rewrite:rewrites) append(rewrite);
                        resolved=true;
                    }
                } catch (const UnresolvedStepEvent&) {} // Complete compound geometry owns any mixed degeneracy.
            }
            if (!resolved) {
                auto owners=[&](const SourceRayIndex& index,bool needed)->std::optional<CompoundRaySupport> {
                    if (!needed) return std::nullopt;
                    const auto before=index.side_at(batch->angle,false,witness.chain.right);
                    const auto after=index.side_at(batch->angle,true,witness.chain.right);
                    interior_detail::supported(before.active && after.active && before.edge && after.edge &&
                        (has_ray || index.stable_support(batch->angle,*after.edge,witness.chain.right)),
                        "compound step requires certified first-exit owners");
                    return CompoundRaySupport{*before.edge,*after.edge};
                };
                const auto left=owners(left_,upper.first==Endpoint::left()),down=owners(down_,lower.last==Endpoint::down());
                const auto tested=compound_detail::complete_boundary_patch(polygon_,*state_,witness,batch->angle,left,down);
                if (has_ray) { ++ray_queries; ray_edges+=tested; }
                else { ++step_queries; step_edges+=tested; }
                CompoundStepWork patch_work;
                const auto rewrite=plan_compound_step_event(polygon_,*state_,witness,batch->angle,left,down,generation,&patch_work);
                interior_detail::supported(!rewrite || feasible(*rewrite),"closed compound patch failed its after-state certificate");
                ++patches; patch_steps+=patch_work.old_steps; patch_edges+=patch_work.edges;
                append(rewrite);
            }
        }
        for (auto id:refresh) if (!retired.count(id))
            replacements.emplace(id,std::make_pair(state_->owner(id),state_->step(id)));
        // Contact-only steps participate too. Union overlapping/adjacent
        // before ranges without traversing untouched prefixes or suffixes.
        std::map<ChainKey,std::set<InstanceId>> closed_ranges;
        for (const auto& certificate:batch->certificates) {
            const auto owner=certificate.dependencies.front();
            closed_ranges[state_->owner(owner)].insert(owner);
        }
        for (const auto& request:requests)
            closed_ranges[request.witness.chain].insert(request.witness.outgoing.begin(),request.witness.outgoing.end());
        for (const auto& pair:record.alignments) if (live_double_pair(pair)) for (bool right:{false,true})
            for (const auto vertex:{pair.first,pair.second})
                if (const auto id=state_->step_from_vertex({source_,right},vertex)) {
                    closed_ranges[{source_,right}].insert(*id);
                    if (const auto previous=state_->predecessor(*id)) closed_ranges[{source_,right}].insert(*previous);
                }
        std::size_t closed_tests=0;
        for (const auto& item:closed_ranges) for (const auto id:item.second) {
            const auto previous=state_->predecessor(id);
            if (previous && item.second.count(*previous)) continue;
            std::vector<InstanceId> range;
            for (std::optional<InstanceId> next=id;next && item.second.count(*next);next=state_->successor(*next))
                range.push_back(*next);
            record.closed.push_back(closed_staircase_patch(polygon_,*state_,item.first,range,batch->angle,
                                                          left_,down_,closed_tests));
        }
        struct Prepared { ChainKey chain; InstanceId id; std::optional<Pending> pending; };
        std::vector<Prepared> prepared;
        for (const auto& item:replacements)
            prepared.push_back({item.second.first,item.first,
                discover(item.second.first,item.second.second,batch->angle,false)});
        if (before_commit) before_commit(record,false);
        queue_->apply(batch->angle,record.rewrites);
        for (auto id:retired) scheduled_.erase(id);
        for (const auto& certificate:batch->certificates) queue_->cancel(certificate.id);
        for (auto& item:prepared) schedule(item.chain,item.id,std::move(item.pending));
        ++work_.batches; work_.retired_steps+=retired.size(); work_.helper_builds+=helpers;
        work_.compound_patches+=patches; work_.compound_old_steps+=patch_steps; work_.compound_edges+=patch_edges;
        work_.ray_patch_queries+=ray_queries; work_.ray_patch_edges_tested+=ray_edges;
        work_.step_patch_queries+=step_queries; work_.step_patch_edges_tested+=step_edges;
        work_.range_expanded_steps+=range_added; work_.range_closure_edge_tests+=range_tests;
        work_.ray_validation_edges_tested+=ray_validation;
        work_.closed_patches+=record.closed.size(); work_.closed_patch_edge_tests+=closed_tests;
        work_.double_staircase_pairs+=record.alignments.size();
        for (const auto& rewrite:record.rewrites) work_.created_steps+=rewrite.incoming.size();
        trace_.push_back(std::move(record));
        return true;
    }

private:
    Polygon polygon_;
    paper::VertexRef source_;
    EventAngle end_;
    SourceRayIndex left_,down_;
    DoubleStaircaseEventIndex double_events_;
    SweepIntervalLimits limits_;
    std::unique_ptr<MovingStaircaseState> state_;
    std::unique_ptr<LiveCertificateQueue> queue_;
    std::map<InstanceId,Scheduled> scheduled_;
    std::map<std::pair<std::size_t,bool>,FixedSupportEndpointIndex> endpoints_;
    std::map<std::array<std::size_t,2>,ExactVisibilityRegion> visibility_;
    std::map<std::array<std::size_t,4>,FixedStepEventIndex> fixed_steps_;
    CertificateId certificate_{};
    AutonomousSweepWork work_;
    std::vector<AutonomousSweepTrace> trace_;
    std::vector<ClosedStaircasePatch> initial_closed_,terminal_closed_;
    bool finished_{};

    bool live_double_pair(const DoubleStaircasePair& pair) const {
        return (state_->step_from_vertex({source_,false},pair.first) && state_->step_from_vertex({source_,true},pair.second)) ||
               (state_->step_from_vertex({source_,false},pair.second) && state_->step_from_vertex({source_,true},pair.first));
    }

    // Between consecutive single-staircase events, extremal membership is fixed.
    // Retain convex endpoints too: the opposite step can change there, even
    // when its upper endpoint does not supply a reflex side contact.
    // At a structural event retain
    // every tied visible pair: an endpoint may be born or lost at that key.
    std::optional<DoubleStaircaseMoment> next_double_event(const std::optional<EventAngle>& structural) const {
        auto moment=double_events_.next_after(state_->position());
        while (moment && includes(moment->angle) && (!structural || moment->angle<=*structural)) {
            if (structural && moment->angle==*structural) return moment;
            for (const auto& pair:moment->pairs) {
                if (live_double_pair(pair)) return moment;
            }
            moment=double_events_.next_after(moment->angle);
        }
        return std::nullopt;
    }

    // Whole-chain closed geometry is constructed only at the two requested
    // interval boundaries. Interior batches materialize affected ranges only.
    // This preserves contacts at activation/deactivation that have no open
    // lifetime and therefore must not be inferred from the right/left limit.
    std::vector<ClosedStaircasePatch> closed_boundary(const EventAngle& angle) {
        std::vector<ClosedStaircasePatch> result;
        std::size_t tests=0;
        for (bool right:{false,true}) {
            const ChainKey chain{source_,right};
            std::vector<InstanceId> range;
            for (std::optional<InstanceId> id=state_->front(chain);id;id=state_->successor(*id)) range.push_back(*id);
            result.push_back(closed_staircase_patch(polygon_,*state_,chain,range,angle,left_,down_,tests));
        }
        work_.boundary_frontier_builds+=result.size(); work_.closed_patch_edge_tests+=tests;
        return result;
    }

    bool includes(const EventAngle& angle) const { return angle<end_ || (!limits_.before_end && angle==end_); }

    void schedule(ChainKey chain,InstanceId id,std::optional<Pending> pending) {
        const auto old=scheduled_.find(id);
        if (old!=scheduled_.end()) { queue_->cancel(old->second.id); scheduled_.erase(old); }
        if (!pending) return;
        if (certificate_==std::numeric_limits<CertificateId>::max()) throw std::overflow_error("sweep certificates exhausted");
        const auto certificate=++certificate_;
        queue_->schedule({certificate,pending->angle,CertificateKind::step,chain,{id}});
        scheduled_.emplace(id,Scheduled{certificate,std::move(*pending)});
    }

    // A complete active-step incidence certificate supplements the faster
    // guarded V/C/L proposals. No static staircase is constructed here.
    // See docs/staircase-completeness.md for the first-change argument.
    std::optional<Pending> discover(ChainKey chain,const StepSpec& step,const EventAngle& after,bool inclusive) {
        auto result=discover_candidates(chain,step,after,inclusive);
        using namespace germ_detail;
        auto subtract=[](const Polynomial& a,const Polynomial& b) { return add(a,b,true); };
        struct Point { Polynomial x,y,w; };
        auto point=[](const endpoint_detail::ChartPoint& p) {
            return Point{{p.x.begin(),p.x.end()},{p.y.begin(),p.y.end()},{p.w.begin(),p.w.end()}};
        };
        const auto local_after=chain.right ? after.shifted_quarters(1) : after;
        const auto l=left_.side_at(after,true,chain.right),d=down_.side_at(after,true,chain.right);
        interior_detail::supported(l.active && d.active && l.edge && d.edge,
                                   "step certificate requires active first-exit rays");
        struct Incidence { std::optional<paper::VertexRef> vertex; std::optional<paper::EdgeRef> edge; };
        std::map<EventAngle,std::vector<Incidence>> candidates;
        for (unsigned q=0;q<4;++q) {
            auto roots=[&](Polynomial polynomial,Incidence incidence={}) {
                trim(polynomial);
                if (polynomial.empty()) return; // Persistent contact: its finite endpoints still have certificates.
                ++work_.equations;
                for (const auto& root:AlgebraicRoot::real_roots(std::move(polynomial))) {
                    if (root<AlgebraicRoot::rational(0)) continue;
                    ++work_.roots;
                    auto angle=EventAngle::at(local_after.lap(),q,root);
                    if (chain.right) angle=angle.shifted_quarters(-1);
                    if (angle<after || (!inclusive && angle==after)) angle=angle.shifted_quarters(4);
                    if (includes(angle) && (!result || angle<=result->angle)) candidates[angle].push_back(incidence);
                }
            };
            std::vector<Point> vertices;
            for (const auto& v:polygon_.outer) vertices.push_back(point(endpoint_detail::chart_point(v,q)));
            const auto a=step.first==Endpoint::left() ?
                point(endpoint_detail::foot_chart_point(polygon_,source_,*l.edge,q,true)) : vertices.at(step.first.vertex.vertex);
            const auto b=step.last==Endpoint::down() ?
                point(endpoint_detail::foot_chart_point(polygon_,source_,*d.edge,q,false)) : vertices.at(step.last.vertex.vertex);
            roots(a.w); roots(b.w);
            for (std::size_t i=0;i<vertices.size();++i) {
                const auto& p=vertices[i]; const auto& e=vertices[(i+1)%vertices.size()];
                const Incidence vertex{paper::VertexRef{0,i},{}};
                for (const auto* endpoint:{&a,&b}) {
                    roots(subtract(endpoint->x,multiply(p.x,endpoint->w)),vertex);
                    roots(subtract(endpoint->y,multiply(p.y,endpoint->w)),vertex);
                }
                const auto dx=subtract(e.x,p.x),dy=subtract(e.y,p.y);
                roots(dx); roots(dy); // Support flattening, including persistent hinge contacts.
                const auto hx=subtract(a.x,multiply(p.x,a.w)),hy=subtract(b.y,multiply(p.y,b.w));
                auto hinge=subtract(multiply(multiply(dx,hy),a.w),multiply(multiply(dy,hx),b.w));
                if (step.first==Endpoint::left() && step.last==Endpoint::down()) {
                    auto divided=divide(hinge,Polynomial{1,0,1});
                    if (!divided.second.empty()) throw std::logic_error("two-foot certificate lacks the rotation norm factor");
                    hinge=std::move(divided.first);
                }
                roots(std::move(hinge),{{},paper::EdgeRef{0,i}});
            }
        }
        for (const auto& candidate:candidates) {
            const auto& angle=candidate.first;
            if (result && result->angle<angle) break;
            const auto owner_l=left_.side_at(angle,true,chain.right),owner_d=down_.side_at(angle,true,chain.right);
            // Endpoint formulas end at their primary ray event; that event is
            // already in the competing queue and owns the full ray patch.
            if ((step.first==Endpoint::left() && !left_.stable_support(angle,*l.edge,chain.right)) ||
                (step.last==Endpoint::down() && !down_.stable_support(angle,*d.edge,chain.right))) continue;
            if (!(owner_l.active && owner_d.active && owner_l.edge && owner_d.edge)) continue;
            ++work_.completeness_checks;
            std::size_t tests=0;
            const ChainRewrite proposal{chain,TransitionKind::compound,{step.id},{step}};
            const bool valid=compound_detail::ray_proposal_feasible(polygon_,proposal,angle,
                *owner_l.edge,*owner_d.edge,tests);
            bool contact=false;
            std::optional<paper::VertexRef> contact_vertex;
            std::optional<paper::EdgeRef> contact_edge;
            if (!valid) for (const auto& incidence:candidate.second) {
                if (incidence.vertex || incidence.edge) {
                    contact_vertex=incidence.vertex; contact_edge=incidence.edge; break;
                }
            }
            const auto local=chain.right ? angle.shifted_quarters(1) : angle;
            auto endpoint=[&](Endpoint e) {
                if (e.kind==EndpointKind::vertex) return algebraic_local_point(interior_detail::vertex(polygon_,e.vertex),local);
                return compound_detail::foot_limit(polygon_,source_,e==Endpoint::left() ? *l.edge : *d.edge,local,e==Endpoint::left());
            };
            // Even when both limits agree, retain a new finite contact AT the
            // event. Do not infer event-only geometry from after-state validity.
            if (valid) {
                const auto a=endpoint(step.first),b=endpoint(step.last);
                const auto u=algebraic_local_point(interior_detail::vertex(polygon_,source_),local);
                for (const auto& incidence:candidate.second) {
                    AlgebraicPoint p;
                    if (incidence.vertex) {
                        if (step.first==Endpoint::at_vertex(*incidence.vertex) || step.last==Endpoint::at_vertex(*incidence.vertex) ||
                            *incidence.vertex==source_) continue;
                        p=algebraic_local_point(interior_detail::vertex(polygon_,*incidence.vertex),local);
                        if (!(a.x<=p.x && p.x<=b.x && b.y<=p.y && p.y<=a.y)) continue;
                    } else if (incidence.edge) {
                        p={a.x,b.y};
                        const auto segment=interior_detail::edge(polygon_,*incidence.edge);
                        const auto s=algebraic_local_point(segment.first,local),t=algebraic_local_point(segment.second,local);
                        if (!(std::min(s.x,t.x)<=p.x && p.x<=std::max(s.x,t.x) &&
                              std::min(s.y,t.y)<=p.y && p.y<=std::max(s.y,t.y))) continue;
                    } else continue;
                    if (p.x<u.x && p.y<u.y && algebraic_rectangle_contained(polygon_,{local,p.x,u.x,p.y,u.y})) {
                        contact=true; contact_vertex=incidence.vertex; contact_edge=incidence.edge; break;
                    }
                }
            }
            if (valid && !contact) continue;
            if (!result || angle<result->angle) {
                result=Pending{angle,{SweepContact{chain,step.id,angle,
                    valid ? "certified event-only contact" : "active-step validity boundary",false,contact_vertex,contact_edge,{},!valid}}};
                if (!valid) ++work_.completeness_repairs;
            } else if (!valid && std::none_of(result->events.begin(),result->events.end(),[](const SweepEvent& event) {
                const auto* contact=std::get_if<SweepContact>(&event);
                return !contact || contact->repair;
            })) {
                // A coincident tangent proposal must not suppress a genuine
                // validity failure that its discovery filters did not own.
                result->events.push_back(SweepContact{chain,step.id,angle,
                    "active-step validity boundary",false,contact_vertex,contact_edge,{},true});
                ++work_.completeness_repairs;
            }
            break; // Earlier paper proposals retain their specialized handlers.
        }
        return result;
    }

    std::optional<Pending> discover_candidates(ChainKey chain,const StepSpec& step,const EventAngle& after,bool inclusive) {
        using namespace interior_detail;
        ++work_.discoveries;
        std::optional<Pending> result;
        auto retain=[&](SweepEvent event) {
            const auto angle=std::visit([](const auto& item) { return item.angle; },event);
            if (angle<after || (!inclusive && angle==after) || !includes(angle)) return;
            if (!result || angle<result->angle) result=Pending{angle,{}};
            if (result->angle==angle) result->events.push_back(std::move(event));
        };
        auto contact=[&](const EventAngle& angle,std::string reason,bool unresolved,
                         std::optional<paper::VertexRef> vertex={},
                         std::optional<paper::EdgeRef> edge={},std::optional<RayFootKind> foot={}) {
            retain(SweepContact{chain,step.id,angle,std::move(reason),unresolved,vertex,edge,foot});
        };
        auto corner=[&](const EventAngle& angle,paper::VertexRef vertex) {
            // Both incident edges/secondary rays can discover the same corner.
            // Preserve one geometric witness rather than two ordered updates.
            if (result && result->angle==angle)
                for (const auto& event:result->events)
                    if (const auto* old=std::get_if<StepVertexContactEvent>(&event);old && old->vertex==vertex) return;
            retain(StepVertexContactEvent{chain,step.id,angle,vertex});
        };
        auto local_angle=[&](const EventAngle& angle) { return chain.right ? angle.shifted_quarters(1) : angle; };
        auto at=[&](paper::VertexRef v,const EventAngle& angle) { return algebraic_local_point(vertex(polygon_,v),local_angle(angle)); };
        auto exact_vertex=[&](paper::VertexRef v) { return event_geometry::exact(vertex(polygon_,v)); };
        // Map a lap-zero local direction to its first allowed global occurrence.
        auto occurrence=[&](const EventAngle& local) {
            const auto origin=local_angle(after);
            auto angle=EventAngle::at(origin.lap(),local.quadrant(),local.coordinate());
            if (chain.right) angle=angle.shifted_quarters(-1);
            if (angle<after || (!inclusive && angle==after)) angle=angle.shifted_quarters(4);
            return angle;
        };
        auto roots=[&](auto equation,auto visit) {
            for (unsigned q=0;q<4;++q) {
                ++work_.equations;
                const auto values=nonnegative_roots(equation(q));
                for (const auto& root:values.isolated) {
                    ++work_.roots;
                    const auto angle=occurrence(EventAngle::at(0,q,root));
                    if (includes(angle)) visit(angle);
                }
            }
        };
        auto contained=[&](const EventAngle& angle,const AlgebraicPoint& corner) {
            const auto u=at(source_,angle);
            if (!(corner.x<u.x && corner.y<u.y)) return false;
            ++work_.containment_queries;
            return algebraic_rectangle_contained(polygon_,{local_angle(angle),corner.x,u.x,corner.y,u.y});
        };
        const bool has_left=step.first.kind==EndpointKind::left_foot;
        const bool has_down=step.last.kind==EndpointKind::down_foot;
        for (bool left:{true,false}) {
            if (!(left ? has_left : has_down)) continue;
            const auto& rays=left ? left_ : down_;
            const auto next=rays.next_after(after,chain.right);
            if (next && next->angle<=end_) {
                if (!next->before.active || !next->after.active)
                    contact(next->angle,"source-ray activation/deactivation requires an active-interval planner",true,{},{},rays.foot());
                else if (next->before==next->after)
                    contact(next->angle,"closed source-ray contact without ownership change",false,{},{},rays.foot());
                else if (next->vertices.empty())
                    contact(next->angle,"source-ray support change lacks a vertex witness",true,{},{},rays.foot());
                else for (const auto vertex:next->vertices) {
                    if (left) retain(LeftRayShiftEvent{chain,next->angle,vertex});
                    else retain(DownRayShiftEvent{chain,next->angle,vertex});
                }
            }
        }
        if (has_left && has_down) {
            const auto l=left_.side_at(after,true,chain.right),d=down_.side_at(after,true,chain.right);
            supported(l.active && d.active && l.edge && d.edge,"two-foot discovery requires active rays");
            (void)ray_shift_detail::moving_foot(polygon_,source_,*l.edge,local_angle(after),true,true);
            (void)ray_shift_detail::moving_foot(polygon_,source_,*d.edge,local_angle(after),false,true);
            // Triangle uLD bounded by the SAME fixed edge. No other boundary
            // can enter through that edge; all changes meet a source ray first.
            if (l.edge==d.edge && step.oblique==l.edge) return result;
            auto stable=[&](const EventAngle& angle) {
                return includes(angle) && (!result || angle<=result->angle) &&
                    left_.stable_support(angle,*l.edge,chain.right) && down_.stable_support(angle,*d.edge,chain.right);
            };
            auto feet=[&](const EventAngle& angle) {
                const auto local=local_angle(angle);
                return std::make_pair(fixed_edge_ray_foot(polygon_,source_,*l.edge,local,RayFootKind::left),
                                      fixed_edge_ray_foot(polygon_,source_,*d.edge,local,RayFootKind::down));
            };
            auto supports=[&](paper::EdgeRef ref,const EventAngle& angle,bool post) {
                return ray_shift_detail::step_support(polygon_,source_,step.first,step.last,*l.edge,*d.edge,
                                                     {ref},local_angle(angle),post)==ref;
            };
            // Entry through either secondary ray. A two-foot step has no
            // existing polygon tip to lose. Vertex/hinge corner ties become
            // compound witnesses rather than one arbitrarily chosen entry.
            for (bool left:{true,false}) for (std::size_t i=0;i<polygon_.outer.size();++i) {
                const paper::VertexRef v{0,i};
                if (v==source_) continue;
                const auto segment=edge(polygon_,left ? *l.edge : *d.edge);
                auto equation=[&](unsigned q) { return foot_vertex_equation(exact_vertex(source_),exact_vertex(v),
                    event_geometry::exact(segment.first),event_geometry::exact(segment.second),q,
                    left ? RayFootKind::left : RayFootKind::down); };
                roots([&](unsigned q) { return equation(q).numerator; },[&](const EventAngle& angle) {
                    if (!stable(angle)) return;
                    const auto f=feet(angle);
                    const auto point=at(v,angle);
                    if (!(left ? f.second.y<=point.y && point.y<f.first.y :
                                 f.first.x<=point.x && point.x<f.second.x)) return;
                    if (!contained(angle,point)) return;
                    if (inclusive && angle==after) { contact(angle,"initial two-foot vertex contact",true,v,{},left ? RayFootKind::left : RayFootKind::down); return; }
                    if ((left && point.y==f.second.y) || (!left && point.x==f.first.x)) {
                        corner(angle,v); return;
                    }
                    const auto eq=equation(local_angle(angle).quadrant());
                    const int before=side_sign(eq.numerator,local_angle(angle),false)*side_sign(eq.denominator,local_angle(angle),false);
                    const int post=side_sign(eq.numerator,local_angle(angle),true)*side_sign(eq.denominator,local_angle(angle),true);
                    if (before>0 && post<0)
                        retain(TwoFootStepEvent{chain,step.id,angle,TwoFootEventKind::vertex_entry,*l.edge,*d.edge,v,{}});
                    else if (before==post) contact(angle,"two-foot secondary-ray tangency",false,v,{},left ? RayFootKind::left : RayFootKind::down);
                });
            }
            // H=(L.x,D.y). The fixed-frame line substitution cancels the
            // redundant rotation norm and produces quadratic event keys.
            const auto left_segment=edge(polygon_,*l.edge),down_segment=edge(polygon_,*d.edge);
            for (std::size_t i=0;i<polygon_.outer.size();++i) {
                const paper::EdgeRef ref{0,i};
                if (step.oblique && step.oblique!=ref) continue;
                const auto segment=edge(polygon_,ref);
                roots([&](unsigned quadrant) { return two_foot_hinge_equation(exact_vertex(source_),
                    event_geometry::exact(left_segment.first),event_geometry::exact(left_segment.second),
                    event_geometry::exact(down_segment.first),event_geometry::exact(down_segment.second),
                    event_geometry::exact(segment.first),event_geometry::exact(segment.second),quadrant);
                },[&](const EventAngle& angle) {
                    if (!stable(angle)) return;
                    const auto f=feet(angle);
                    const AlgebraicPoint h{f.first.x,f.second.y};
                    const auto ep=algebraic_local_point(segment.first,local_angle(angle));
                    const auto eq=algebraic_local_point(segment.second,local_angle(angle));
                    if (!(ep.x<=h.x && h.x<=eq.x && eq.y<=h.y && h.y<=ep.y) || !contained(angle,h)) return;
                    if (inclusive && angle==after) { contact(angle,"initial two-foot hinge contact",true,{},ref); return; }
                    if ((ep.x==h.x && ep.y==h.y) || (eq.x==h.x && eq.y==h.y)) {
                        corner(angle,{ref.ring,(ep.x==h.x && ep.y==h.y) ? ref.edge : (ref.edge+1)%ring(polygon_,ref.ring).size()});
                        return;
                    }
                    if (ep.x==eq.x || ep.y==eq.y) {
                        for (const auto v:{paper::VertexRef{ref.ring,ref.edge},
                                          paper::VertexRef{ref.ring,(ref.edge+1)%ring(polygon_,ref.ring).size()}}) {
                            const auto point=at(v,angle);
                            if (f.first.x<=point.x && point.x<f.second.x && f.second.y<=point.y && point.y<f.first.y)
                                corner(angle,v);
                        }
                    }
                    const bool before=supports(ref,angle,false),post=supports(ref,angle,true);
                    if ((!step.oblique && !before && post) || (step.oblique==ref && before && !post))
                        retain(TwoFootStepEvent{chain,step.id,angle,post ? TwoFootEventKind::oblique_appears :
                            TwoFootEventKind::oblique_disappears,*l.edge,*d.edge,{},ref});
                    else if (before==post) contact(angle,"two-foot hinge tangency",false,{},ref);
                });
            }
            return result;
        }
        if (!has_left && !has_down) {
            const auto a_ref=step.first.vertex,b_ref=step.last.vertex;
            const auto a_exact=exact_vertex(a_ref),b_exact=exact_vertex(b_ref);
            auto region=[&](paper::VertexRef ref)->const ExactVisibilityRegion& {
                const std::array<std::size_t,2> key{ref.ring,ref.vertex};
                auto found=visibility_.find(key);
                if (found==visibility_.end()) {
                    found=visibility_.try_emplace(key,polygon_,ref).first;
                    ++work_.visibility_regions;
                }
                return found->second;
            };
            const std::array<std::size_t,4> pair{a_ref.ring,a_ref.vertex,b_ref.ring,b_ref.vertex};
            auto found=fixed_steps_.find(pair);
            if (found==fixed_steps_.end()) {
                const auto& a=region(a_ref);
                const auto& b=region(b_ref);
                found=fixed_steps_.try_emplace(pair,polygon_,a,b).first;
                ++work_.fixed_step_indices;
                work_.equations+=found->second.equations(); work_.roots+=found->second.roots();
            }
            const auto& index=found->second;
            std::vector<paper::EdgeRef> aligned_edges;
            if (step.oblique) add_support(aligned_edges,step.oblique);
            else { add_incident_supports(polygon_,a_ref,aligned_edges); add_incident_supports(polygon_,b_ref,aligned_edges); }
            auto visit=[&](const EventAngle& angle,const FixedStepWitness& witness) {
                if (witness.kind==FixedStepIncidence::merge) {
                    const auto a=at(a_ref,angle),b=at(b_ref,angle);
                    if (a.y>b.y) {
                        const auto down_owner=down_.side_at(angle,true,chain.right);
                        const auto down_edge=down_owner.edge && down_.stable_support(angle,*down_owner.edge,chain.right) ?
                            down_owner.edge : std::nullopt;
                        retain(InteriorStepEvent{chain,step.id,angle,InteriorEventKind::merge,{},{},down_edge});
                    }
                } else if (witness.kind==FixedStepIncidence::split) {
                    const auto v_ref=*witness.vertex;
                    const auto a=at(a_ref,angle),b=at(b_ref,angle),v=at(v_ref,angle);
                    if (!(a.x<v.x && v.x<b.x && b.y<a.y)) return;
                    if (step.oblique && !supports_step_on_side(polygon_,a_ref,b_ref,*step.oblique,local_angle(angle),false)) return;
                    if (horizontal_piece_begin(polygon_,step,a,b,local_angle(angle))<=v.x && contained(angle,v))
                        retain(InteriorStepEvent{chain,step.id,angle,InteriorEventKind::split,v_ref,{}});
                } else if (witness.kind==FixedStepIncidence::hinge) {
                    const auto ref=*witness.edge;
                    if (step.oblique && step.oblique!=ref) return;
                    const auto e=edge(polygon_,ref);
                    const auto local=local_angle(angle);
                    const auto a=at(a_ref,angle),b=at(b_ref,angle);
                    const auto p=algebraic_local_point(e.first,local),q=algebraic_local_point(e.second,local);
                    if (!(a.x<b.x && b.y<a.y && p.x<=a.x && a.x<=q.x && q.y<=b.y && b.y<=p.y)) return;
                    if (!contained(angle,{a.x,b.y})) return;
                    if (inclusive && angle==after) { contact(angle,"initial hinge/edge contact",true,{},ref); return; }
                    if ((p.x==a.x && p.y==b.y) || (q.x==a.x && q.y==b.y)) {
                        corner(angle,{ref.ring,(p.x==a.x && p.y==b.y) ? ref.edge : (ref.edge+1)%ring(polygon_,ref.ring).size()});
                        return;
                    }
                    if (!(p.x<a.x && a.x<q.x && q.y<b.y && b.y<p.y)) return;
                    const auto eq=hinge_edge_equation(a_exact,b_exact,event_geometry::exact(e.first),event_geometry::exact(e.second),local.quadrant());
                    const int before=side_sign(eq,local,false),post=side_sign(eq,local,true);
                    if ((!step.oblique && before>0 && post<0) || (step.oblique && before<0 && post>0))
                        retain(InteriorStepEvent{chain,step.id,angle,step.oblique ? InteriorEventKind::oblique_disappears : InteriorEventKind::oblique_appears,{},ref});
                    else if (before==post) contact(angle,"tangent hinge/edge contact",false,{},ref);
                } else {
                    const auto ref=*witness.edge;
                    if (std::find(aligned_edges.begin(),aligned_edges.end(),ref)==aligned_edges.end()) return;
                    const auto e=edge(polygon_,ref);
                    const auto local=local_angle(angle);
                    const auto a=at(a_ref,angle),b=at(b_ref,angle);
                    if (!(a.x<b.x && b.y<a.y)) return;
                    const auto p=algebraic_local_point(e.first,local),q=algebraic_local_point(e.second,local);
                    if (!(p.x<=a.x && a.x<=q.x && q.y<=b.y && b.y<=p.y)) return;
                    const bool before=supports_step_on_side(polygon_,a_ref,b_ref,ref,local,false);
                    const bool post=supports_step_on_side(polygon_,a_ref,b_ref,ref,local,true);
                    if (before==post || before!=static_cast<bool>(step.oblique)) return;
                    if (contained(angle,{a.x,b.y})) retain(InteriorStepEvent{chain,step.id,angle,
                        post ? InteriorEventKind::oblique_appears : InteriorEventKind::oblique_disappears,{},ref});
                }
            };
            const auto& moments=index.moments();
            const auto begin=index.lower_bound(local_angle(after),inclusive);
            for (std::size_t offset=0;offset<moments.size();++offset) {
                const auto& moment=moments[(begin+offset)%moments.size()];
                const auto angle=occurrence(moment.angle);
                if (!includes(angle) || (result && result->angle<angle)) break;
                ++work_.fixed_step_moments_tested;
                for (const auto& witness:moment.witnesses) visit(angle,witness);
                // ALL witnesses at the first valid angle have been processed.
                if (result) break;
            }
            return result;
        }

        const bool left=has_left;
        const auto foot=left ? RayFootKind::left : RayFootKind::down;
        const auto& rays=left ? left_ : down_;
        const auto owner=rays.side_at(after,true,chain.right);
        supported(owner.active && owner.edge.has_value(),"endpoint discovery needs an active source ray");
        const auto support=*owner.edge;
        const auto v_ref=left ? step.last.vertex : step.first.vertex;
        const auto key=std::make_pair(support.edge,left);
        auto found=endpoints_.find(key);
        if (found==endpoints_.end()) {
            found=endpoints_.try_emplace(key,polygon_,source_,support,foot,&rays).first;
            ++work_.endpoint_indices;
        }
        const auto& endpoint_index=found->second;
        auto first=inclusive ? endpoint_index.at_angle(after,chain.right) : std::nullopt;
        if (!first) first=endpoint_index.next_after(after,chain.right);
        for (auto moment=std::move(first);moment && includes(moment->angle) && (!result || moment->angle<=result->angle);
             moment=endpoint_index.next_after(moment->angle,chain.right)) {
            const auto angle=moment->angle;
            // Non-stable and boundary-foot keys belong to the independently
            // queued primary-ray batch and its exact closed frontier patch.
            if (!rays.stable_support(angle,support,chain.right)) continue;
            if (inclusive && angle==after) { contact(angle,"initial secondary-ray contact",true,{},support,foot); continue; }
            const auto local=local_angle(angle);
            const auto f=fixed_edge_ray_foot(polygon_,source_,support,local,foot),b=at(v_ref,angle);
            for (const auto& witness:moment->witnesses) {
                const auto v=at(witness.vertex,angle);
                // L records nested-ray visibility, not feasibility of the
                // rectangle anchored at this source (which may enclose a hole
                // or a boundary incursion). Keep that live-step guard here.
                if (!contained(angle,v)) continue;
                const bool loss=witness.kind==EndpointIncidenceKind::loss;
                const bool retained=witness.vertex==v_ref;
                if (!retained && (left ? v.y==b.y && v.x<b.x : v.x==b.x && v.y<b.y)) {
                    // L and V meet at the hinge. Strict open-piece tests must
                    // not discard this contact just because neither isolated
                    // entry rule owns its equality case.
                    corner(angle,witness.vertex); continue;
                }
                const bool on_piece=left ? b.x>v.x && b.y<v.y && v.y<f.y : b.x<v.x && b.y>v.y && v.x<f.x;
                if (loss ? !retained : !(on_piece || (retained && witness.kind==EndpointIncidenceKind::touch))) continue;
                if (!loss && !retained && step.oblique) {
                    const auto e=edge(polygon_,*step.oblique);
                    const auto p=algebraic_local_point(e.first,local),q=algebraic_local_point(e.second,local);
                    if (!(p.x<=q.x && q.y<=p.y)) continue;
                    // An aligned old oblique is still a closed frontier
                    // segment. Do not suppress an independent vertex entry
                    // merely because the other support collapses now.
                    if (left) {
                        if (p.x<q.x && v.y<p.y+(f.x-p.x)*(q.y-p.y)/(q.x-p.x)) continue;
                    } else if (q.y<p.y && v.x<p.x+(f.y-p.y)*(q.x-p.x)/(q.y-p.y)) continue;
                }
                const auto count=ring(polygon_,support.ring).size();
                const paper::VertexRef support_tip{support.ring,left ? (support.edge+1)%count : support.edge};
                const bool aligned_tip=witness.support_alignment && witness.vertex==support_tip &&
                    (left ? loss : witness.kind==EndpointIncidenceKind::entry);
                if (witness.source_ray_tie)
                    corner(angle,witness.vertex);
                else if (witness.support_alignment && !aligned_tip)
                    corner(angle,witness.vertex);
                else if (witness.kind==EndpointIncidenceKind::touch)
                    contact(angle,"tangent secondary-ray contact",false,witness.vertex,support,foot);
                else {
                    std::optional<paper::EdgeRef> opposite_edge;
                    if (loss) {
                        const auto& opposite=left ? down_ : left_;
                        const auto opposite_owner=opposite.side_at(angle,true,chain.right);
                        if (opposite_owner.edge && opposite.stable_support(angle,*opposite_owner.edge,chain.right))
                            opposite_edge=opposite_owner.edge;
                    }
                    retain(EndpointVertexEvent{chain,step.id,angle,foot,
                        loss ? EndpointVertexKind::loss : EndpointVertexKind::entry,support,witness.vertex,opposite_edge});
                }
            }
        }
        const auto e=edge(polygon_,support);
        roots([&](unsigned q) { return vertex_alignment_equation(event_geometry::exact(e.first),event_geometry::exact(e.second),q,!left); },
            [&](const EventAngle& angle) {
                if (!rays.stable_support(angle,support,chain.right)) return;
                const auto local=local_angle(angle);
                const auto v=at(v_ref,angle);
                const auto p=algebraic_local_point(e.first,local),q=algebraic_local_point(e.second,local);
                const auto f=fixed_edge_ray_foot(polygon_,source_,support,local,foot);
                if (!(left ? f.x<v.x && q.y<=v.y && v.y<f.y : v.x<f.x && p.x<=v.x && f.y<v.y)) return;
                // The foot's OWN support can flatten exactly when its other
                // endpoint meets the hinge. Both strict L/V entry tests then
                // exclude the equality, so retain the finite corner witness.
                if (left ? q.y==v.y : p.x==v.x) {
                    corner(angle,{support.ring,left ? (support.edge+1)%ring(polygon_,support.ring).size() : support.edge});
                    return;
                }
                if (left ? step.oblique==support : !step.oblique)
                    retain(EndpointStepEvent{chain,step.id,angle,left ? EndpointEventKind::left_oblique_disappears : EndpointEventKind::down_oblique_appears,support});
            });

        // A first step can split at a vertex on its horizontal part, even
        // though that vertex never aligns with the moving left foot. This
        // V(b) case is distinct from the fixed-support L(u,e) incidences.
        if (left) for (std::size_t i=0;i<polygon_.outer.size();++i) {
            const paper::VertexRef candidate{0,i};
            if (candidate==v_ref || candidate==source_) continue;
            roots([&](unsigned q) { return vertex_alignment_equation(exact_vertex(candidate),exact_vertex(v_ref),q,true); },
                [&](const EventAngle& angle) {
                    if (!rays.stable_support(angle,support,chain.right)) return;
                    const auto local=local_angle(angle);
                    const auto f=fixed_edge_ray_foot(polygon_,source_,support,local,foot);
                    const auto b=at(v_ref,angle),v=at(candidate,angle);
                    if (!(f.x<=v.x && v.x<b.x && b.y<f.y)) return;
                    if (step.oblique) {
                        const auto segment=edge(polygon_,*step.oblique);
                        const auto p=algebraic_local_point(segment.first,local),q=algebraic_local_point(segment.second,local);
                        if (!(p.x<=q.x && q.y<=p.y)) return;
                        if (q.y<p.y && v.x<p.x+(b.y-p.y)*(q.x-p.x)/(q.y-p.y)) return;
                    }
                    if (contained(angle,v)) {
                        if (f.x==v.x) corner(angle,candidate);
                        else retain(EndpointSplitEvent{chain,step.id,angle,support,candidate});
                    }
                });
        }

        // The opposite vertex's incident edge may change support without a
        // source-foot or L(u,e) event. In particular (a,D)'s old oblique can
        // become vertical while D stays on a DIFFERENT edge. This is a local
        // step type change, not a source-ray jump or secondary-ray tip event.
        std::vector<paper::EdgeRef> incident;
        add_incident_supports(polygon_,v_ref,incident);
        add_support(incident,step.oblique);
        for (const auto ref:incident) {
            if (ref==support) continue; // The implemented foot-edge case above.
            const auto segment=edge(polygon_,ref);
            for (bool horizontal:{false,true}) roots([&](unsigned q) {
                return vertex_alignment_equation(event_geometry::exact(segment.first),event_geometry::exact(segment.second),q,horizontal);
            },[&](const EventAngle& angle) {
                if (!rays.stable_support(angle,support,chain.right)) return;
                const auto local=local_angle(angle);
                const auto f=fixed_edge_ray_foot(polygon_,source_,support,local,foot),v=at(v_ref,angle);
                if (!(left ? f.x<v.x && v.y<f.y : v.x<f.x && f.y<v.y)) return;
                const auto a=left ? endpoint_detail::foot_point(polygon_,source_,support,local,true) : endpoint_detail::chart_point(vertex(polygon_,v_ref),local.quadrant());
                const auto b=left ? endpoint_detail::chart_point(vertex(polygon_,v_ref),local.quadrant()) : endpoint_detail::foot_point(polygon_,source_,support,local,false);
                const auto p=endpoint_detail::chart_point(segment.first,local.quadrant()),q=endpoint_detail::chart_point(segment.second,local.quadrant());
                const bool before=endpoint_detail::supports_step_on_side(a,b,p,q,local,false);
                const bool post=endpoint_detail::supports_step_on_side(a,b,p,q,local,true);
                if (((step.oblique==ref && before && !post) || (!step.oblique && !before && post)) &&
                    contained(angle,left ? AlgebraicPoint{f.x,v.y} : AlgebraicPoint{v.x,f.y}))
                    retain(EndpointStepEvent{chain,step.id,angle,
                        left ? (post ? EndpointEventKind::left_oblique_appears : EndpointEventKind::left_oblique_disappears) :
                               (post ? EndpointEventKind::down_oblique_appears : EndpointEventKind::down_oblique_disappears),
                        support,ref});
            });
        }

        // Third-edge hinge incidences: isolate actual event roots, then apply
        // finite-segment, first-exit, containment and one-sided support guards.
        // Supporting-line roots alone must neither stop nor advance the sweep.
        auto hinge_contact=[&](paper::EdgeRef ref,const EventAngle& angle) {
            if (!rays.stable_support(angle,support,chain.right)) return;
            const auto local=local_angle(angle);
            const auto f=fixed_edge_ray_foot(polygon_,source_,support,local,foot),v=at(v_ref,angle);
            const AlgebraicPoint h=left ? AlgebraicPoint{f.x,v.y} : AlgebraicPoint{v.x,f.y};
            if (!(left ? f.x<v.x && v.y<f.y : v.x<f.x && f.y<v.y)) return;
            const auto segment=edge(polygon_,ref);
            const auto p=algebraic_local_point(segment.first,local),q=algebraic_local_point(segment.second,local);
            // Include corners at a chart/request boundary: the open-root
            // certificate excludes them, while the separate tip-entry tests
            // are strict and cannot own a simultaneous horizontal/vertical tie.
            if (!(p.x<=h.x && h.x<=q.x && q.y<=h.y && h.y<=p.y)) return;
            if ((q.x-p.x)*(h.y-p.y)-(q.y-p.y)*(h.x-p.x)!=0) return;
            if (!contained(angle,h)) return;
            if (inclusive && angle==after) { contact(angle,"initial moving-foot hinge/edge contact",true,{},ref,foot); return; }
            if ((p.x==h.x && p.y==h.y) || (q.x==h.x && q.y==h.y)) {
                corner(angle,{ref.ring,(p.x==h.x && p.y==h.y) ? ref.edge : (ref.edge+1)%ring(polygon_,ref.ring).size()});
                return;
            }
            if (p.x==q.x || p.y==q.y) {
                for (const auto witness:{paper::VertexRef{ref.ring,ref.edge},
                                        paper::VertexRef{ref.ring,(ref.edge+1)%ring(polygon_,ref.ring).size()}}) {
                    if (witness==v_ref || witness==source_) continue;
                    const auto point=at(witness,angle);
                    if (h.x<=point.x && point.x<(left ? v.x : f.x) &&
                        h.y<=point.y && point.y<(left ? f.y : v.y)) corner(angle,witness);
                }
            }
            const auto a=left ? endpoint_detail::foot_point(polygon_,source_,support,local,true) :
                               endpoint_detail::chart_point(vertex(polygon_,v_ref),local.quadrant());
            const auto b=left ? endpoint_detail::chart_point(vertex(polygon_,v_ref),local.quadrant()) :
                               endpoint_detail::foot_point(polygon_,source_,support,local,false);
            const auto ep=endpoint_detail::chart_point(segment.first,local.quadrant());
            const auto eq=endpoint_detail::chart_point(segment.second,local.quadrant());
            const bool before=endpoint_detail::supports_step_on_side(a,b,ep,eq,local,false);
            const bool post=endpoint_detail::supports_step_on_side(a,b,ep,eq,local,true);
            if (((step.oblique==ref && before && !post) || (!step.oblique && !before && post)))
                retain(EndpointStepEvent{chain,step.id,angle,
                    left ? (post ? EndpointEventKind::left_oblique_appears : EndpointEventKind::left_oblique_disappears) :
                           (post ? EndpointEventKind::down_oblique_appears : EndpointEventKind::down_oblique_disappears),
                    support,ref});
            else if (before==post) contact(angle,"tangent moving-foot hinge/edge contact",false,{},ref,foot);
        };
        for (unsigned quadrant=0;quadrant<4;++quadrant) {
            const auto a=left ? endpoint_detail::foot_chart_point(polygon_,source_,support,quadrant,true) :
                               endpoint_detail::chart_point(vertex(polygon_,v_ref),quadrant);
            const auto b=left ? endpoint_detail::chart_point(vertex(polygon_,v_ref),quadrant) :
                               endpoint_detail::foot_chart_point(polygon_,source_,support,quadrant,false);
            for (std::size_t i=0;i<polygon_.outer.size();++i) {
                const paper::EdgeRef ref{0,i};
                if (ref==support || i==v_ref.vertex || (i+1)%polygon_.outer.size()==v_ref.vertex) continue;
                if (step.oblique && step.oblique!=ref) continue;
                const auto segment=edge(polygon_,ref);
                const auto p=endpoint_detail::chart_point(segment.first,quadrant);
                const auto q=endpoint_detail::chart_point(segment.second,quadrant);
                using namespace endpoint_detail;
                const auto dx=subtract(q.x,p.x),dy=subtract(q.y,p.y);
                const auto hx=subtract(a.x,multiply(p.x,a.w)),hy=subtract(b.y,multiply(p.y,b.w));
                const auto polynomial=subtract(multiply(multiply(dx,hy),a.w),multiply(multiply(dy,hx),b.w));
                polynomial_detail::Polynomial certificate{polynomial.begin(),polynomial.end()};
                polynomial_detail::trim(certificate);
                // A genuine moving-foot hinge with v!=u cannot persist on a
                // nonzero line: substituting t=i leaves a product of nonzero
                // complex encodings of the two edges and (v-u). See the
                // discovery coverage argument; this is an invariant, not an
                // unsupported geometric event on a valid active step.
                if (certificate.empty()) throw std::logic_error("nondegenerate moving-foot hinge has an identically zero line equation");
                ++work_.equations;
                for (const auto& root:AlgebraicRoot::real_roots(std::move(certificate))) {
                    if (root<AlgebraicRoot::rational(0)) continue;
                    ++work_.roots;
                    const auto angle=occurrence(EventAngle::at(0,quadrant,root));
                    if (includes(angle) && (!result || angle<=result->angle)) hinge_contact(ref,angle);
                }
            }
        }
        return result;
    }
};

} // namespace projectmir::detail::events
