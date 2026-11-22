#pragma once

// Private end-to-end B1 consumer of the maintained double staircase.
// No catalogue, static snapshot or public contact enumeration is executed.
// See docs/maintained-b1.md for interval and ownership coverage and costs.
#include "autonomous_staircase_sweep.hpp"
#include "exact_b1_optimization.hpp"
#include <memory>

namespace projectmir::detail::events {

enum class B1Closure { step, relation, interval_end };
struct MaintainedB1Family {
    ExactB1Contacts contacts;
    InstanceId step{}, opposite_step{};
    EventAngle step_birth, tip_birth, relation_birth, begin;
    bool bottom_on_right{}; // symmetric owner retained instead of suppressing it by re-rooting
};
struct MaintainedB1Lifetime {
    MaintainedB1Family family;
    EventAngle end;
    B1Closure reason;
};
struct MaintainedB1Result {
    std::vector<MaintainedB1Lifetime> lifetimes;
    std::vector<CertifiedB1Candidate> candidates;
    std::size_t sources{}, active_intervals{}, batches{}, closed_contact_tests{};
    std::optional<std::size_t> largest() const {
        return largest_certified_b1_candidate(candidates);
    }
};

class MaintainedB1Sweep {
    friend class MaintainedFamiliesSweep;
    using TipKey=std::pair<bool,std::size_t>;
    struct Relation { paper::VertexRef tip; EventAngle birth; };
    struct History {
        std::map<InstanceId,EventAngle> steps;
        std::map<TipKey,EventAngle> tips;
        std::map<TipKey,Relation> relations;
        std::map<InstanceId,MaintainedB1Family> families;
    };
    using Chains=std::array<std::vector<StepSpec>,2>;
    struct Prepared { History next; MaintainedB1Result staged; };
public:
    MaintainedB1Sweep(Polygon polygon,paper::VertexRef source,
                     const SourceActiveInterval& interval)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),
          owned_sweep_(std::make_unique<AutonomousStaircaseSweep>(polygon_,source,interval.begin,interval.end,
                 SweepIntervalLimits{true,interval.ends_at_deactivation})),sweep_(*owned_sweep_) {
        initialize();
    }

    const AutonomousStaircaseSweep& sweep() const { return sweep_; }
    const std::map<InstanceId,MaintainedB1Family>& active_families() const { return history_.families; }
    const MaintainedB1Result& result() const { return result_; }

    bool advance() {
        if (!owned_sweep_) throw std::logic_error("shared B1 consumer must advance through its coordinator");
        if (sweep_.finished()) return false;
        Prepared pending;
        const bool advanced=sweep_.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
            pending=prepare(trace,terminal);
        });
        commit(std::move(pending),advanced);
        return advanced;
    }

private:
    Polygon polygon_;
    paper::VertexRef source_;
    SourceActiveInterval interval_;
    std::unique_ptr<AutonomousStaircaseSweep> owned_sweep_;
    AutonomousStaircaseSweep& sweep_;
    History history_;
    MaintainedB1Result result_;

    MaintainedB1Sweep(Polygon polygon,paper::VertexRef source,
                     const SourceActiveInterval& interval,AutonomousStaircaseSweep& shared)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),sweep_(shared) {initialize();}
    void initialize() {
        history_=next_history(projected_chains({}),interval_.begin);
        result_.sources=1; result_.active_intervals=1;
        closed_candidates(interval_.begin,sweep_.initial_closed(),history_,result_);
    }
    Prepared prepare(const AutonomousSweepTrace& trace,bool terminal) const {
        Prepared pending;
        auto& next=pending.next;auto& staged=pending.staged;
        if (!terminal) next=next_history(projected_chains(trace.rewrites),trace.angle);
        for (const auto& item:history_.families) {
            const auto found=next.families.find(item.first);
            const auto& old=item.second;
            if (found!=next.families.end() &&
                b1_key(found->second.contacts)==b1_key(old.contacts) &&
                found->second.begin==old.begin) continue;
            const auto reason=terminal ? B1Closure::interval_end :
                (next.steps.count(item.first) ? B1Closure::relation : B1Closure::step);
            // Evaluation precedes topology retirement for both standalone and
            // shared drivers. A failed preparation publishes no histories.
            if (old.begin<trace.angle) {
                auto candidates=certify_b1_interval_candidates(polygon_,
                    {old.contacts,old.begin,trace.angle},nullptr,true);
                staged.candidates.insert(staged.candidates.end(),
                    std::make_move_iterator(candidates.begin()),std::make_move_iterator(candidates.end()));
                staged.lifetimes.push_back({old,trace.angle,reason});
            }
        }
        closed_candidates(trace.angle,trace.closed,next,staged);
        return pending;
    }
    void commit(Prepared pending,bool advanced) {
        history_=std::move(pending.next);
        auto& staged=pending.staged;
        result_.lifetimes.insert(result_.lifetimes.end(),
            std::make_move_iterator(staged.lifetimes.begin()),std::make_move_iterator(staged.lifetimes.end()));
        result_.candidates.insert(result_.candidates.end(),
            std::make_move_iterator(staged.candidates.begin()),std::make_move_iterator(staged.candidates.end()));
        result_.closed_contact_tests+=staged.closed_contact_tests;
        if (advanced) ++result_.batches;
    }

    bool tip(paper::VertexRef v) const {
        const auto& ring=polygon_.outer;
        const auto i=v.vertex,n=ring.size();
        const auto a=event_geometry::exact(ring[(i+n-1)%n]);
        const auto b=event_geometry::exact(ring[i]),c=event_geometry::exact(ring[(i+1)%n]);
        return event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0;
    }

    // Read the ordered maintained steps and splice only the proposed specs.
    // This is a consumer view, not geometric reconstruction or a second sweep.
    // Linear scans are deliberate for this correctness-first B1 integration.
    Chains projected_chains(const std::vector<ChainRewrite>& rewrites) const {
        std::map<InstanceId,const ChainRewrite*> starts;
        for (const auto& rewrite:rewrites) starts.emplace(rewrite.outgoing.front(),&rewrite);
        Chains result;
        const auto& state=sweep_.state();
        for (bool right:{false,true}) {
            auto& chain=result[right];
            for (std::optional<InstanceId> id=state.front({source_,right});id;) {
                const auto found=starts.find(*id);
                if (found==starts.end()) {
                    chain.push_back(state.step(*id)); id=state.successor(*id);
                } else {
                    const auto& rewrite=*found->second;
                    chain.insert(chain.end(),rewrite.incoming.begin(),rewrite.incoming.end());
                    id=state.successor(rewrite.outgoing.back());
                }
            }
        }
        return result;
    }

    History next_history(const Chains& chains,const EventAngle& angle) const {
        History next;
        for (bool right:{false,true}) for (const auto& step:chains[right]) {
            const auto old=history_.steps.find(step.id);
            next.steps.emplace(step.id,old==history_.steps.end() ? angle : old->second);
            for (const auto endpoint:{step.first,step.last})
                if (endpoint.kind==EndpointKind::vertex && tip(endpoint.vertex)) {
                    const TipKey key{right,endpoint.vertex.vertex};
                    const auto previous=history_.tips.find(key);
                    next.tips.emplace(key,previous==history_.tips.end() ? angle : previous->second);
                }
        }
        const auto source_y=ray_shift_detail::local_point(polygon_.outer[source_.vertex],angle,true).y;
        // Record the opposite-tip relation independently of whether the
        // adjacent step currently has two reflex endpoints. A later step
        // birth must not reset a surviving f(q) or tip lifetime.
        std::map<TipKey,InstanceId> opposite_steps;
        for (const auto& entry:next.tips) {
            const bool right=entry.first.first;
            const auto q=entry.first.second;
            const auto target=ray_shift_detail::local_point(polygon_.outer[q],angle,true).y;
            const auto& opposite_chain=chains[!right];
            const auto opposite=std::partition_point(opposite_chain.begin(),opposite_chain.end(),[&](const StepSpec& r) {
                if (!right) {
                    const auto y=r.last==Endpoint::down() ? source_y :
                        ray_shift_detail::local_point(polygon_.outer[r.last.vertex.vertex],angle,true).y;
                    return !(y>target);
                }
                // Left chain runs downwards. A down foot has no strict upper
                // side-contact below it, so it is the terminal sentinel.
                return r.last!=Endpoint::down() &&
                    !(ray_shift_detail::local_point(polygon_.outer[r.last.vertex.vertex],angle,true).y<target);
            });
            if (opposite==opposite_chain.end()) continue;
            const auto endpoint=right ? opposite->first : opposite->last;
            if (endpoint.kind!=EndpointKind::vertex || !tip(endpoint.vertex)) continue;
            const auto previous=history_.relations.find(entry.first);
            const auto birth=previous!=history_.relations.end() && previous->second.tip==endpoint.vertex ?
                previous->second.birth : angle;
            next.relations.emplace(entry.first,Relation{endpoint.vertex,birth});
            opposite_steps.emplace(entry.first,opposite->id);
        }
        for (bool right:{false,true}) for (const auto& step:chains[right]) {
            if (step.first.kind!=EndpointKind::vertex || step.last.kind!=EndpointKind::vertex ||
                !tip(step.first.vertex) || !tip(step.last.vertex)) continue;
            const auto q=right ? step.first.vertex : step.last.vertex;
            const TipKey key{right,q.vertex};
            const auto relation=next.relations.find(key);
            if (relation==next.relations.end()) continue;
            const auto v=relation->second.tip;
            const auto birth=relation->second.birth;
            const auto step_birth=next.steps.at(step.id),tip_birth=next.tips.at({!right,v.vertex});
            const ExactB1Contacts contacts=right ? ExactB1Contacts{source_,v,q,step.last.vertex} :
                ExactB1Contacts{source_,step.first.vertex,q,v};
            next.families.emplace(step.id,MaintainedB1Family{contacts,step.id,
                opposite_steps.at(key),step_birth,tip_birth,birth,
                std::max({interval_.begin,step_birth,tip_birth,birth}),right});
        }
        return next;
    }

    // Equal-angle degeneracies may have no open family: a plateau can carry
    // several possible side contacts. Take tips only from maintained chains
    // and supplied closed patches, then check closed contact roles and exact
    // containment. Keeping old tips overgenerates harmlessly; patch tips add
    // contacts absent from both one-sided states. No polygon-wide tuple search.
    void closed_candidates(const EventAngle& angle,const std::vector<ClosedStaircasePatch>& patches,
                           const History& next,MaintainedB1Result& out) const {
        if (!algebraic_top_contact_active(polygon_,source_,angle)) return;
        std::array<std::set<std::size_t>,2> tips;
        const auto& state=sweep_.state();
        for (bool right:{false,true}) {
            for (std::optional<InstanceId> id=state.front({source_,right});id;id=state.successor(*id))
                for (const auto e:{state.step(*id).first,state.step(*id).last})
                    if (e.kind==EndpointKind::vertex && tip(e.vertex)) tips[right].insert(e.vertex.vertex);
        }
        for (const auto& patch:patches) for (const auto& node:patch.nodes)
            if (node.is_tip && node.polygon_vertex) tips[patch.chain.right].insert(node.polygon_vertex->vertex);
        tips[0].erase(source_.vertex); tips[1].erase(source_.vertex);
        std::set<B1ContactKey> open;
        for (const auto* history:{&history_,&next}) for (const auto& f:history->families)
            open.insert(b1_key(f.second.contacts));
        auto bottoms=tips[0]; bottoms.insert(tips[1].begin(),tips[1].end());
        for (const auto p:tips[0]) for (const auto q:bottoms) if (p!=q)
            for (const auto v:tips[1]) if (v!=p && v!=q) {
                const ExactB1Contacts contacts{source_,{0,p},{0,q},{0,v}};
                const auto rectangle=b1_rectangle_at_event(polygon_,contacts,angle);
                if (!rectangle) continue;
                ++out.closed_contact_tests;
                if (candidate_contained(polygon_,*rectangle))
                    out.candidates.push_back({contacts,*rectangle,false,false,!open.count(b1_key(contacts)),false,true});
            }
    }
};

// Explicit contact-role rotation for the paper's re-rooted owners. One
// clockwise role permutation corresponds to theta -> theta + pi/2:
// (top,left,bottom,right) -> (left,bottom,right,top).
inline ExactB1Contacts rotate_b1_contacts(ExactB1Contacts contacts,unsigned quarters) {
    for (unsigned i=0;i<quarters%4;++i)
        contacts={contacts.left,contacts.bottom,contacts.right,contacts.top};
    return contacts;
}

// Visit EVERY reflex source over an arbitrary directed full-turn cut. If a
// source-active interval crosses the seam it is evaluated as two closed
// pieces. Artificial endpoints cannot erase an extremum or a boundary contact.
// We directly process opposite-chain changes as well as left changes; this
// costs more than the paper's delegated emission but avoids suppressing an
// owner. Symmetric bottom-on-right families are retained directly as well;
// rotate_b1_contacts records the role mapping to the paper's re-rooted source.
inline MaintainedB1Result maintained_b1_candidates(const Polygon& polygon,
                                                   const EventAngle& begin=EventAngle::begin()) {
    if (!polygon.holes.empty()) throw std::invalid_argument("maintained B1 currently requires a hole-free polygon");
    MaintainedB1Result result;
    const auto end=begin.shifted_quarters(4);
    for (std::size_t i=0;i<polygon.outer.size();++i) {
        const paper::VertexRef source{0,i};
        const auto intervals=source_active_intervals(polygon,source,begin,end);
        if (!intervals.empty()) ++result.sources;
        for (const auto& interval:intervals) {
            MaintainedB1Sweep search(polygon,source,interval);
            while (search.advance()) {}
            const auto& part=search.result();
            result.active_intervals+=part.active_intervals; result.batches+=part.batches;
            result.closed_contact_tests+=part.closed_contact_tests;
            result.lifetimes.insert(result.lifetimes.end(),part.lifetimes.begin(),part.lifetimes.end());
            result.candidates.insert(result.candidates.end(),part.candidates.begin(),part.candidates.end());
        }
    }
    return result;
}
} // namespace projectmir::detail::events
