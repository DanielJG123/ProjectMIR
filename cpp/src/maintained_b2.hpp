#pragma once

// Journal Section 4.5: the three B2 producers. g(q) is a visibility-edge
// history, NOT membership of an edge in the opposite staircase.
#include "autonomous_staircase_sweep.hpp"
#include "exact_b2_optimization.hpp"

namespace projectmir::detail::events {
enum class B2Producer { left_oblique, right_step, top_right_corner };
struct B2VisibilityHistory {
    paper::VertexRef tip;
    paper::EdgeRef edge;
    EventAngle begin,end;
    bool right_chain{true};
};
struct MaintainedB2Family {
    ExactB2Contacts contacts;
    B2Producer producer{};
    InstanceId step{};
    EventAngle begin;
};
struct MaintainedB2Lifetime { MaintainedB2Family family; EventAngle end; };
struct MaintainedB2Result {
    std::vector<MaintainedB2Lifetime> lifetimes;
    std::vector<B2VisibilityHistory> visibility_histories;
    std::vector<CertifiedB2Candidate> candidates;
    std::size_t topology_batches{},visibility_batches{};
};

class MaintainedB2Sweep {
    friend class MaintainedFamiliesSweep;
    struct EdgeLess {bool operator()(paper::EdgeRef a,paper::EdgeRef b) const {
        return std::tie(a.ring,a.edge)<std::tie(b.ring,b.edge);
    }};
    using Chains=std::array<std::vector<StepSpec>,2>;
    using FamilyKey=std::pair<B2Producer,InstanceId>;
    struct G { paper::EdgeRef edge; EventAngle begin; };
    struct History {
        std::set<std::pair<bool,std::size_t>> tips;
        std::map<std::pair<bool,std::size_t>,G> g;
        std::map<FamilyKey,MaintainedB2Family> families;
    };
    struct Prepared { History next; MaintainedB2Result staged; EventAngle at=EventAngle::begin(); };
public:
    MaintainedB2Sweep(Polygon polygon,paper::VertexRef source,const SourceActiveInterval& interval)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),position_(interval.begin),
          owned_sweep_(std::make_unique<AutonomousStaircaseSweep>(polygon_,source,interval.begin,interval.end,
              SweepIntervalLimits{true,interval.ends_at_deactivation})),sweep_(*owned_sweep_),
          left_(polygon_,source,RayFootKind::left),
          down_(polygon_,source,RayFootKind::down) {
        initialize();
    }
    const AutonomousStaircaseSweep& sweep() const {return sweep_;}
    const MaintainedB2Result& result() const {return result_;}
    const std::map<FamilyKey,MaintainedB2Family>& active_families() const {return history_.families;}
    const EventAngle& position() const {return position_;}

    bool advance() {
        if (!owned_sweep_) throw std::logic_error("shared B2 consumer must advance through its coordinator");
        if (sweep_.finished()) return false;
        const auto topology=sweep_.next_angle().value_or(interval_.end);
        const auto visibility=next_external_angle();
        // An external visibility change may precede the next topology batch.
        // Consume it without moving/rebuilding either maintained chain.
        if (visibility && *visibility<topology) {
            commit(prepare_external(*visibility),false,true);
            return true;
        }
        Prepared pending;
        const bool advanced=sweep_.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
            pending=prepare(trace,terminal);
        });
        commit(std::move(pending),advanced,false);
        return advanced;
    }

private:
    Polygon polygon_;
    paper::VertexRef source_;
    SourceActiveInterval interval_;
    EventAngle position_;
    std::unique_ptr<AutonomousStaircaseSweep> owned_sweep_;
    AutonomousStaircaseSweep& sweep_;
    SourceRayIndex left_,down_;
    std::map<std::size_t,SourceRayIndex> rays_;
    History history_;
    MaintainedB2Result result_;

    MaintainedB2Sweep(Polygon polygon,paper::VertexRef source,const SourceActiveInterval& interval,
                      AutonomousStaircaseSweep& shared)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),position_(interval.begin),sweep_(shared),
          left_(polygon_,source,RayFootKind::left),down_(polygon_,source,RayFootKind::down) {initialize();}
    void initialize() {
        history_=select(chains({}),position_);
        closed(position_,sweep_.initial_closed(),history_,result_);
    }
    std::optional<EventAngle> next_external_angle() {
        std::optional<EventAngle> visibility;
        for (const auto q:history_.tips) {
            const int shift=q.first ? 0 : 2;
            const auto key=ray(q.second).next_after(position_.shifted_quarters(shift));
            if (!key) continue;
            const auto next=key->angle.shifted_quarters(-shift);
            if (next<interval_.end && (!visibility || next<*visibility)) visibility=next;
        }
        return visibility;
    }
    Prepared prepare_external(const EventAngle& at) {
        Prepared pending{select(chains({}),at),{},at};
        close(history_,pending.next,at,pending.staged);
        closed(at,{},pending.next,pending.staged);
        return pending;
    }
    Prepared prepare(const AutonomousSweepTrace& trace,bool terminal) {
        Prepared pending;pending.at=trace.angle;
        if (!terminal) pending.next=select(chains(trace.rewrites),trace.angle);
        // Equal g and topology keys close together before topology retirement.
        close(history_,pending.next,trace.angle,pending.staged);
        closed(trace.angle,trace.closed,pending.next,pending.staged);
        return pending;
    }
    void commit(Prepared pending,bool topology,bool visibility) {
        history_=std::move(pending.next);position_=pending.at;publish(std::move(pending.staged));
        if (topology) ++result_.topology_batches;
        if (visibility) ++result_.visibility_batches;
    }

    SourceRayIndex& ray(std::size_t q) {
        auto found=rays_.find(q);
        if (found==rays_.end()) found=rays_.emplace(std::piecewise_construct,
            std::forward_as_tuple(q),std::forward_as_tuple(polygon_,paper::VertexRef{0,q},RayFootKind::left)).first;
        return found->second;
    }
    bool tip(Endpoint e) const {
        if (e.kind!=EndpointKind::vertex) return false;
        const auto& r=polygon_.outer; const auto i=e.vertex.vertex,n=r.size();
        const auto a=event_geometry::exact(r[(i+n-1)%n]),b=event_geometry::exact(r[i]);
        const auto c=event_geometry::exact(r[(i+1)%n]);
        return event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0;
    }
    Chains chains(const std::vector<ChainRewrite>& rewrites) const {
        std::map<InstanceId,const ChainRewrite*> starts;
        for (const auto& rewrite:rewrites) starts.emplace(rewrite.outgoing.front(),&rewrite);
        Chains out; const auto& state=sweep_.state();
        for (bool right:{false,true}) for (std::optional<InstanceId> id=state.front({source_,right});id;) {
            const auto found=starts.find(*id);
            if (found==starts.end()) {out[right].push_back(state.step(*id));id=state.successor(*id);}
            else {
                const auto& r=*found->second;
                out[right].insert(out[right].end(),r.incoming.begin(),r.incoming.end());
                id=state.successor(r.outgoing.back());
            }
        }
        return out;
    }
    History select(const Chains& cs,const EventAngle& at) {
        History next;
        for (bool right:{false,true}) for (const auto& step:cs[right]) for (const auto e:{step.first,step.last}) if (tip(e)) {
            const auto q=e.vertex.vertex;
            const auto key=std::make_pair(right,q);next.tips.insert(key);
            const auto support=ray(q).side_at(right ? at : at.shifted_quarters(2),true);
            if (!support.active || !support.edge) continue;
            const auto old=history_.g.find(key);
            next.g.emplace(key,G{*support.edge,old!=history_.g.end() && old->second.edge==*support.edge ?
                               old->second.begin : at});
        }
        auto add=[&](ExactB2Contacts c,B2Producer producer,InstanceId step) {
            const FamilyKey key{producer,step}; const auto old=history_.families.find(key);
            const auto birth=old!=history_.families.end() && b2_key(old->second.contacts)==b2_key(c) ?
                old->second.begin : at;
            next.families.emplace(key,MaintainedB2Family{c,producer,step,birth});
        };
        const auto top_right=down_.side_at(at,true,true);
        const auto top_left=left_.side_at(at,true);
        const auto uy=ray_shift_detail::local_point(polygon_.outer[source_.vertex],at).y;
        for (const auto& step:cs[0]) {
            if (!tip(step.last)) continue;
            const auto q=step.last.vertex;
            if (tip(step.first) && top_right.active && top_right.edge)
                add({source_,q,step.first.vertex,*top_right.edge,B2Corner::top_right},
                    B2Producer::top_right_corner,step.id);
            if (!step.oblique) continue;
            const auto qy=ray_shift_detail::local_point(polygon_.outer[q.vertex],at).y;
            const auto other=std::partition_point(cs[1].begin(),cs[1].end(),[&](const StepSpec& r) {
                const auto y=r.last==Endpoint::down() ? uy :
                    ray_shift_detail::local_point(polygon_.outer[r.last.vertex.vertex],at).y;
                return !(y>qy);
            });
            if (other!=cs[1].end() && tip(other->last))
                add({source_,q,other->last.vertex,*step.oblique},B2Producer::left_oblique,step.id);
        }
        for (const auto& step:cs[1]) if (tip(step.first) && tip(step.last)) {
            const auto g=next.g.find({true,step.first.vertex.vertex});
            if (g!=next.g.end()) add({source_,step.first.vertex,step.last.vertex,g->second.edge},
                B2Producer::right_step,step.id);
        }
        // Reflect the three producer forms while keeping C_theta right-handed.
        // A quarter-turn alone does not exchange the two B2 chirality classes.
        for (const auto& step:cs[1]) {
            if (!tip(step.first)) continue;
            const auto q=step.first.vertex;
            if (tip(step.last) && top_left.edge)
                add({source_,q,step.last.vertex,*top_left.edge,B2Corner::top_left},B2Producer::top_right_corner,step.id);
            if (!step.oblique) continue;
            const auto qy=ray_shift_detail::local_point(polygon_.outer[q.vertex],at).y;
            const auto other=std::partition_point(cs[0].begin(),cs[0].end(),[&](const StepSpec& s) {
                return s.last!=Endpoint::down() && !(ray_shift_detail::local_point(polygon_.outer[s.last.vertex.vertex],at).y<qy);
            });
            if (other!=cs[0].end() && tip(other->first))
                add({source_,q,other->first.vertex,*step.oblique,B2Corner::bottom_right},B2Producer::left_oblique,step.id);
        }
        for (const auto& step:cs[0]) if (tip(step.first) && tip(step.last)) {
            const auto g=next.g.find({false,step.last.vertex.vertex});
            if (g!=next.g.end()) add({source_,step.last.vertex,step.first.vertex,g->second.edge,B2Corner::bottom_right},
                B2Producer::right_step,step.id);
        }
        return next;
    }
    void close(const History& old,const History& next,const EventAngle& at,MaintainedB2Result& out) const {
        for (const auto& entry:old.g) {
            const auto found=next.g.find(entry.first);
            if (found==next.g.end() || found->second.edge!=entry.second.edge)
                out.visibility_histories.push_back({{0,entry.first.second},entry.second.edge,entry.second.begin,at,entry.first.first});
        }
        for (const auto& entry:old.families) {
            const auto found=next.families.find(entry.first);
            if (found!=next.families.end() && b2_key(found->second.contacts)==b2_key(entry.second.contacts)) continue;
            const auto& family=entry.second;
            auto candidates=certify_b2_interval_candidates(polygon_,family.contacts,family.begin,at);
            out.candidates.insert(out.candidates.end(),std::make_move_iterator(candidates.begin()),
                std::make_move_iterator(candidates.end()));
            out.lifetimes.push_back({family,at});
        }
    }
    // Exact-event contact sets may occur only at a tangent/plateau. Keep
    // maintained tips and closed patches; g(q)'s AT ray can differ from both
    // one-sided supports. Candidate filtering is exact, not an epsilon probe.
    void closed(const EventAngle& at,const std::vector<ClosedStaircasePatch>& patches,
                const History& next,MaintainedB2Result& out) {
        std::array<std::set<std::size_t>,2> tips;
        std::array<std::set<paper::EdgeRef,EdgeLess>,2> edges;
        const auto cs=chains({});
        for (bool right:{false,true}) for (const auto& s:cs[right]) {
            for (const auto e:{s.first,s.last}) if (tip(e)) tips[right].insert(e.vertex.vertex);
            if (s.oblique) edges[right].insert(*s.oblique);
        }
        for (const auto& patch:patches) for (const auto& node:patch.nodes) {
            if (node.is_tip && node.polygon_vertex) tips[patch.chain.right].insert(node.polygon_vertex->vertex);
            if (node.boundary_edge) edges[patch.chain.right].insert(*node.boundary_edge);
        }
        std::map<B2ContactKey,ExactB2Contacts> contacts;
        auto add=[&](ExactB2Contacts c) {
            if (c.top==c.bottom || c.top==c.lateral || c.bottom==c.lateral) return;
            contacts.emplace(b2_key(c),c);
        };
        for (const auto* history:std::array<const History*,2>{&history_,&next})
            for (const auto& f:history->families) add(f.second.contacts);
        for (const auto q:tips[0]) for (const auto v:tips[1]) for (const auto e:edges[0])
            add({source_,{0,q},{0,v},e});
        for (const auto q:tips[1]) for (const auto v:tips[0]) for (const auto e:edges[1])
            add({source_,{0,q},{0,v},e,B2Corner::bottom_right});
        // Ray-foot edge at an exact vertex has both incident support edges.
        auto closed_edges=[&](SourceRayIndex& index,bool right,bool mirrored=false) {
            const auto key=mirrored ? at.shifted_quarters(2) : at;
            std::set<paper::EdgeRef,EdgeLess> edges;
            for (bool after:{false,true}) if (const auto e=index.side_at(key,after,right).edge) edges.insert(*e);
            if (const auto hit=index.closed_ray_at(key,right)) {
                for (const auto& edge:hit->incident_edges) edges.insert(edge);
            }
            return edges;
        };
        for (const auto q:tips[1]) for (const auto e:closed_edges(ray(q),false)) for (const auto v:tips[1])
            add({source_,{0,q},{0,v},e});
        for (const auto q:tips[0]) for (const auto e:closed_edges(ray(q),false,true)) for (const auto v:tips[0])
            add({source_,{0,q},{0,v},e,B2Corner::bottom_right});
        for (const auto e:closed_edges(down_,true)) for (const auto q:tips[0]) for (const auto p:tips[0])
            add({source_,{0,q},{0,p},e,B2Corner::top_right});
        for (const auto e:closed_edges(left_,false)) for (const auto q:tips[1]) for (const auto p:tips[1])
            add({source_,{0,q},{0,p},e,B2Corner::top_left});
        for (const auto& entry:contacts) for (const auto& r:b2_rectangles_at_event(polygon_,entry.second,at))
            if (candidate_contained(polygon_,r)) out.candidates.push_back({entry.second,r,false,true,false,false});
    }
    void publish(MaintainedB2Result staged) {
        result_.lifetimes.insert(result_.lifetimes.end(),std::make_move_iterator(staged.lifetimes.begin()),
                                std::make_move_iterator(staged.lifetimes.end()));
        result_.visibility_histories.insert(result_.visibility_histories.end(),
            std::make_move_iterator(staged.visibility_histories.begin()),std::make_move_iterator(staged.visibility_histories.end()));
        result_.candidates.insert(result_.candidates.end(),std::make_move_iterator(staged.candidates.begin()),
                                 std::make_move_iterator(staged.candidates.end()));
    }
};

inline MaintainedB2Result maintained_b2_candidates(const Polygon& polygon,
                                                  const EventAngle& begin=EventAngle::begin()) {
    if (!polygon.holes.empty()) throw std::invalid_argument("maintained B2 currently requires a hole-free polygon");
    MaintainedB2Result result;
    for (std::size_t i=0;i<polygon.outer.size();++i)
        for (const auto& interval:source_active_intervals(polygon,{0,i},begin,begin.shifted_quarters(4))) {
            MaintainedB2Sweep search(polygon,{0,i},interval);
            while (search.advance()) {}
            const auto& part=search.result();
            result.lifetimes.insert(result.lifetimes.end(),part.lifetimes.begin(),part.lifetimes.end());
            result.visibility_histories.insert(result.visibility_histories.end(),
                part.visibility_histories.begin(),part.visibility_histories.end());
            result.candidates.insert(result.candidates.end(),part.candidates.begin(),part.candidates.end());
            result.topology_batches+=part.topology_batches;
            result.visibility_batches+=part.visibility_batches;
        }
    return result;
}
} // namespace projectmir::detail::events
