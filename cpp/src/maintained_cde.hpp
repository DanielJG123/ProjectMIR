#pragma once

// Journal Sections 5--6: event-dependent C/D families and paired-oblique E
// relationships. The geometric sweep remains the sole topology owner.
#include "autonomous_staircase_sweep.hpp"
#include "exact_paper_family.hpp"

namespace projectmir::detail::events {
struct EEventRoute {
    EventAngle angle,producer_angle;
    paper::VertexRef producer,opposite;
    paper::EdgeRef edge;
    bool from_right{};
};

inline bool paper_reflex(const Polygon& polygon,paper::VertexRef v) {
    const auto& ring=interior_detail::ring(polygon,v.ring);const auto i=v.vertex,n=ring.size();
    const auto a=event_geometry::exact(ring[(i+n-1)%n]),b=event_geometry::exact(ring[i]),c=event_geometry::exact(ring[(i+1)%n]);
    return event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,b))<0;
}

// Pre-discover the specific nested-ray events in Section 6. The right event
// is eta(delta(v))=q at recipient theta, a source-v right-chain event at
// theta-pi/2. Its mirror is delta(eta(p))=t in the producer theta+pi/2 frame.
// These are closed visibility-certified L incidences, not arbitrary contact
// tuples. Recipient steps are resolved when their maintained sweep reaches theta.
inline std::vector<EEventRoute> prepare_e_routes(const Polygon& polygon,const EventAngle& begin=EventAngle::begin()) {
    if (!polygon.holes.empty()) throw std::invalid_argument("maintained E routes currently require a hole-free polygon");
    std::vector<EEventRoute> out;
    const auto end=begin.shifted_quarters(4);
    for (std::size_t i=0;i<polygon.outer.size();++i) {
        const paper::VertexRef v{0,i};if (!paper_reflex(polygon,v)) continue;
        const SourceRayIndex left(polygon,v,RayFootKind::left),down(polygon,v,RayFootKind::down);
        for (std::size_t e=0;e<polygon.outer.size();++e) for (bool right:{false,true}) {
            const FixedSupportEndpointIndex index(polygon,v,{0,e},right ? RayFootKind::down : RayFootKind::left,
                                                   right ? &down : &left);
            for (const auto& moment:index.moments()) {
                auto theta=right ? moment.angle : moment.angle.shifted_quarters(-1);
                theta=EventAngle::at(begin.lap(),theta.quadrant(),theta.coordinate());
                if (theta<begin) theta=theta.shifted_quarters(4);
                if (end<theta) continue;
                for (const auto& witness:moment.witnesses) if (paper_reflex(polygon,witness.vertex))
                    out.push_back({theta,theta.shifted_quarters(right ? -1 : 1),v,witness.vertex,{0,e},right});
            }
        }
    }
    std::sort(out.begin(),out.end(),[](const auto& a,const auto& b) {
        return std::tie(a.angle,a.from_right,a.producer.vertex,a.opposite.vertex,a.edge.edge)<
               std::tie(b.angle,b.from_right,b.producer.vertex,b.opposite.vertex,b.edge.edge);
    });
    return out;
}

struct MaintainedPaperLifetime {
    PaperFamily family;
    EventAngle begin,end;
    InstanceId left_step{},right_step{};
};
struct DeliveredERoute {EEventRoute event;paper::VertexRef recipient;InstanceId left_step{},right_step{};};
struct MaintainedCdeResult {
    std::vector<MaintainedPaperLifetime> lifetimes;
    std::vector<PaperCandidate> candidates;
    std::vector<DeliveredERoute> routes;
    std::size_t topology_batches{},relationship_batches{};
};

class MaintainedCdeSweep {
    friend class MaintainedFamiliesSweep;
    using Chains=std::array<std::vector<StepSpec>,2>;
    struct Key {
        PaperSubtype subtype;PaperContacts contacts;InstanceId left{},right{};
        bool operator<(const Key& b) const {return std::tie(subtype,contacts,left,right)<std::tie(b.subtype,b.contacts,b.left,b.right);}
    };
    struct Active {PaperFamily family;EventAngle begin;InstanceId left{},right{};};
    using History=std::map<Key,Active>;
    struct Prepared {History next;MaintainedCdeResult staged;EventAngle at=EventAngle::begin();};
    struct Oblique {
        StepSpec step;bool right;
        ray_shift_detail::GermPoint first,last; // world C_theta, actual finite oblique endpoints
    };
public:
    MaintainedCdeSweep(Polygon polygon,paper::VertexRef source,const SourceActiveInterval& interval,
                       const std::vector<EEventRoute>& routes,bool include_e=true)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),position_(interval.begin),
          owned_sweep_(std::make_unique<AutonomousStaircaseSweep>(polygon_,source,interval.begin,interval.end,
              SweepIntervalLimits{true,interval.ends_at_deactivation})),sweep_(*owned_sweep_),
          left_(polygon_,source,RayFootKind::left),down_(polygon_,source,RayFootKind::down),
          routes_(routes),include_e_(include_e) {
        initialize();
    }
    const AutonomousStaircaseSweep& sweep() const {return sweep_;}
    const MaintainedCdeResult& result() const {return result_;}
    const EventAngle& position() const {return position_;}
    bool advance() {
        if (!owned_sweep_) throw std::logic_error("shared C/D/E consumer must advance through its coordinator");
        if (sweep_.finished()) return false;
        const auto structural=sweep_.next_angle().value_or(interval_.end);
        const auto external=next_external_angle();
        if (external && *external<structural) {
            commit(prepare_external(*external),false,true);return true;
        }
        Prepared pending;
        const auto advanced=sweep_.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
            pending=prepare(trace,terminal);
        });
        commit(std::move(pending),advanced,false);
        return advanced;
    }
private:
    Polygon polygon_;paper::VertexRef source_;SourceActiveInterval interval_;EventAngle position_;
    std::unique_ptr<AutonomousStaircaseSweep> owned_sweep_;
    AutonomousStaircaseSweep& sweep_;SourceRayIndex left_,down_;
    std::vector<EEventRoute> routes_;bool include_e_;
    std::map<std::size_t,SourceRayIndex> rays_;History history_;MaintainedCdeResult result_;
    std::optional<EventAngle> legacy_; // earliest route or first-exit key
    std::optional<std::pair<std::int64_t,std::vector<EventAngle>>> crossings_; // chart, sorted guard crossings

    MaintainedCdeSweep(Polygon polygon,paper::VertexRef source,const SourceActiveInterval& interval,
                       const std::vector<EEventRoute>& routes,AutonomousStaircaseSweep& shared,bool include_e=true)
        : polygon_(std::move(polygon)),source_(source),interval_(interval),position_(interval.begin),sweep_(shared),
          left_(polygon_,source,RayFootKind::left),down_(polygon_,source,RayFootKind::down),
          routes_(routes),include_e_(include_e) {initialize();}
    void initialize() {
        history_=select(chains({}),position_);
        closed(position_,sweep_.initial_closed(),history_,result_);
        deliver(position_,chains({}),result_);
    }
    std::optional<EventAngle> next_external_angle() {
        std::optional<EventAngle> external;
        auto consider=[&](const EventAngle& at) {
            if (position_<at && at<interval_.end && (!external || at<*external)) external=at;
        };
        if (include_e_) {
            const auto route=std::upper_bound(routes_.begin(),routes_.end(),position_,[](const auto& a,const EEventRoute& b){return a<b.angle;});
            if (route!=routes_.end()) consider(route->angle);
            const auto cs=chains({});
            for (bool right:{false,true}) for (const auto& s:cs[right]) {
                const auto lower=right ? s.first : s.last;
                if (lower.kind!=EndpointKind::vertex || !paper_reflex(polygon_,lower.vertex)) continue;
                const auto shift=right ? 0 : 2; // eta(t) or lambda(q)
                const auto key=ray(lower.vertex).next_after(position_.shifted_quarters(shift));
                if (key) consider(key->angle.shifted_quarters(-shift));
            }
        }
        legacy_=external;
        // The C3 root-tip and E pairing guards in select() compare heights
        // across the two chains. Clipped oblique ends below or beside a moving
        // foot or a vertex move continuously, so a guard can change while
        // every step, foot edge and first-exit edge is unchanged. Schedule
        // each such crossing exactly; select() then runs at every guard change.
        // The height functions change only with the chains or the chart.
        if (!crossings_ || crossings_->first!=position_.lap()*4+position_.quadrant())
            crossings_=std::make_pair(position_.lap()*4+position_.quadrant(),guard_crossings());
        const auto& found=crossings_->second;
        const auto next=std::upper_bound(found.begin(),found.end(),position_);
        if (next!=found.end()) consider(*next);
        // Heights are charted per quadrant, so recompute at the next cut.
        consider(EventAngle::cut(position_.lap(),position_.quadrant()+1));
        return external;
    }
    std::vector<EventAngle> guard_crossings() const {
        const auto cs=chains({});
        const auto uy=ray_shift_detail::local_point(interior_detail::vertex(polygon_,source_),position_).y;
        std::array<std::vector<EventGerm>,2> heights{{{uy},{uy}}};
        for (bool right:{false,true}) for (const auto& s:cs[right]) {
            if (const auto o=oblique(s,right,position_)) {heights[right].push_back(o->first.y);heights[right].push_back(o->last.y);}
            for (const auto e:{s.first,s.last}) if (tip(e))
                heights[right].push_back(ray_shift_detail::local_point(interior_detail::vertex(polygon_,e.vertex),position_).y);
        }
        std::vector<EventAngle> out;
        for (const auto& l:heights[0]) for (const auto& r:heights[1]) {
            auto numerator=(l-r).numerator();polynomial_detail::trim(numerator);
            if (numerator.size()<2) continue; // constant: no isolated crossing
            for (auto& root:AlgebraicRoot::real_roots_in(std::move(numerator),ExactRational(0),std::nullopt))
                out.push_back(EventAngle::at(position_.lap(),position_.quadrant(),std::move(root)));
        }
        std::sort(out.begin(),out.end());
        return out;
    }
    Prepared prepare_external(const EventAngle& at) {
        const auto cs=chains({});Prepared pending{select(cs,at),{},at};
        // A guard crossing or chart cut changes no chain, no foot edge and no
        // first-exit edge, and supplies no closed patch. Families that stop
        // qualifying are certified on their closed lifetimes, endpoints
        // included, and new ones are certified from this angle, so the
        // closed-event pool adds nothing here.
        if (!legacy_ || at<*legacy_) {close(pending.next,at,pending.staged);return pending;}
        close(pending.next,at,pending.staged);closed(at,{},pending.next,pending.staged);deliver(at,cs,pending.staged);
        return pending;
    }
    Prepared prepare(const AutonomousSweepTrace& trace,bool terminal) {
        Prepared pending;pending.at=trace.angle;
        const auto after=chains(trace.rewrites);
        if (!terminal) pending.next=select(after,trace.angle);
        close(pending.next,trace.angle,pending.staged);closed(trace.angle,trace.closed,pending.next,pending.staged);
        deliver(trace.angle,chains({}),pending.staged);deliver(trace.angle,after,pending.staged);
        return pending;
    }
    void commit(Prepared pending,bool topology,bool relationship) {
        if (topology) crossings_.reset();
        history_=std::move(pending.next);position_=pending.at;publish(std::move(pending.staged));
        if (topology) ++result_.topology_batches;
        if (relationship) ++result_.relationship_batches;
    }
    SourceRayIndex& ray(paper::VertexRef v) {
        auto found=rays_.find(v.vertex);
        if (found==rays_.end()) found=rays_.emplace(std::piecewise_construct,
            std::forward_as_tuple(v.vertex),std::forward_as_tuple(polygon_,v,RayFootKind::left)).first;
        return found->second;
    }
    bool tip(Endpoint e) const {return e.kind==EndpointKind::vertex && paper_reflex(polygon_,e.vertex);}
    Chains chains(const std::vector<ChainRewrite>& rewrites) const {
        std::map<InstanceId,const ChainRewrite*> starts;
        for (const auto& r:rewrites) starts.emplace(r.outgoing.front(),&r);
        Chains out;const auto& state=sweep_.state();
        for (bool right:{false,true}) for (std::optional<InstanceId> id=state.front({source_,right});id;) {
            const auto it=starts.find(*id);
            if (it==starts.end()) {out[right].push_back(state.step(*id));id=state.successor(*id);}
            else {const auto& r=*it->second;out[right].insert(out[right].end(),r.incoming.begin(),r.incoming.end());id=state.successor(r.outgoing.back());}
        }
        return out;
    }
    std::optional<Oblique> oblique(const StepSpec& step,bool right,const EventAngle& at) const {
        if (!step.oblique) return {};
        auto endpoint=[&](Endpoint e) {
            if (e.kind==EndpointKind::vertex) return ray_shift_detail::local_point(interior_detail::vertex(polygon_,e.vertex),at);
            const bool left=e==Endpoint::left();
            const auto support=(left ? left_ : down_).side_at(at,true,right);
            if (!support.edge) throw std::logic_error("live oblique lacks a source-foot edge");
            if (!right || left) return ray_shift_detail::moving_foot(polygon_,source_,*support.edge,at,!right && left,true);
            const auto edge=interior_detail::edge(polygon_,*support.edge);
            const auto a=ray_shift_detail::local_point(edge.first,at),b=ray_shift_detail::local_point(edge.second,at);
            const auto u=ray_shift_detail::local_point(interior_detail::vertex(polygon_,source_),at);
            return ray_shift_detail::GermPoint{a.x+(u.y-a.y)*(b.x-a.x)/(b.y-a.y),u.y};
        };
        const auto p=endpoint(step.first),q=endpoint(step.last);
        const auto edge=interior_detail::edge(polygon_,*step.oblique);
        const auto a=ray_shift_detail::local_point(edge.first,at),b=ray_shift_detail::local_point(edge.second,at);
        const ray_shift_detail::GermPoint first=right ?
            ray_shift_detail::GermPoint{a.x+(p.y-a.y)*(b.x-a.x)/(b.y-a.y),p.y} :
            ray_shift_detail::GermPoint{p.x,a.y+(p.x-a.x)*(b.y-a.y)/(b.x-a.x)};
        const ray_shift_detail::GermPoint last=right ?
            ray_shift_detail::GermPoint{q.x,a.y+(q.x-a.x)*(b.y-a.y)/(b.x-a.x)} :
            ray_shift_detail::GermPoint{a.x+(q.y-a.y)*(b.x-a.x)/(b.y-a.y),q.y};
        return Oblique{step,right,first,last};
    }
    History select(const Chains& cs,const EventAngle& at) {
        History next;
        auto add=[&](PaperSubtype type,PaperContacts contacts,InstanceId l=0,InstanceId r=0) {
            contacts=contact_key(std::move(contacts));const Key key{type,contacts,l,r};
            const auto old=history_.find(key);next.emplace(key,Active{{type,contacts},old==history_.end() ? at : old->second.begin,l,r});
        };
        const auto tl=left_.side_at(at,true),tr=down_.side_at(at,true,true);
        const auto root_right=cs[1].back();const auto root_left=cs[0].front();
        const auto v=root_right.first;
        const auto uy=ray_shift_detail::local_point(interior_detail::vertex(polygon_,source_),at).y;
        std::array<std::vector<Oblique>,2> obs;
        for (bool right:{false,true}) for (const auto& s:cs[right]) if (auto o=oblique(s,right,at)) obs[right].push_back(*o);
        // C-1/C-2: each left oblique, source right-foot edge, and its own
        // upper/lower tip. Root-step generations split C-3 histories; C-4
        // alignments select the changed intersection with the right root tip.
        if (tr.edge) for (const auto& o:obs[0]) {
            PaperContacts base{side(2,source_),corner(0,*o.step.oblique),corner(2,*tr.edge)};
            add(PaperSubtype::C1,base,o.step.id,root_right.id);
            if (tip(o.step.first)) {auto c=base;c.push_back(side(3,o.step.first.vertex));add(PaperSubtype::C2,c,o.step.id,root_right.id);}
            if (tip(o.step.last)) {auto c=base;c.push_back(side(0,o.step.last.vertex));add(PaperSubtype::C3,c,o.step.id,root_right.id);}
            if (tip(v)) {
                const auto vy=ray_shift_detail::local_point(interior_detail::vertex(polygon_,v.vertex),at).y;
                const auto upper=o.step.first==Endpoint::left() ? uy :
                    ray_shift_detail::local_point(interior_detail::vertex(polygon_,o.step.first.vertex),at).y;
                const auto lower=o.step.last==Endpoint::down() ? o.last.y :
                    ray_shift_detail::local_point(interior_detail::vertex(polygon_,o.step.last.vertex),at).y;
                if (lower<=vy && vy<=upper) {auto c=base;c.push_back(side(0,v.vertex));add(PaperSubtype::C3,c,o.step.id,root_right.id);}
            }
        }
        // The reflected C orientation has BR/TL contacts. With only one
        // side contact it cannot be obtained by re-rooting at another tip.
        if (tl.edge) for (const auto& o:obs[1]) {
            PaperContacts base{side(2,source_),corner(1,*o.step.oblique),corner(3,*tl.edge)};
            add(PaperSubtype::C1,base,root_left.id,o.step.id);
            if (tip(o.step.last)) {auto c=base;c.push_back(side(1,o.step.last.vertex));add(PaperSubtype::C2,c,root_left.id,o.step.id);}
            if (tip(o.step.first)) {auto c=base;c.push_back(side(0,o.step.first.vertex));add(PaperSubtype::C3,c,root_left.id,o.step.id);}
            if (tip(root_left.last)) {
                const auto y=ray_shift_detail::local_point(interior_detail::vertex(polygon_,root_left.last.vertex),at).y;
                if (o.first.y<=y && y<=o.last.y) {auto c=base;c.push_back(side(0,root_left.last.vertex));add(PaperSubtype::C3,c,root_left.id,o.step.id);}
            }
        }
        // D only uses the two endpoint-adjacent steps (Section 5.2).
        if (tl.edge && tr.edge) {
            const PaperContacts base{side(2,source_),corner(3,*tl.edge),corner(2,*tr.edge)};
            if (root_left.oblique) {auto c=base;c.push_back(corner(0,*root_left.oblique));add(PaperSubtype::D1,c,root_left.id,root_right.id);}
            if (root_right.oblique) {auto c=base;c.push_back(corner(1,*root_right.oblique));add(PaperSubtype::D1,c,root_left.id,root_right.id);}
            for (const auto q:{root_left.last,root_right.first}) if (tip(q)) {
                auto c=base;c.push_back(side(0,q.vertex));add(PaperSubtype::D2,c,root_left.id,root_right.id);
            }
        }
        if (!include_e_) return next;
        // Pair by an actual horizontal first-exit incidence, including the
        // active oblique's clipped ends. A y-range overlap alone is insufficient.
        std::vector<std::pair<const Oblique*,const Oblique*>> pairs;
        for (std::size_t i=0,j=0;i<obs[0].size() && j<obs[1].size();) {
            const auto& a=obs[0][obs[0].size()-1-i];const auto& b=obs[1][j];
            if (a.last.y>b.last.y) {++j;continue;}
            if (b.first.y>a.first.y) {++i;continue;}
            pairs.push_back({&a,&b});
            if (a.first.y<b.last.y) ++i;
            else if (b.last.y<a.first.y) ++j;
            else {++i;++j;}
        }
        for (const auto& pair:pairs) {
            const auto& a=*pair.first;const auto& b=*pair.second;
            const auto qy=a.last.y,ty=b.first.y;
            const bool from_right=qy<=ty;
            const auto level=from_right ? ty : qy;
            const auto& target=from_right ? a : b;
            if (level<std::min(target.first.y,target.last.y) || std::max(target.first.y,target.last.y)<level) continue;
            const auto lower=from_right ? b.step.first : a.step.last;
            if (lower.kind==EndpointKind::vertex) {
                const auto support=ray(lower.vertex).side_at(from_right ? at : at.shifted_quarters(2),true);
                if (!support.active || support.edge!=target.step.oblique) continue;
            }
            PaperContacts base{side(2,source_),corner(0,*a.step.oblique),corner(1,*b.step.oblique)};
            add(PaperSubtype::E1,base,a.step.id,b.step.id);
            if (tip(a.step.first)) {auto c=base;c.push_back(side(3,a.step.first.vertex));add(PaperSubtype::E2,c,a.step.id,b.step.id);}
            if (tip(b.step.last)) {auto c=base;c.push_back(side(1,b.step.last.vertex));add(PaperSubtype::E2,c,a.step.id,b.step.id);}
            if (a.step.id==root_left.id && tl.edge) {auto c=base;c.push_back(corner(3,*tl.edge));add(PaperSubtype::E3,c,a.step.id,b.step.id);}
            if (b.step.id==root_right.id && tr.edge) {auto c=base;c.push_back(corner(2,*tr.edge));add(PaperSubtype::E3,c,a.step.id,b.step.id);}
        }
        return next;
    }
    void close(const History& next,const EventAngle& at,MaintainedCdeResult& out) const {
        for (const auto& entry:history_) if (!next.count(entry.first)) {
            const auto& f=entry.second;
            auto candidates=certify_paper_family(polygon_,f.family,f.begin,at);
            out.candidates.insert(out.candidates.end(),std::make_move_iterator(candidates.begin()),std::make_move_iterator(candidates.end()));
            out.lifetimes.push_back({f.family,f.begin,at,f.left,f.right});
        }
    }
    void deliver(const EventAngle& at,const Chains& cs,MaintainedCdeResult& out) const {
        if (!include_e_) return;
        auto found=std::lower_bound(routes_.begin(),routes_.end(),at,[](const auto& r,const auto& a){return r.angle<a;});
        for (;found!=routes_.end() && found->angle==at;++found) for (const auto& l:cs[0]) for (const auto& r:cs[1]) {
            if (!l.oblique || !r.oblique) continue;
            const auto producer=found->from_right ? r.last : l.first;
            const auto opposite=found->from_right ? l.last : r.first;
            if (producer.kind==EndpointKind::vertex && opposite.kind==EndpointKind::vertex &&
                producer.vertex==found->producer && opposite.vertex==found->opposite &&
                (found->from_right ? *r.oblique : *l.oblique)==found->edge)
                out.routes.push_back({*found,source_,l.id,r.id});
        }
    }
    void closed(const EventAngle& at,const std::vector<ClosedStaircasePatch>& patches,const History& next,MaintainedCdeResult& out) const {
        std::map<std::pair<PaperSubtype,PaperContacts>,PaperFamily> families;
        auto add=[&](PaperFamily f) {f.contacts=contact_key(std::move(f.contacts));families.emplace(std::make_pair(f.subtype,f.contacts),f);};
        for (const auto* h:std::array<const History*,2>{&history_,&next}) for (const auto& entry:*h) add(entry.second.family);
        // Closed plateau/vertex contacts can have no open lifetime. Their
        // feature pool is confined to maintained steps and supplied patches.
        std::array<std::set<std::size_t>,2> edges,tips;
        const auto cs=chains({});
        for (bool right:{false,true}) for (const auto& s:cs[right]) {
            if (s.oblique) edges[right].insert(s.oblique->edge);
            for (const auto e:{s.first,s.last}) if (tip(e)) tips[right].insert(e.vertex.vertex);
        }
        for (const auto& patch:patches) for (const auto& node:patch.nodes) {
            if (node.incoming==paper::StaircaseSegmentKind::oblique && node.boundary_edge) edges[patch.chain.right].insert(node.boundary_edge->edge);
            if (node.is_tip && node.polygon_vertex) tips[patch.chain.right].insert(node.polygon_vertex->vertex);
        }
        auto foot_edges=[&](const SourceRayIndex& index,bool right) {
            std::set<std::size_t> result;
            for (bool after:{false,true}) if (const auto e=index.side_at(at,after,right).edge) result.insert(e->edge);
            if (const auto hit=index.closed_ray_at(at,right)) for (const auto e:hit->incident_edges) result.insert(e.edge);
            return result;
        };
        const auto tl=foot_edges(left_,false),tr=foot_edges(down_,true);
        for (const auto e:edges[0]) for (const auto top:tr) {
            PaperContacts base{side(2,source_),corner(0,{0,e}),corner(2,{0,top})};add({PaperSubtype::C1,base});
            for (const auto p:tips[0]) {auto c=base;c.push_back(side(3,{0,p}));add({PaperSubtype::C2,c});}
            for (bool right:{false,true}) for (const auto q:tips[right]) {auto c=base;c.push_back(side(0,{0,q}));add({PaperSubtype::C3,c});}
        }
        for (const auto e:edges[1]) for (const auto top:tl) {
            PaperContacts base{side(2,source_),corner(1,{0,e}),corner(3,{0,top})};add({PaperSubtype::C1,base});
            for (const auto p:tips[1]) {auto c=base;c.push_back(side(1,{0,p}));add({PaperSubtype::C2,c});}
            for (bool right:{false,true}) for (const auto q:tips[right]) {auto c=base;c.push_back(side(0,{0,q}));add({PaperSubtype::C3,c});}
        }
        for (const auto l:tl) for (const auto r:tr) {
            PaperContacts base{side(2,source_),corner(3,{0,l}),corner(2,{0,r})};
            for (bool right:{false,true}) {
                for (const auto q:tips[right]) {auto c=base;c.push_back(side(0,{0,q}));add({PaperSubtype::D2,c});}
                for (const auto e:edges[right]) {auto c=base;c.push_back(corner(right ? 1 : 0,{0,e}));add({PaperSubtype::D1,c});}
            }
        }
        if (include_e_) for (const auto l:edges[0]) for (const auto r:edges[1]) {
            PaperContacts base{side(2,source_),corner(0,{0,l}),corner(1,{0,r})};add({PaperSubtype::E1,base});
            for (bool right:{false,true}) for (const auto p:tips[right]) {auto c=base;c.push_back(side(right ? 1 : 3,{0,p}));add({PaperSubtype::E2,c});}
            for (const auto e:tl) {auto c=base;c.push_back(corner(3,{0,e}));add({PaperSubtype::E3,c});}
            for (const auto e:tr) {auto c=base;c.push_back(corner(2,{0,e}));add({PaperSubtype::E3,c});}
        }
        for (const auto& entry:families) {
            auto candidates=paper_family_at_event(polygon_,entry.second,at);
            out.candidates.insert(out.candidates.end(),std::make_move_iterator(candidates.begin()),std::make_move_iterator(candidates.end()));
        }
    }
    void publish(MaintainedCdeResult staged) {
        result_.lifetimes.insert(result_.lifetimes.end(),std::make_move_iterator(staged.lifetimes.begin()),std::make_move_iterator(staged.lifetimes.end()));
        result_.candidates.insert(result_.candidates.end(),std::make_move_iterator(staged.candidates.begin()),std::make_move_iterator(staged.candidates.end()));
        result_.routes.insert(result_.routes.end(),std::make_move_iterator(staged.routes.begin()),std::make_move_iterator(staged.routes.end()));
    }
};

inline MaintainedCdeResult maintained_cde_candidates(const Polygon& polygon,const EventAngle& begin=EventAngle::begin(),bool include_e=true) {
    if (!polygon.holes.empty()) throw std::invalid_argument("maintained C/D/E currently require a hole-free polygon");
    const auto routes=include_e ? prepare_e_routes(polygon,begin) : std::vector<EEventRoute>{};
    MaintainedCdeResult result;
    for (std::size_t i=0;i<polygon.outer.size();++i)
        for (const auto& interval:source_active_intervals(polygon,{0,i},begin,begin.shifted_quarters(4))) {
            MaintainedCdeSweep sweep(polygon,{0,i},interval,routes,include_e);while(sweep.advance()) {}
            const auto& part=sweep.result();
            result.lifetimes.insert(result.lifetimes.end(),part.lifetimes.begin(),part.lifetimes.end());
            result.candidates.insert(result.candidates.end(),part.candidates.begin(),part.candidates.end());
            result.routes.insert(result.routes.end(),part.routes.begin(),part.routes.end());
            result.topology_batches+=part.topology_batches;result.relationship_batches+=part.relationship_batches;
        }
    return result;
}
} // namespace projectmir::detail::events
