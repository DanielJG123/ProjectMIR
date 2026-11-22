#pragma once

// One maintained double staircase supplies all history consumers in Sections
// 4.3--4.5 and 5--6. B3 and F remain separate paper procedures.
#include "maintained_b1.hpp"
#include "maintained_b2.hpp"
#include "maintained_cde.hpp"

namespace projectmir::detail::events {

struct MaintainedFamiliesResult {
    MaintainedB1Result b1;
    MaintainedB2Result b2;
    MaintainedCdeResult cde;
    std::size_t sources{},active_intervals{},topology_batches{},external_batches{},initial_frontier_builds{};
};

class MaintainedFamiliesSweep {
public:
    MaintainedFamiliesSweep(const Polygon& polygon,paper::VertexRef source,
                            const SourceActiveInterval& interval,const std::vector<EEventRoute>& routes)
        : interval_(interval),position_(interval.begin),
          sweep_(polygon,source,interval.begin,interval.end,{true,interval.ends_at_deactivation}),
          b1_(polygon,source,interval,sweep_),b2_(polygon,source,interval,sweep_),
          cde_(polygon,source,interval,routes,sweep_) {}

    // The consumers refer to this exact topology object. Moving the owner
    // would leave those references behind, so ownership is deliberately fixed.
    MaintainedFamiliesSweep(const MaintainedFamiliesSweep&)=delete;
    MaintainedFamiliesSweep& operator=(const MaintainedFamiliesSweep&)=delete;
    MaintainedFamiliesSweep(MaintainedFamiliesSweep&&)=delete;
    MaintainedFamiliesSweep& operator=(MaintainedFamiliesSweep&&)=delete;

    const AutonomousStaircaseSweep& sweep() const {return sweep_;}
    const MaintainedB1Sweep& b1() const {return b1_;}
    const MaintainedB2Sweep& b2() const {return b2_;}
    const MaintainedCdeSweep& cde() const {return cde_;}
    const EventAngle& position() const {return position_;}

    bool advance() {
        if (sweep_.finished()) return false;
        const auto topology=sweep_.next_angle().value_or(interval_.end);
        const auto visibility=b2_.next_external_angle();
        const auto relationship=cde_.next_external_angle();
        std::optional<EventAngle> external=visibility;
        if (relationship && (!external || *relationship<*external)) external=relationship;
        if (external && *external<topology) {
            // Neither consumer may publish until every consumer due at this
            // angle has evaluated its outgoing families successfully. B1's f
            // histories are unaffected by these external-only changes.
            std::optional<MaintainedB2Sweep::Prepared> b2;
            std::optional<MaintainedCdeSweep::Prepared> cde;
            if (visibility && *visibility==*external) b2=b2_.prepare_external(*external);
            if (relationship && *relationship==*external) cde=cde_.prepare_external(*external);
            if (b2) b2_.commit(std::move(*b2),false,true);
            if (cde) cde_.commit(std::move(*cde),false,true);
            position_=*external;++external_batches_;return true;
        }
        MaintainedB1Sweep::Prepared b1;
        MaintainedB2Sweep::Prepared b2;
        MaintainedCdeSweep::Prepared cde;
        EventAngle at=position_;
        const auto advanced=sweep_.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
            at=trace.angle;
            // The old steps stay live throughout ALL three evaluations. A
            // callback exception leaves geometry and all histories unchanged.
            // Equal external/topology keys naturally enter this same callback.
            b1=b1_.prepare(trace,terminal);
            b2=b2_.prepare(trace,terminal);
            cde=cde_.prepare(trace,terminal);
        });
        b1_.commit(std::move(b1),advanced);
        b2_.commit(std::move(b2),advanced,false);
        cde_.commit(std::move(cde),advanced,false);
        position_=at;
        if (advanced) ++topology_batches_;
        return advanced;
    }

    MaintainedFamiliesResult result() const {
        return {b1_.result(),b2_.result(),cde_.result(),1,1,topology_batches_,external_batches_,
                sweep_.work().initial_frontier_builds};
    }
private:
    SourceActiveInterval interval_;
    EventAngle position_;
    AutonomousStaircaseSweep sweep_;
    MaintainedB1Sweep b1_;
    MaintainedB2Sweep b2_;
    MaintainedCdeSweep cde_;
    std::size_t topology_batches_{},external_batches_{};
};

// All reflex sources, each source-active interval, and both pieces of a
// seam-crossing interval are visited. An artificial cut closes all consumers
// at the same key, preserving lifetime endpoints and their boundary candidates.
inline MaintainedFamiliesResult maintained_family_candidates(const Polygon& polygon,
                                                               const EventAngle& begin=EventAngle::begin()) {
    if (!polygon.holes.empty()) throw std::invalid_argument("maintained families require a hole-free polygon");
    const auto routes=prepare_e_routes(polygon,begin);
    MaintainedFamiliesResult result;
    auto append=[](auto& destination,auto& source) {
        destination.insert(destination.end(),std::make_move_iterator(source.begin()),std::make_move_iterator(source.end()));
    };
    for (std::size_t i=0;i<polygon.outer.size();++i) {
        const paper::VertexRef source{0,i};
        const auto intervals=source_active_intervals(polygon,source,begin,begin.shifted_quarters(4));
        if (!intervals.empty()) ++result.sources;
        for (const auto& interval:intervals) {
            MaintainedFamiliesSweep search(polygon,source,interval,routes);
            while (search.advance()) {}
            auto part=search.result();
            ++result.active_intervals;
            result.topology_batches+=part.topology_batches;result.external_batches+=part.external_batches;
            result.initial_frontier_builds+=part.initial_frontier_builds;
            append(result.b1.lifetimes,part.b1.lifetimes);append(result.b1.candidates,part.b1.candidates);
            result.b1.batches+=part.b1.batches;result.b1.closed_contact_tests+=part.b1.closed_contact_tests;
            append(result.b2.lifetimes,part.b2.lifetimes);append(result.b2.candidates,part.b2.candidates);
            append(result.b2.visibility_histories,part.b2.visibility_histories);
            result.b2.topology_batches+=part.b2.topology_batches;result.b2.visibility_batches+=part.b2.visibility_batches;
            append(result.cde.lifetimes,part.cde.lifetimes);append(result.cde.candidates,part.cde.candidates);
            append(result.cde.routes,part.cde.routes);
            result.cde.topology_batches+=part.cde.topology_batches;result.cde.relationship_batches+=part.cde.relationship_batches;
        }
    }
    result.b1.sources=result.sources;result.b1.active_intervals=result.active_intervals;
    return result;
}
} // namespace projectmir::detail::events
