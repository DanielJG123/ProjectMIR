// Scratch stage profiler: replicates solve_maintained / maintained_family_candidates /
// MaintainedFamiliesSweep::advance with wall-clock timers. Not part of the library.
#include <bits/stdc++.h>
#include <boost/intrusive/avltree.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#define private public
#include "maintained_solver.hpp"
#undef private
#include "internal.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>

using namespace projectmir;
using namespace projectmir::detail;
using namespace projectmir::detail::events;
using Clock=std::chrono::steady_clock;

static std::map<std::string,double> T;
static std::map<std::string,std::size_t> N;
struct Timer {
    const char* key; Clock::time_point t0=Clock::now();
    explicit Timer(const char* k):key(k){}
    ~Timer(){T[key]+=std::chrono::duration<double>(Clock::now()-t0).count();++N[key];}
};

int main(int argc,char** argv) {
    std::ifstream in(argv[1]);
    Polygon raw; double x,y; while (in>>x>>y) raw.outer.push_back({x,y});
    const bool paper=argc>2 && std::string(argv[2])=="paper";
    ScopedPaperBreakingConfigurations mode(paper);
    const auto start=Clock::now();
    Polygon polygon;
    {Timer t("0 normalize+validate input"); polygon=normalized_polygon(raw,true); validate_maintained_scope(polygon);}
    std::optional<QuadraticValue> best;
    std::size_t accepted=0;
    auto accept=[&](const AlgebraicRectangle& r) {
        Timer t("9 classify candidates (accept)");
        ++accepted;
        auto c=classify_maintained_candidate(polygon,r);
        if (!best || *best<c.area) best=c.area;
    };
    AreaIncumbent incumbent; ScopedAreaIncumbent pruning(incumbent);
    {Timer t("1 type A"); visit_exact_type_a(polygon,accept);}
    const auto begin=EventAngle::begin();
    std::vector<EEventRoute> routes;
    {Timer t("2 prepare E routes"); routes=prepare_e_routes(polygon,begin);}
    MaintainedFamiliesResult fam;
    for (std::size_t i=0;i<polygon.outer.size();++i) {
        const paper::VertexRef source{0,i};
        std::vector<SourceActiveInterval> intervals;
        {Timer t("3 source active intervals"); intervals=source_active_intervals(polygon,source,begin,begin.shifted_quarters(4));}
        for (const auto& interval:intervals) {
            std::optional<MaintainedFamiliesSweep> s;
            {Timer t("4 sweep construct (initial staircases+families)"); s.emplace(polygon,source,interval,routes);}
            auto& S=*s;
            for (;;) {
                if (S.sweep_.finished()) break;
                EventAngle topology=interval.end;
                std::optional<EventAngle> visibility,relationship;
                {Timer t("5a next topology event (staircase)"); topology=S.sweep_.next_angle().value_or(interval.end);}
                {Timer t("5b next B2 visibility event"); visibility=S.b2_.next_external_angle();}
                {Timer t("5c next CDE relationship event"); relationship=S.cde_.next_external_angle();}
                std::optional<EventAngle> external=visibility;
                if (relationship && (!external || *relationship<*external)) external=relationship;
                if (external && *external<topology) {
                    Timer t("6 external batch (B2/CDE prepare+commit)");
                    std::optional<decltype(S.b2_.prepare_external(*external))> b2;
                    std::optional<decltype(S.cde_.prepare_external(*external))> cde;
                    if (visibility && *visibility==*external) b2=S.b2_.prepare_external(*external);
                    if (relationship && *relationship==*external) cde=S.cde_.prepare_external(*external);
                    if (b2) S.b2_.commit(std::move(*b2),false,true);
                    if (cde) S.cde_.commit(std::move(*cde),false,true);
                    S.position_=*external;++S.external_batches_;continue;
                }
                decltype(S.b1_.prepare(std::declval<const AutonomousSweepTrace&>(),false)) b1;
                decltype(S.b2_.prepare(std::declval<const AutonomousSweepTrace&>(),false)) b2;
                decltype(S.cde_.prepare(std::declval<const AutonomousSweepTrace&>(),false)) cde;
                EventAngle at=S.position_;
                double cb=0;
                const auto t0=Clock::now();
                const auto advanced=S.sweep_.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
                    const auto c0=Clock::now();
                    at=trace.angle;
                    {Timer t("7b family B1 prepare"); b1=S.b1_.prepare(trace,terminal);}
                    {Timer t("7c family B2 prepare"); b2=S.b2_.prepare(trace,terminal);}
                    {Timer t("7d family C/D/E prepare"); cde=S.cde_.prepare(trace,terminal);}
                    cb+=std::chrono::duration<double>(Clock::now()-c0).count();
                });
                T["7a staircase advance+certify (excl. families)"]+=std::chrono::duration<double>(Clock::now()-t0).count()-cb;
                ++N["7a staircase advance+certify (excl. families)"];
                {Timer t("8 family commits");
                S.b1_.commit(std::move(b1),advanced);
                S.b2_.commit(std::move(b2),advanced,false);
                S.cde_.commit(std::move(cde),advanced,false);}
                S.position_=at;
                if (advanced) ++S.topology_batches_;
                if (!advanced) break;
            }
            const auto part=S.result();
            for (const auto& c:part.b1.candidates) accept(c.rectangle);
            for (const auto& c:part.b2.candidates) accept(c.rectangle);
            for (const auto& c:part.cde.candidates) accept(c.rectangle);
        }
    }
    {Timer t("A type B3 (full turn per reflex pair x edge)");
        visit_exact_b3_candidates(polygon,[&](const auto& c){
            const auto c0=Clock::now(); accept(c.rectangle);
            T["A type B3 (full turn per reflex pair x edge)"]-=std::chrono::duration<double>(Clock::now()-c0).count();});}
    {Timer t("B type F (full turn)");
        const auto f=paper_f_candidates(polygon,begin);
        for (const auto& c:f.candidates) {
            const auto c0=Clock::now(); accept(c.rectangle);
            T["B type F (full turn)"]-=std::chrono::duration<double>(Clock::now()-c0).count();}}
    const double total=std::chrono::duration<double>(Clock::now()-start).count();
    std::printf("{\"total\":%.4f,\"accepted\":%zu,\"stages\":{",total,accepted);
    bool first=true;
    for (const auto& [k,v]:T) {std::printf("%s\"%s\":[%.4f,%zu]",first?"":",",k.c_str(),v,N[k]);first=false;}
    std::printf("}}\n");
}
