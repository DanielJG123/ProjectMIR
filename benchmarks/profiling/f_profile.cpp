// Scratch: split type F into discovery and per-family certification.
#include "maintained_solver.hpp"
#include "internal.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>

using namespace projectmir;
using namespace projectmir::detail;
using namespace projectmir::detail::events;
using Clock=std::chrono::steady_clock;
static double since(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}

int main(int argc,char** argv) {
    std::ifstream in(argv[1]);
    Polygon raw; double x,y; while (in>>x>>y) raw.outer.push_back({x,y});
    const Polygon polygon=normalized_polygon(raw,true);
    const auto begin=EventAngle::begin();
    // Reproduce the solver's incumbent: A, families and B3 run first, untimed.
    AreaIncumbent incumbent; std::optional<ScopedAreaIncumbent> scope;
    const bool prune=argc<3 || std::string(argv[2])!="noprune";
    if (prune) {
        scope.emplace(incumbent);
        auto accept=[&](const AlgebraicRectangle&){};
        visit_exact_type_a(polygon,accept);
        maintained_family_candidates(polygon,begin);
        visit_exact_b3_candidates(polygon,[](const auto&){},begin);
    }
    const auto pruned_before=incumbent.pruned;
    auto t=Clock::now();
    const auto discoveries=discover_paper_f(polygon,begin);
    const double discover=since(t);
    // Same filter and quotient as paper_f_candidates.
    std::map<std::pair<PaperSubtype,PaperContacts>,PaperFamily> families;
    std::size_t diagonal=0,pair=0,nested=0;
    for (const auto& d:discoveries) {
        (d.kind==FEventKind::pair_alignment ? pair : nested)++;
        bool diag=false;
        for (const auto a:d.family.contacts) for (const auto b:d.family.contacts)
            if ((a.feature+2)%4==b.feature && a.ring==b.ring && a.index==b.index) diag=true;
        if (diag) {++diagonal;continue;}
        auto key=d.family.contacts;
        for (unsigned shift=1;shift<4;++shift) {
            auto rotated=d.family.contacts;
            for (auto& c:rotated) c.feature=(c.feature+shift)%4;
            rotated=contact_key(std::move(rotated));
            if (rotated<key) key=std::move(rotated);
        }
        families.emplace(std::make_pair(d.family.subtype,key),PaperFamily{d.family.subtype,key});
    }
    std::vector<std::pair<double,std::string>> per;
    double certify=0; std::size_t f1=0,f2=0,cands=0,fruitful=0;
    for (const auto& e:families) {
        (e.first.first==PaperSubtype::F1 ? f1 : f2)++;
        t=Clock::now();
        const auto c=certify_paper_family(polygon,e.second,begin,begin.shifted_quarters(4),false);
        const double s=since(t); certify+=s; cands+=c.size(); if (!c.empty()) ++fruitful;
        per.push_back({s,e.first.first==PaperSubtype::F1 ? "F1" : "F2"});
    }
    std::sort(per.rbegin(),per.rend());
    double top10=0; for (std::size_t i=0;i<per.size() && i<10;++i) top10+=per[i].first;
    double f1t=0,f2t=0; for (auto& p:per) (p.second=="F1"?f1t:f2t)+=p.first;
    std::printf("{\"discover_s\":%.3f,\"discoveries\":%zu,\"pair\":%zu,\"nested\":%zu,\"diagonal_rejected\":%zu,"
                "\"families\":%zu,\"F1\":%zu,\"F2\":%zu,\"F1_s\":%.3f,\"F2_s\":%.3f,\"certify_s\":%.3f,\"candidates\":%zu,"
                "\"families_with_candidates\":%zu,\"pruned\":%zu,\"slowest_family_s\":%.3f,\"top10_s\":%.3f,\"median_family_s\":%.4f}\n",
        discover,discoveries.size(),pair,nested,diagonal,families.size(),f1,f2,f1t,f2t,certify,cands,fruitful,incumbent.pruned-pruned_before,
        per.empty()?0:per[0].first,top10,per.empty()?0:per[per.size()/2].first);
}
