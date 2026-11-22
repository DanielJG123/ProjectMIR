// Scratch: per-step timing inside a copy of certify_paper_family, for type F.
#include "maintained_solver.hpp"
#include "internal.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
using Clock=std::chrono::steady_clock;
static std::map<std::string,double> T; static std::map<std::string,std::size_t> NB;
struct TT { const char* k; Clock::time_point t0=Clock::now(); explicit TT(const char* key):k(key){}
    ~TT(){T[k]+=std::chrono::duration<double>(Clock::now()-t0).count();++NB[std::string("#")+k];} };
namespace projectmir::detail::events {
#include "certify_copy.inc"
}
using namespace projectmir; using namespace projectmir::detail; using namespace projectmir::detail::events;
int main(int argc,char** argv) {
    std::ifstream in(argv[1]); Polygon raw; double x,y; while (in>>x>>y) raw.outer.push_back({x,y});
    const Polygon polygon=normalized_polygon(raw,true); const auto begin=EventAngle::begin();
    AreaIncumbent incumbent; ScopedAreaIncumbent scope(incumbent);
    visit_exact_type_a(polygon,[](const AlgebraicRectangle&){});
    maintained_family_candidates(polygon,begin);
    visit_exact_b3_candidates(polygon,[](const auto&){},begin);
    std::map<std::pair<PaperSubtype,PaperContacts>,PaperFamily> families;
    for (const auto& d:discover_paper_f(polygon,begin)) {
        bool diag=false;
        for (const auto a:d.family.contacts) for (const auto b:d.family.contacts)
            if ((a.feature+2)%4==b.feature && a.ring==b.ring && a.index==b.index) diag=true;
        if (diag) continue;
        auto key=d.family.contacts;
        for (unsigned shift=1;shift<4;++shift) { auto r=d.family.contacts; for (auto& c:r) c.feature=(c.feature+shift)%4;
            r=contact_key(std::move(r)); if (r<key) key=std::move(r); }
        families.emplace(std::make_pair(d.family.subtype,key),PaperFamily{d.family.subtype,key});
    }
    const auto t0=Clock::now(); std::size_t n=0;
    for (const auto& e:families) n+=timed_certify(polygon,e.second,begin,begin.shifted_quarters(4),false).size();
    const double total=std::chrono::duration<double>(Clock::now()-t0).count();
    std::printf("{\"families\":%zu,\"candidates\":%zu,\"certify_total\":%.3f",families.size(),n,total);
    for (auto& [k,v]:T) std::printf(",\"%s\":%.3f",k.c_str(),v);
    for (auto& [k,v]:NB) std::printf(",\"%s\":%zu",k.c_str(),v);
    std::printf("}\n");
}
