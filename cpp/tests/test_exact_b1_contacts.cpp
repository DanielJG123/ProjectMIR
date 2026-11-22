#include "../src/exact_b1_contacts.hpp"

#include <array>
#include <iostream>
#include <optional>
#include <stdexcept>

namespace {
namespace ev = projectmir::detail::events;
using projectmir::Polygon;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void contact_activation_and_role_geometry() {
    const Polygon cross{{{0,2},{2,2},{2,0},{4,0},{4,2},{6,2},
                          {6,4},{4,4},{4,6},{2,6},{2,4},{0,4}}, {}};
    const std::array<std::size_t,4> reflex{1,4,7,10};
    bool found=false;
    std::optional<projectmir::paper::VertexRef> witness_source;
    for (const auto source_index : reflex)
        for (const auto& t : std::array<ev::ExactRational,7>{
                 ev::ExactRational(1)/3,ev::ExactRational(1)/2,
                 ev::ExactRational(3)/4,ev::ExactRational(1),
                 ev::ExactRational(4)/3,ev::ExactRational(2),
                 ev::ExactRational(3)}) {
            const projectmir::paper::VertexRef source{0,source_index};
            const auto left=ev::exact_staircase(cross,source,0,t);
            const auto right=ev::exact_staircase(cross,source,1,t);
            const auto contacts=ev::exact_b1_contact_possibilities(cross,left,right);
            for (const auto& contact : contacts) {
                found=true;
                witness_source=source;
                require(contact.top==source,"B1 top role differs from source");
                require(contact.left!=contact.bottom && contact.bottom!=contact.right &&
                        contact.left!=contact.right,"B1 side roles collapsed");
                require(ev::exact_top_contact_active(cross,source,0,t),
                        "B1 emitted where source cannot support the top side");
            }
        }
    require(found,"cross polygon yielded no exact double-staircase B1 contact set");
    const ev::ExactEventCatalogue catalogue(cross);
    const auto intervals=ev::exact_b1_structural_intervals(cross,*witness_source,catalogue);
    require(!intervals.empty(),"B1 contact set did not produce a structural interval");
    for (const auto& interval : intervals) {
        require(interval.begin<interval.end,"B1 structural interval is not open-cell supported");
        require(interval.contacts.top==*witness_source,"B1 interval changed its directed source");
        bool observed_inside=false;
        const auto& moments=catalogue.moments();
        for (std::size_t i=0; i+1<moments.size(); ++i) {
            if (moments[i].angle<interval.begin || interval.end<moments[i+1].angle) continue;
            const auto t=ev::rational_chart_between(moments[i].angle,moments[i+1].angle);
            const unsigned q=moments[i].angle.quadrant();
            const auto left=ev::exact_staircase(cross,*witness_source,q,t);
            const auto right=ev::exact_staircase(cross,*witness_source,(q+1)%4,t);
            const auto present=ev::exact_b1_contact_possibilities(cross,left,right);
            for (const auto& contact : present)
                observed_inside |= ev::b1_key(contact)==ev::b1_key(interval.contacts);
            if (observed_inside) break;
        }
        require(observed_inside,"B1 interval has no matching exact interior contact witness");
    }
}

void malformed_double_snapshot_rejected() {
    const Polygon polygon{{{0,0},{8,0},{8,2},{3,2},{3,6},{0,6}}, {}};
    require(!ev::exact_top_contact_active(polygon,{0,0},0,ev::ExactRational(1)/3),
            "convex source was accepted as a B1 top-side reflex contact");
    const auto left=ev::exact_staircase(polygon,{0,3},0,ev::ExactRational(1)/3);
    const auto wrong=ev::exact_staircase(polygon,{0,3},0,ev::ExactRational(1)/3);
    try { (void)ev::exact_b1_contact_possibilities(polygon,left,wrong); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("B1 accepted two staircases with the same directed orientation");
}
} // namespace

int main() {
    contact_activation_and_role_geometry();
    malformed_double_snapshot_rejected();
    std::cout << "exact B1 contact-relation tests passed\n";
}
