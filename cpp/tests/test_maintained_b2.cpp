#include "../src/maintained_b2.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
void require(bool condition,const char* message) {if (!condition) throw std::runtime_error(message);}
EventAngle at(const ExactRational& t) {return EventAngle::at(0,0,AlgebraicRoot::rational(t));}

void quartic_algebra() {
    const auto roots=AlgebraicRoot::real_roots({-2,0,0,0,1});
    require(roots.size()==2,"quartic isolation lost a real root");
    const auto x=QuadraticValue::generator(roots.back());
    require(x*x*x*x==2 && x>1 && x<2,"quartic field evaluation failed");
    const auto sqrt2=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require(x*x==sqrt2,"quartic-to-quadratic area comparison failed");
}
void fixed_angle_and_visibility() {
    // Three reflex notches and a bottom-left sloping boundary. At theta=0,
    // top=(0,4), bottom=(1,0), right=(4,2), BL=(-7/2,0); area=30.
    const Polygon polygon{{{-5,3},{-2,-3},{0,-4},{1,0},{2,-4},{8,-3},
        {8,1},{4,2},{8,3},{8,8},{1,8},{0,4},{-1,8},{-5,8}}, {}};
    const ExactB2Contacts c{{0,11},{0,3},{0,7},{0,0}};
    const auto rectangles=b2_rectangles_at_event(polygon,c,at(0));
    require(rectangles.size()==1 && rectangles[0].left==ExactRational(-7)/2 &&
        rectangles[0].area()==30,"B2 line/side reconstruction wrong");
    require(algebraic_rectangle_contained(polygon,rectangles[0]),"constructed B2 rectangle not contained");
    const auto candidates=certify_b2_interval_candidates(polygon,c,at(0),at(ExactRational(1)/10));
    require(!candidates.empty(),"B2 interval produced no candidates");
    for (const auto& candidate:candidates)
        require(algebraic_rectangle_contained(polygon,candidate.rectangle),"B2 emitted an invalid rectangle");
}
void full_turn() {
    const Polygon polygon{{{-11,-9},{1,0},{12,-10},{2,2},{13,11},{0,3},{-10,12},{-2,0}}, {}};
    const auto result=maintained_b2_candidates(polygon);
    std::array<std::size_t,3> producers{};
    for (const auto& lifetime:result.lifetimes) ++producers[static_cast<std::size_t>(lifetime.family.producer)];
    std::cout<<"full B2: "<<producers[0]<<' '<<producers[1]<<' '<<producers[2]
             <<" visibility-only "<<result.visibility_batches<<" candidates "<<result.candidates.size()<<'\n';
    require(producers[0] && producers[1] && producers[2],"a B2 producer form was never visited");
    require(result.visibility_batches>0,"fixture did not exercise a visibility-only event");
    auto maximum=[](const auto& candidates) {
        QuadraticValue area;
        for (const auto& c:candidates) if (area<c.rectangle.area()) area=c.rectangle.area();
        return area;
    };
    const auto shifted=maintained_b2_candidates(polygon,at(ExactRational(1)/3));
    require(maximum(result.candidates)==maximum(shifted.candidates),"B2 maximum changed at full-turn seam");
    bool retained_step=false;
    for (std::size_t u=0;u<polygon.outer.size();++u)
        for (const auto& interval:source_active_intervals(polygon,{0,u},at(0),at(0).shifted_quarters(4))) {
            MaintainedB2Sweep search(polygon,{0,u},interval);
            while (!search.sweep().finished()) {
                const auto count=search.result().lifetimes.size();
                search.advance();
                if (search.sweep().finished()) continue;
                const auto& state=search.sweep().state();
                for (std::size_t i=count;i<search.result().lifetimes.size();++i) {
                    const auto& f=search.result().lifetimes[i].family;
                    if (f.producer!=B2Producer::right_step) continue;
                    if (!state.live(f.step)) continue;
                    retained_step=true;
                }
            }
            require(search.sweep().work().initial_frontier_builds==2,"B2 rebuilt a staircase for visibility changes");
        }
    require(retained_step,"g(q) loss was not observed on a surviving right step");
}
void visibility_edge_outside_left_chain() {
    const Polygon polygon{{{-8,-5},{0,-5},{2,-2},{3,-5},{8,-5},{8,0},
        {4,1},{8,2},{8,8},{1,8},{0,5},{-1,8},{-8,8},{-8,3},{-1,2},{-8,1}}, {}};
    MaintainedB2Sweep search(polygon,{0,10},
        {at(ExactRational(1)/100),at(ExactRational(1)/50),false,false});
    bool absent=false;
    const auto& state=search.sweep().state();
    for (const auto& entry:search.active_families()) {
        const auto& f=entry.second;
        if (f.producer!=B2Producer::right_step) continue;
        bool found=false;
        for (std::optional<InstanceId> id=state.front({{0,10},false});id;id=state.successor(*id))
            found|=state.step(*id).oblique==f.contacts.edge;
        absent|=!found;
    }
    require(absent,"right-step B2 required g(q)'s edge to belong to the left chain");
    while (search.advance()) {}
}
void constrained_visibility_maximum() {
    const Polygon polygon{{{-5,3},{-2,-3},{0,-4},{1,0},{2,-4},{8,-3},
        {8,.5},{4.25,.5},{4.25,1.25},{8,1.25},{4,2},{8,3},{8,8},
        {1,8},{0,4},{-1,8},{-5,8}}, {}};
    const ExactB2Contacts c{{0,14},{0,3},{0,10},{0,0}};
    const auto boundary=EventAngle::at(0,0,AlgebraicRoot::quadratic(13,-8,1,RootBranch::lower));
    // BR hits x=17/4 at 13*t^2-8*t+1=0. The unconstrained area
    // maximum is beyond this incidence, inside the notch.
    const auto candidates=certify_b2_interval_candidates(polygon,c,at(ExactRational(1)/10),at(ExactRational(3)/10));
    require(!candidates.empty(),"visibility fixture emitted no B2 candidates");
    std::size_t best=0;
    for (std::size_t i=1;i<candidates.size();++i)
        if (candidates[best].rectangle.area()<candidates[i].rectangle.area()) best=i;
    require(candidates[best].rectangle.angle==boundary && candidates[best].visibility_boundary &&
        !candidates[best].lifetime_endpoint,"B2 lost a visibility-boundary maximum behind an infeasible MC");
    // Rotate contact roles by pi: the same rectangle is the TR producer,
    // whose visibility query must use C(old top, old left), not C(q,v).
    const ExactB2Contacts tr{c.bottom,c.top,c.lateral,c.edge,B2Corner::top_right};
    const auto rotated=certify_b2_interval_candidates(polygon,tr,
        at(ExactRational(1)/10).shifted_quarters(2),at(ExactRational(3)/10).shifted_quarters(2));
    require(std::any_of(rotated.begin(),rotated.end(),[&](const auto& r) {
        return r.rectangle.angle==boundary.shifted_quarters(2) && r.visibility_boundary &&
            r.rectangle.area()==candidates[best].rectangle.area();
    }),"TR role rotation lost the canonical BL visibility boundary");
    Polygon reflected=polygon;
    for (auto& p:reflected.outer) p.x=-p.x;
    std::reverse(reflected.outer.begin(),reflected.outer.end());
    const auto n=polygon.outer.size();
    const ExactB2Contacts br{{0,n-1-c.top.vertex},{0,n-1-c.bottom.vertex},{0,n-1-c.lateral.vertex},
        {0,(2*n-2-c.edge.edge)%n},B2Corner::bottom_right};
    const auto mirror_begin=EventAngle::at(-1,3,AlgebraicRoot::rational(ExactRational(10)/3));
    const auto mirror_end=EventAngle::at(-1,3,AlgebraicRoot::rational(10));
    const auto mirror_boundary=EventAngle::at(-1,3,AlgebraicRoot::quadratic(1,-8,13,RootBranch::upper));
    const auto mirrored=certify_b2_interval_candidates(reflected,br,mirror_begin,mirror_end);
    require(std::any_of(mirrored.begin(),mirrored.end(),[&](const auto& r) {
        return r.rectangle.angle==mirror_boundary && r.visibility_boundary &&
            r.rectangle.area()==candidates[best].rectangle.area();
    }),"reflected BR form lost its visibility-boundary candidate");
    const ExactB2Contacts tl{br.bottom,br.top,br.lateral,br.edge,B2Corner::top_left};
    const auto mirrored_top=certify_b2_interval_candidates(reflected,tl,
        mirror_begin.shifted_quarters(2),mirror_end.shifted_quarters(2));
    require(std::any_of(mirrored_top.begin(),mirrored_top.end(),[&](const auto& r) {
        return r.rectangle.angle==mirror_boundary.shifted_quarters(2) && r.visibility_boundary &&
            r.rectangle.area()==candidates[best].rectangle.area();
    }),"reflected TL form lost its visibility-boundary candidate");
}
void maintained_producers() {
    const Polygon polygon{{{-10,-10},{0,-10},{1,0},{2,-10},{10,-10},{10,1},
        {2,2},{10,3},{10,10},{1,10},{0,3},{-1,10},{-10,10},{-10,1},{-2,0},{-10,-1}}, {}};
    const SourceActiveInterval interval{at(ExactRational(1)/100),at(ExactRational(1)/4),false,false};
    MaintainedB2Sweep search(polygon,{0,10},interval);
    while (search.advance()) {}
    require(search.active_families().empty(),"B2 terminal cut left histories open");
    require(!search.result().lifetimes.empty(),"B2 sweep did not close any families");
    require(!search.result().candidates.empty(),"B2 maintained families produced no rectangles");
    for (const auto& family:search.result().lifetimes)
        require(interval.begin<=family.family.begin && family.family.begin<=family.end && family.end<=interval.end,
                "B2 lifetime escaped directed interval");
    std::cout<<"B2: "<<search.result().lifetimes.size()<<" lifetimes, "
        <<search.result().visibility_histories.size()<<" visibility histories, "
        <<search.result().candidates.size()<<" candidates\n";
}
}
int main() {
    quartic_algebra();
    fixed_angle_and_visibility();
    maintained_producers();
    full_turn();
    visibility_edge_outside_left_chain();
    constrained_visibility_maximum();
    std::cout<<"maintained B2 tests passed\n";
}
