#include "../src/maintained_b1.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
namespace event_geometry=projectmir::detail::event_geometry;
using projectmir::Polygon;
using projectmir::paper::VertexRef;
void require(bool condition,const char* message) { if (!condition) throw std::runtime_error(message); }
EventAngle at(const ExactRational& t) { return EventAngle::at(0,0,AlgebraicRoot::rational(t)); }
Polygon notches() {
    return {{{-10,-10},{0,-10},{1,0},{2,-10},{10,-10},{10,1},
             {2,2},{10,3},{10,10},{1,10},{0,3},{-1,10},
             {-10,10},{-10,1},{-2,0},{-10,-1}}, {}};
}

void algebraic_ranking_and_laps() {
    const auto a=QuadraticValue::generator(AlgebraicRoot::real_roots({-2,0,0,1}).front());
    const auto b=QuadraticValue::generator(AlgebraicRoot::real_roots({-3,0,0,1}).front());
    require(a<b && a*a<b*b && 1/a>1/b,"cross-key cubic candidate ordering failed");
    const auto twice=QuadraticValue::generator(AlgebraicRoot::real_roots({-16,0,0,1}).front());
    require(twice/2==a,"equal candidate areas in distinct cubic fields failed to tie exactly");
    require((a*a).as_root()==AlgebraicRoot::real_roots({-4,0,0,1}).front(),
            "cubic area value polynomial has the wrong root");
    const auto reducible=QuadraticValue::generator(AlgebraicRoot::real_roots({2,-2,-1,1}).back());
    const auto sqrt2=QuadraticValue::generator(AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper));
    require((1/(reducible-1)).as_root()==(sqrt2+1).as_root(),
            "a pole at another certificate root erased the candidate value");
    const ExactB1Contacts z{{0,10},{0,14},{0,2},{0,6}};
    const ExactB1StructuralInterval interval{z,at(ExactRational(1)/4).shifted_quarters(4),
                                             at(ExactRational(3)/4).shifted_quarters(4)};
    const auto candidates=certify_b1_interval_candidates(notches(),interval);
    require(candidates.size()==3 && candidates[1].rectangle.angle.lap()==1,
            "B1 algebra dropped a stationary angle beyond the zero-turn seam");
}

void alignment_closes_relation_without_retiring_step() {
    const Polygon polygon{{{-10,-10},{0,3},{3,-10},{16,-11},{10,3},{16,14},{8,8},{2,12},{-10,12},{-1,4}}, {}};
    const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1000));
    const SourceActiveInterval interval{begin,at(ExactRational(1)/1000),false,false};
    MaintainedB1Sweep search(polygon,{0,6},interval);
    const auto old=search.active_families();
    require(!old.empty(),"alignment fixture lacks an outgoing B1 family");
    require(search.advance(),"alignment batch missing");
    require(search.sweep().trace().back().rewrites.empty(),"alignment unexpectedly rewrote topology");
    bool closed=false;
    for (const auto& lifetime:search.result().lifetimes) {
        if (lifetime.reason!=B1Closure::relation) continue;
        closed=true;
        require(lifetime.end==EventAngle::begin() && search.sweep().state().live(lifetime.family.step),
                "f(q) relation did not close independently of its surviving step");
        require(lifetime.family.begin==begin,"family birth was moved to its closing event");
    }
    require(closed,"f(q) loss did not finalize its old family");
    while (search.advance()) {}
    require(search.active_families().empty(),"terminal cut left active B1 families");
}

void obstructed_stationary_point_retains_feasible_boundary() {
    // The four side contacts have A(t)=(12+10t+2t^2)/(1+t^2).
    // A vertical notch at x=5/2 blocks BR after t=1/3:
    // x_BR=(2+2t+t^2)/(1+t^2), so 3t^2-4t+1=0.
    // The unconstrained MC sqrt(2)-1 is infeasible; the constrained maximum
    // in [1/4,1/2] is the finite edge contact at t=1/3, with exact area 14.
    const Polygon polygon{{{-10,-10},{0,-10},{1,0},{2,-10},{10,-10},
        {10,0},{2.5,0},{2.5,1},{10,1},{2,2},{10,3},{10,10},{1,10},
        {0,3},{-1,10},{-10,10},{-10,1},{-2,0},{-10,-1}}, {}};
    const ExactB1Contacts z{{0,13},{0,17},{0,2},{0,9}};
    const ExactB1StructuralInterval interval{z,at(ExactRational(1)/4),at(ExactRational(1)/2)};
    const auto limited=certify_b1_interval_candidates(polygon,interval);
    require(!limited.empty() && limited[0].rectangle.area()<14,"fixture no longer needs a feasible-boundary search");
    const auto complete=certify_b1_interval_candidates(polygon,interval,nullptr,true);
    const auto best=largest_certified_b1_candidate(complete);
    require(best && complete[*best].rectangle.angle==at(ExactRational(1)/3) &&
            complete[*best].rectangle.area()==14 && complete[*best].feasibility_boundary &&
            !complete[*best].interval_boundary,"infeasible MC caused the constrained B1 maximum to be lost");
    MaintainedB1Sweep search(polygon,z.top,{interval.begin,interval.end,false,false});
    while (search.advance()) {}
    require(std::any_of(search.result().candidates.begin(),search.result().candidates.end(),[&](const auto& c) {
        return b1_key(c.contacts)==b1_key(z) && c.rectangle.angle==at(ExactRational(1)/3) && c.rectangle.area()==14;
    }),"maintained family did not reach its constrained boundary optimum");
}

void precommit_failure_preserves_geometry() {
    const Polygon polygon{{{-10,-10},{0,3},{3,-10},{5,1},{7.75,-10},{12,14},{8,8},{2,12},{-2,4}}, {}};
    AutonomousStaircaseSweep sweep(polygon,{0,6},
        EventAngle::at(-1,3,AlgebraicRoot::rational(1000)),at(ExactRational(6)/25));
    const auto before=sweep.state().position();
    const auto next=sweep.next_angle();
    const auto generation=sweep.state().next_generation();
    bool called=false;
    try {
        sweep.advance([&](const AutonomousSweepTrace& trace,bool terminal) {
            require(!terminal && !trace.retired.empty(),"precommit fixture lacks retiring steps");
            for (const auto& step:trace.retired) require(sweep.state().live(step.id),"consumer sees a retired step");
            require(sweep.state().position()==before,"consumer runs after topology commit");
            called=true; throw std::runtime_error("intentional consumer failure");
        });
    } catch (const std::runtime_error&) {}
    require(called && sweep.state().position()==before && sweep.next_angle()==next &&
            sweep.state().next_generation()==generation && sweep.trace().empty(),
            "failed consumer committed or consumed the outgoing event");
    require(sweep.advance(),"event could not be retried after consumer failure");
}

void challenge_live_intervals(const Polygon& polygon,VertexRef source) {
    std::size_t preserved=0;
    for (const auto& interval:source_active_intervals(polygon,source,EventAngle::begin(),EventAngle::begin(1))) {
        MaintainedB1Sweep search(polygon,source,interval);
        while (!search.sweep().finished()) {
            const auto begin=search.sweep().state().position();
            const auto end=search.sweep().next_angle().value_or(interval.end);
            if (begin<end) {
                const auto t=rational_chart_between(begin,end);
                const auto left=exact_staircase(polygon,source,begin.quadrant(),t);
                const auto right=exact_staircase(polygon,source,(begin.quadrant()+1)%4,t);
                std::set<B1ContactKey> expected,actual;
                for (const auto& z:exact_b1_contact_possibilities(polygon,left,right)) expected.insert(b1_key(z));
                for (const auto& item:search.active_families()) {
                    const auto& family=item.second;
                    require(family.begin==std::max({interval.begin,family.step_birth,family.tip_birth,family.relation_birth}),
                            "J does not intersect the component lifetimes");
                    if (family.bottom_on_right) continue;
                    const auto f=search.sweep().f(family.contacts.bottom);
                    require(f && f->upper.vertex==family.contacts.right && f->step==family.opposite_step,
                            "consumer f lookup differs from the maintained AVL query");
                    actual.insert(b1_key(family.contacts));
                }
                require(actual==expected,"live B1 relations disagree with independent static reconstruction");
            }
            const auto old=search.active_families();
            search.advance();
            for (const auto& item:search.active_families()) {
                const auto previous=old.find(item.first);
                if (previous==old.end() || b1_key(previous->second.contacts)!=b1_key(item.second.contacts)) continue;
                ++preserved;
                require(previous->second.begin==item.second.begin &&
                        previous->second.tip_birth==item.second.tip_birth &&
                        previous->second.relation_birth==item.second.relation_birth,
                        "an unrelated event reset a surviving family/component history");
            }
        }
    }
    require(preserved>0,"lifetime persistence fixture never crossed an unrelated batch");
}

void general_position_and_transform() {
    Polygon polygon{{{-11,-9},{1,0},{12,-10},{2,2},{13,11},{0,3},{-10,12},{-2,0}}, {}};
    for (std::size_t i=0;i<polygon.outer.size();++i)
        for (std::size_t j=i+1;j<polygon.outer.size();++j)
            for (std::size_t k=j+1;k<polygon.outer.size();++k) {
                const auto a=event_geometry::exact(polygon.outer[i]);
                const auto b=event_geometry::exact(polygon.outer[j]),c=event_geometry::exact(polygon.outer[k]);
                require(event_geometry::cross(event_geometry::difference(b,a),event_geometry::difference(c,a))!=0,
                        "claimed general-position fixture has three collinear vertices");
            }
    const auto expected=QuadraticValue::generator(AlgebraicRoot::quadratic(1,-14,-1,RootBranch::upper));
    const auto original=maintained_b1_candidates(polygon);
    require(original.largest() && original.candidates[*original.largest()].rectangle.area()==expected,
            "general-position polygon lost the analytic B1 maximum");
    for (auto& p:polygon.outer) p={1024-2*p.y,-512+2*p.x};
    const auto transformed=maintained_b1_candidates(polygon,EventAngle::cut(0,1));
    require(transformed.largest() && transformed.candidates[*transformed.largest()].rectangle.area()==4*expected,
            "rotation/translation/scaling changed the maintained B1 optimum");
}

void full_turn_optimum_seam_and_ownership() {
    const auto polygon=notches();
    challenge_live_intervals(polygon,{0,10});
    const auto result=maintained_b1_candidates(polygon);
    const auto best=result.largest();
    require(best.has_value(),"maintained full-turn search produced no B1 rectangles");
    const auto expected=AlgebraicRoot::quadratic(1,-14,-1,RootBranch::upper); // 7+5 sqrt(2)
    require(result.candidates[*best].rectangle.area().as_root()==expected,
            "maintained B1 missed the analytically constructed irrational optimum");
    const auto shifted=maintained_b1_candidates(polygon,at(ExactRational(1)/3));
    require(shifted.largest() && shifted.candidates[*shifted.largest()].rectangle.area().as_root()==expected,
            "moving the full-turn cut changed the exact optimum");
    require(shifted.active_intervals>shifted.sources,"seam test did not split an active interval");
    const ExactB1Contacts z{{0,10},{0,14},{0,2},{0,6}};
    const auto angle=EventAngle::at(0,0,AlgebraicRoot::quadratic(1,2,-1,RootBranch::upper));
    const auto base=b1_rectangle_at_event(polygon,z,angle);
    for (unsigned quarters=0;quarters<4;++quarters) {
        const auto owner=rotate_b1_contacts(z,quarters);
        const auto directed=angle.shifted_quarters(static_cast<int>(quarters));
        const auto r=b1_rectangle_at_event(polygon,owner,directed);
        require(r && r->area()==base->area(),"re-rooted role map changes rectangle area");
        require(std::any_of(result.candidates.begin(),result.candidates.end(),[&](const auto& c) {
            return b1_key(c.contacts)==b1_key(owner) && c.rectangle.angle==directed && c.rectangle.area()==base->area();
        }),"a re-rooted source failed to emit its directed optimum");
    }
    require(std::any_of(result.lifetimes.begin(),result.lifetimes.end(),[](const auto& l) { return l.family.bottom_on_right; }),
            "symmetric bottom-on-right owner was not exercised");
    std::cout<<"maintained B1: "<<result.sources<<" sources, "<<result.active_intervals
             <<" intervals, "<<result.batches<<" batches, "<<result.lifetimes.size()
             <<" family lifetimes; exact maximum = 7 + 5 sqrt(2)\n";
}

void closed_event_only_contacts() {
    const Polygon polygon{{{-10,-10},{0,0},{0.5,-10},{1,0},{10,-10},{3,2},
                            {10,10},{2,4},{-10,10},{-3,3},{-10,2},{-3,1}}, {}};
    const ExactB1Contacts target{{0,7},{0,9},{0,3},{0,5}};
    const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1024));
    MaintainedB1Sweep search(polygon,{0,7},{begin,at(ExactRational(1)/1024),false,false});
    while (search.advance()) {}
    require(std::any_of(search.result().candidates.begin(),search.result().candidates.end(),[&](const auto& c) {
        return b1_key(c.contacts)==b1_key(target) && c.rectangle.angle==EventAngle::begin() &&
               c.rectangle.area()==24 && c.event_only;
    }),"closed patches lost a plateau contact family absent on both sides");
}
}
int main() {
    try {
        algebraic_ranking_and_laps();
        obstructed_stationary_point_retains_feasible_boundary();
        precommit_failure_preserves_geometry();
        alignment_closes_relation_without_retiring_step();
        full_turn_optimum_seam_and_ownership();
        general_position_and_transform();
        closed_event_only_contacts();
        std::cout<<"maintained B1 integration tests passed\n";
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
