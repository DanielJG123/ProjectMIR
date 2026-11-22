#include "../src/maintained_cde.hpp"
#include "../src/paper_f.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir::detail::events;
using projectmir::Polygon;
void require(bool c,const char* message) {if (!c) throw std::runtime_error(message);}
EventAngle at(const ExactRational& t) {return EventAngle::at(0,0,AlgebraicRoot::rational(t));}
void finite_c1_and_d2_boundary() {
    const Polygon p{{{-6,4},{-2,0},{8,-5},{8,9},{2,9},{1,5},{0,9},{-6,9}}, {}};
    const PaperFamily c1{PaperSubtype::C1,{side(2,{0,5}),corner(0,{0,0}),corner(2,{0,2})}};
    const auto candidates=paper_family_at_event(p,c1,at(0));
    require(std::any_of(candidates.begin(),candidates.end(),[](const auto& c) {
        return c.rectangle.area()==50 && c.endpoint_branch;
    }),"C1 lost its finite oblique endpoint branch");
    const Polygon d{{{-4,0},{-5,-2},{-1,-3},{0,0},{1,-3},{4,-3},{4,6},
        {1,6},{0,4},{-1,6},{-4,6}}, {}};
    const PaperFamily d2{PaperSubtype::D2,{side(2,{0,8}),side(0,{0,3}),corner(3,{0,10}),corner(2,{0,5})}};
    const auto boundary=certify_paper_family(d,d2,at(0),at(ExactRational(1)/100));
    require(std::any_of(boundary.begin(),boundary.end(),[](const auto& c) {
        return c.rectangle.angle==EventAngle::begin() && c.rectangle.area()==32 &&
            std::find(c.additional_contacts.begin(),c.additional_contacts.end(),PaperContact{0,0,0})!=c.additional_contacts.end();
    }),"D2 lost the additional bottom-left corner while retaining its bottom tip");
    const PaperFamily e3{PaperSubtype::E3,{side(2,{0,8}),corner(3,{0,10}),corner(0,{0,0}),corner(1,{0,5})}};
    const auto shared=certify_paper_family(d,e3,at(0),at(ExactRational(1)/100));
    require(std::any_of(shared.begin(),shared.end(),[&](const auto& c) {
        const auto types=paper_candidate_types(d,c);
        return c.rectangle.angle==EventAngle::begin() && c.rectangle.area()==32 &&
            std::find(c.additional_contacts.begin(),c.additional_contacts.end(),PaperContact{2,0,5})!=c.additional_contacts.end() &&
            types[static_cast<unsigned>(projectmir::RectangleType::D)] && types[static_cast<unsigned>(projectmir::RectangleType::F)];
    }),"E3 lost the additional TR corner shared with D1/F2");
}
void cde_lifetimes_and_routes() {
    const Polygon p{{{-11,-9},{1,0},{12,-10},{2,2},{13,11},{0,3},{-10,12},{-2,0}}, {}};
    const auto routes=prepare_e_routes(p);
    require(!routes.empty(),"E preparation found no nested-ray descriptors");
    for (const auto& route:routes) {
        require(route.producer_angle==route.angle.shifted_quarters(route.from_right ? -1 : 1),
            "E route lost its producer/recipient angle transformation");
        require(route.producer!=route.opposite,"E route has identical producer and opposite tips");
    }
    const auto result=maintained_cde_candidates(p);
    std::array<std::size_t,10> counts{};
    for (const auto& life:result.lifetimes) {
        ++counts[static_cast<std::size_t>(life.family.subtype)];
        require(life.begin<=life.end,"C/D/E lifetime reversed");
    }
    std::cout<<"C/D/E lifetimes:";for (auto n:counts) std::cout<<' '<<n;
    std::cout<<"; routes "<<result.routes.size()<<"; candidates "<<result.candidates.size()<<'\n';
    require(counts[0] && counts[1] && counts[2] && counts[3] && counts[4],"C/D event families were not generated");
    require(counts[5] && counts[6] && counts[7],"E paired-oblique families were not generated");
    require(!result.candidates.empty(),"C/D/E histories did not reach rectangle evaluation");
    for (const auto& c:result.candidates) require(algebraic_rectangle_contained(p,c.rectangle),"C/D/E emitted invalid geometry");
}
void e_relation_loss_and_cyclic_route() {
    // At theta=0, lambda(q)=delta(v)=(5,0) on edge 3. The two
    // obliques remain alive; their feasible pairing ends at this incidence.
    const Polygon original{{{-10,-8},{.5,-8.5},{2,-2},{2.5,-2.5},{8,3},{5,4},
        {9,7},{10,10},{1,10},{0,6},{-1,10},{-10,10},{-10,4},{-4,3},
        {-7,1},{-1,0},{-10,-2}}, {}};
    for (unsigned turn=0;turn<2;++turn) {
    Polygon p=original;
    if (turn) for (auto& vertex:p.outer) vertex={1024-2*vertex.y,-2048+2*vertex.x};
    const auto zero=at(0).shifted_quarters(turn);
    const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1000)).shifted_quarters(turn);
    const auto routes=prepare_e_routes(p,begin);
    MaintainedCdeSweep search(p,{0,9},{begin,at(ExactRational(1)/1000).shifted_quarters(turn),false,false},routes);
    bool relation=false;
    while (!search.sweep().finished()) {
        const auto before=search.result().lifetimes.size();search.advance();
        if (search.position()!=zero) continue;
        for (std::size_t i=before;i<search.result().lifetimes.size();++i) {
            const auto& life=search.result().lifetimes[i];
            if (life.family.subtype==PaperSubtype::E1 && search.sweep().state().live(life.left_step) &&
                search.sweep().state().live(life.right_step)) relation=true;
        }
    }
    require(relation,"E relation loss did not close a family on surviving obliques");
    require(std::any_of(search.result().routes.begin(),search.result().routes.end(),[&](const auto& route) {
        return route.event.angle==zero && route.event.from_right && route.event.producer.vertex==5 &&
            route.event.opposite.vertex==15 && route.event.edge.edge==3 && route.recipient.vertex==9 &&
            route.event.producer_angle==zero.shifted_quarters(-1);
    }),"cross-source E event did not cross the cut from v to u with its quarter-turn mapping");
    require(std::any_of(search.result().candidates.begin(),search.result().candidates.end(),[&](const auto& c) {
        return c.rectangle.angle==zero && c.rectangle.area()==(turn ? 144 : 36);
    }),"E relation-boundary candidate was lost");
    }
}
void c_root_alignment_boundary() {
    const Polygon p{{{-10,-8},{.5,-8.5},{2,-2},{2.5,-2.5},{8,2},{5,3},
        {11,2},{11,12},{1,12},{0,8},{-1,12},{-10,12},{-10,6},{-4,5},
        {-7,4},{-1,3},{-10,-2}}, {}};
    const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1000));
    const std::vector<EEventRoute> routes;
    MaintainedCdeSweep search(p,{0,9},{begin,at(ExactRational(1)/1000),false,false},routes,false);
    while (search.advance()) {}
    bool old_family=false,candidate=false,clamp=false;
    for (const auto& life:search.result().lifetimes)
        if (life.family.subtype==PaperSubtype::C3 && life.end==at(0) &&
            std::find(life.family.contacts.begin(),life.family.contacts.end(),side(0,{0,5}))!=life.family.contacts.end()) old_family=true;
    for (const auto& c:search.result().candidates) {
        if (c.family.subtype==PaperSubtype::C3 && c.rectangle.angle==at(0) && c.rectangle.area()==60)
            candidate=true;
        if (c.family.subtype==PaperSubtype::C2 && c.rectangle.angle==at(0) && c.rectangle.area()==ExactRational(135)/2 &&
            std::find(c.family.contacts.begin(),c.family.contacts.end(),corner(0,{0,14}))!=c.family.contacts.end()) clamp=true;
    }
    require(old_family && candidate,"C-4 lost the old root-tip family at lower-tip alignment");
    require(clamp,"C1 clamp to the active oblique was not retained by its C2 boundary owner");
    // Source lambda(u) crosses vertex 7 at tan(theta)=4/11. The same
    // consumer must close every old top-foot-edge history and open the new one.
    const auto ray=at(ExactRational(4)/11);
    MaintainedCdeSweep foot(p,{0,9},{at(ExactRational(1)/3),at(ExactRational(2)/5),false,false},routes,false);
    while (foot.advance()) {}
    bool old_edge=false,new_edge=false;
    for (const auto& life:foot.result().lifetimes) {
        if (life.end==ray && std::find(life.family.contacts.begin(),life.family.contacts.end(),corner(2,{0,6}))!=life.family.contacts.end()) old_edge=true;
        if (life.begin==ray && std::find(life.family.contacts.begin(),life.family.contacts.end(),corner(2,{0,7}))!=life.family.contacts.end()) new_edge=true;
    }
    require(old_edge && new_edge,"C-2 did not intersect family lifetimes with the source ray-foot edge history");
}
void independent_f_on_convex_polygon() {
    const Polygon p{{{0,0},{6,0},{6,4},{0,4}}, {}};
    const auto result=paper_f_candidates(p);
    require(!result.discoveries.empty(),"convex F generator had no events");
    std::size_t pair=0,triple=0;
    for (const auto& d:result.discoveries) {pair+=d.kind==FEventKind::pair_alignment;triple+=d.kind==FEventKind::nested_ray;}
    std::cout<<"F discoveries: "<<pair<<" pair, "<<triple<<" nested; "<<result.candidates.size()<<" candidates\n";
    require(pair && triple,"one of F's two event procedures was omitted");
    bool optimum=false;
    for (const auto& c:result.candidates) {
        require(algebraic_rectangle_contained(p,c.rectangle),"F emitted invalid geometry");
        require(c.rectangle.area()<=24,"F exceeded the polygon area");
        optimum|=c.rectangle.area()==24;
    }
    require(optimum,"F failed to recover the analytic convex optimum");
    const PaperFamily flat{PaperSubtype::F2,{corner(3,{0,2}),corner(2,{0,2}),corner(0,{0,0}),corner(1,{0,0})}};
    const auto parallel=paper_family_at_event(p,flat,at(0));
    require(std::any_of(parallel.begin(),parallel.end(),[](const auto& c){return c.rectangle.area()==24;}),
        "rank-two parallel F contacts lost their finite endpoint solution");
    const Polygon rotated{{{0,0},{6,8},{2,11},{-4,3}}, {}};
    const auto angled=paper_f_candidates(rotated,at(ExactRational(1)/3));
    require(std::any_of(angled.candidates.begin(),angled.candidates.end(),[](const auto& c){return c.rectangle.area()==50;}),
        "F lost a rotated analytic optimum across a shifted full-turn cut");
}
}
int main() {
    try {
        finite_c1_and_d2_boundary();
        cde_lifetimes_and_routes();
        c_root_alignment_boundary();
        e_relation_loss_and_cyclic_route();
        independent_f_on_convex_polygon();
        std::cout<<"paper generator tests passed\n";
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
