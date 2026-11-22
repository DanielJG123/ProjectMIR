#include "../src/maintained_solver.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace projectmir;
using namespace projectmir::detail::events;
void require(bool condition,const char* message) {if (!condition) throw std::runtime_error(message);}
EventAngle at(const ExactRational& t) {return EventAngle::at(0,0,AlgebraicRoot::rational(t));}
bool has(const PaperCandidate& c,PaperContact contact) {
    return std::find(c.additional_contacts.begin(),c.additional_contacts.end(),contact)!=c.additional_contacts.end();
}
void rank_and_clipping() {
    // At theta=0 L=0,B=0,T=6 leaves R free. The notch at (4,3),
    // NOT an endpoint of a determining edge, limits R to4 and area to24.
    // All finite endpoint-only branches of the three supports miss this maximum.
    const Polygon p{{{0,0},{10,0},{11,1},{4,3},{12,4},{10,6},{0,6}}, {}};
    validate_maintained_scope(p);
    const PaperFamily linear{PaperSubtype::F1,{corner(3,{0,6}),corner(0,{0,0}),corner(2,{0,5})}};
    const auto at_zero=paper_family_at_event(p,linear,at(0));
    require(std::any_of(at_zero.begin(),at_zero.end(),[](const auto& c){return c.rectangle.area()==24 && has(c,side(1,{0,3}));}),
            "linear family lost clipping at a non-determining reflex vertex");
    const auto interval=certify_paper_family(p,linear,at(0),at(ExactRational(1)/100));
    require(std::any_of(interval.begin(),interval.end(),[](const auto& c){return c.rectangle.angle==at(0) && c.rectangle.area()==24;}),
            "singular interval endpoint lost its fixed-angle constrained solution");
    // At zero both top corners are on the same top edge and both bottom
    // corners on the same bottom edge: rank2, two free horizontal positions.
    const PaperFamily rank_two{PaperSubtype::F2,{corner(3,{0,5}),corner(2,{0,5}),corner(0,{0,0}),corner(1,{0,0})}};
    const auto two=paper_family_at_event(p,rank_two,at(0));
    require(std::any_of(two.begin(),two.end(),[](const auto& c){return c.rectangle.area()==24 && has(c,side(1,{0,3}));}),
            "rank-two branch failed to reach an incidence-constrained optimum");
    // All branches that survive must satisfy the ORIGINAL finite supports;
    // rank completion must not invent an unconstrained feasible rectangle.
    for (const auto& c:two) require(paper_family_detail::realizes(p,rank_two.contacts,c.rectangle) &&
        algebraic_rectangle_contained(p,c.rectangle),"exceptional branch lost its original contacts");
}
void repeated_side_and_dihedral_roles() {
    // C1's second top side-contact (journal Fig2 C1-1) exists only at theta0.
    // At zero its free corner has A(L)=(6-L)(4+L), with maximum25 at L=1.
    const Polygon original{{{-2,2},{2,-2},{9,-1},{8,2},{4,6},{4,4},{3.5,7},
                             {2.5,8},{2,4},{1,7.25},{-3,6}}, {}};
    const PaperFamily base{PaperSubtype::C1,{side(2,{0,8}),corner(0,{0,0}),corner(2,{0,3})}};
    for (bool reflection:{false,true}) for (unsigned turn=0;turn<4;++turn) {
        Polygon p=original;PaperFamily f=base;
        std::size_t witness=5;
        if (reflection) {
            for(auto& point:p.outer) point.x=-point.x;
            std::reverse(p.outer.begin(),p.outer.end());
            const auto n=p.outer.size();witness=n-1-witness;
            for(auto& c:f.contacts) {
                if(c.feature<4) {c.feature=std::array<unsigned,4>{1,0,3,2}[c.feature];c.index=(n+n-2-c.index)%n;}
                else {c.feature=4+std::array<unsigned,4>{0,3,2,1}[c.feature-4];c.index=n-1-c.index;}
            }
        }
        for(unsigned q=0;q<turn;++q) for(auto& point:p.outer) point={-point.y,point.x};
        validate_maintained_scope(p);
        const auto zero=at(0).shifted_quarters(turn);
        const auto begin=EventAngle::at(-1,3,AlgebraicRoot::rational(1000)).shifted_quarters(turn);
        const auto end=at(ExactRational(1)/1000).shifted_quarters(turn);
        const auto candidates=certify_paper_family(p,f,begin,end);
        require(std::any_of(candidates.begin(),candidates.end(),[&](const auto& c) {
            return c.rectangle.angle==zero && c.rectangle.area()==25 && has(c,side(2,{0,witness}));
        }),"C1 second-top BC lost under a directed reflection/quarter-turn");
    }
}
void cross_type_boundary_classification() {
    // At zero this E3 determining set gains its fourth corner; it must survive
    // both D and F output masks. Contact classification uses realized geometry.
    const Polygon p{{{-4,0},{-5,-2},{-1,-3},{0,0},{1,-3},{4,-3},{4,6},
        {1,6},{0,4},{-1,6},{-4,6}}, {}};
    const PaperFamily family{PaperSubtype::E3,{side(2,{0,8}),corner(3,{0,10}),corner(0,{0,0}),corner(1,{0,5})}};
    const auto candidates=paper_family_at_event(p,family,at(0));
    bool found=false;
    for(const auto& c:candidates) if(c.rectangle.area()==32) {
        const auto classified=classify_maintained_candidate(p,c.rectangle);
        require(classified.types[3] && classified.types[5],"E3 boundary lost D/F realized labels");
        require(std::count_if(classified.contacts.begin(),classified.contacts.end(),[](const auto& q){return q.kind==ContactKind::side_at_reflex_vertex;})>=2,
                "multiple side witnesses lost during exact classification");
        found=true;
    }
    require(found,"shared D/E/F boundary fixture failed");
}
void higher_degree_ranking() {
    const auto r=AlgebraicRoot::real_roots({-2,0,0,0,0,0,0,0,1}).back();
    const auto x=QuadraticValue::generator(r);
    const auto square=QuadraticValue::generator(AlgebraicRoot::real_roots({-2,0,0,0,1}).back());
    require(x*x==square,"degree-eight value resultant lost an exact cross-key tie");
    const auto y=QuadraticValue::generator(AlgebraicRoot::real_roots({-3,0,0,0,0,0,0,0,1}).back());
    require(x<y && 1/x>1/y,"exact enclosure fast path changed cross-key ordering");
    const auto value=1/(x+1);
    require(value.as_root()==value.as_root() && value>0 && value<1,"cached value polynomial changed rational function value");
}
void cyclic_f_roles() {
    const Polygon p{{{0,0},{6,0},{1,4}}, {}};
    const PaperFamily base{PaperSubtype::F1,{corner(0,{0,0}),corner(3,{0,2}),corner(2,{0,1})}};
    const auto begin=at(ExactRational(1)/3);
    for (unsigned shift=0;shift<4;++shift) {
        auto family=base;
        for (auto& contact:family.contacts) contact.feature=(contact.feature+shift)%4;
        for (bool full_scan:{false,true}) {
            QuadraticValue maximum=0;
            for (const auto& c:certify_paper_family(p,family,begin,begin.shifted_quarters(4),full_scan))
                if (maximum<c.rectangle.area()) maximum=c.rectangle.area();
            require(maximum==6,"full-turn cyclic F relabelling or BC ownership changed the analytic optimum");
        }
    }
}
void f2_finite_endpoint() {
    // Before the rational rotation: [0,24] x [0,12], area 288. Its top
    // corners hit finite edge endpoints. The rotation/scaling (2x-y,x+2y)
    // puts this regular F2 BC at t=1/2, away from a chart or lifetime cut.
    const Polygon p{{{-9,3},{36,-12},{52,36},{36,48},{-12,24}}, {}};
    const PaperFamily family{PaperSubtype::F2,
        {corner(0,{0,0}),corner(1,{0,1}),corner(2,{0,2}),corner(3,{0,4})}};
    for (bool full_scan:{false,true}) {
        const auto candidates=certify_paper_family(p,family,at(ExactRational(49)/100),
                                                  at(ExactRational(51)/100),full_scan);
        require(std::any_of(candidates.begin(),candidates.end(),[](const auto& c) {
            return c.rectangle.angle==at(ExactRational(1)/2) && c.rectangle.area()==1440;
        }),"regular F2 finite-endpoint BC was lost when other BCs were delegated");
    }
}
}
int main() {
    try {rank_and_clipping();repeated_side_and_dihedral_roles();cross_type_boundary_classification();higher_degree_ranking();cyclic_f_roles();f2_finite_endpoint();
         std::cout<<"candidate coverage regressions passed\n";}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
