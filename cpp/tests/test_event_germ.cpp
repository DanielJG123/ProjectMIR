#include "../src/event_germ.hpp"

#include <algorithm>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
namespace ev=projectmir::detail::events;
using ev::EventGerm;
using ev::ExactRational;

void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
template<class Exception,class Function>
void rejects(Function function,const char* message) {
    bool rejected=false;
    try { function(); } catch (const Exception&) { rejected=true; }
    require(rejected,message);
}
ev::EventAngle rational_angle(const ExactRational& value,unsigned quadrant=0) {
    return ev::EventAngle::at(0,quadrant,ev::AlgebraicRoot::rational(value));
}
EventGerm power(EventGerm value,unsigned exponent) {
    EventGerm result=1;
    for (unsigned i=0;i<exponent;++i) result*=value;
    return result;
}

void rational_signs_and_identity() {
    for (bool after:{false,true}) {
        const auto t=EventGerm::variable(rational_angle(1),after);
        const auto epsilon=t-1;
        require(epsilon!=0,"a vanishing germ was mistaken for the zero function");
        require((epsilon>0)==after,"wrong rational one-sided sign");
        require(power(epsilon,2)>0 && power(epsilon,8)>0,"even multiplicity changed sign");
        require((power(epsilon,7)>0)==after,"odd repeated root has wrong sign");
        require((1/epsilon>0)==after,"pole has wrong one-sided sign");
        require((1/(1-t)>0)!=after,"negative denominator lost its sign");
        require((epsilon/(t+2)>0)==after,"quotient has wrong one-sided sign");
        require(t!=1 && t*t!=1,"identity comparison substituted the event value");
        require((t*t-1)/epsilon==t+1,"removable rational zero failed to cancel");
        require(epsilon/epsilon==1 && (epsilon/epsilon).is_constant(),"constant cancellation retained context");
        require((t-t).is_constant() && t-t==0,"zero cancellation retained context");
        const EventGerm large(ExactRational(ev::ExactInteger(1)<<2000));
        require(after ? 1/epsilon>large : 1/epsilon<-large,"pole was numerically truncated");
    }
    const auto t=EventGerm::variable(rational_angle(0));
    const EventGerm small(ExactRational(1)/ExactRational(ev::ExactInteger(1)<<2000));
    require(t>0 && t<small,"infinitesimal was replaced by a numeric perturbation");
    const auto before_cut=EventGerm::variable(rational_angle(0,3),false);
    require(before_cut<0,"directed quadrant cut must use the analytic chart to its left");
}

void quadratic_roots_poles_and_repeated_zeros() {
    const auto square_root_two=ev::EventAngle::at(0,0,
        ev::AlgebraicRoot::quadratic(1,0,-2,ev::RootBranch::upper));
    const auto lower_positive=ev::EventAngle::at(0,2,
        ev::AlgebraicRoot::quadratic(1,-4,2,ev::RootBranch::lower));
    for (bool after:{false,true}) {
        const auto t=EventGerm::variable(square_root_two,after);
        const auto f=t*t-2;
        require(f!=0,"quadratic root polynomial was reduced to zero identically");
        require((f>0)==after,"quadratic-root sign was not differentiated");
        require((1/f>0)==after && power(f,6)>0,"quadratic pole/repeated root sign is wrong");
        require((power(f,5)>0)==after,"high odd multiplicity at irrational root is wrong");
        require((power(f,5)/power(f,4))==f,"high-degree removable zero failed to cancel");
        require((f*t)/f==t,"quadratic factor cancellation changed a rational function");
        require((f/f).is_constant(),"quadratic removable zero retained context");
        const auto s=EventGerm::variable(lower_positive,after);
        const auto descending=s*s-4*s+2;
        require((descending>0)!=after,"lower quadratic branch used the wrong derivative sign");
        require(s>0 && s<1,"quadratic event value's enclosing interval is wrong");
    }
}

void canonical_reduction_and_field_laws() {
    const std::vector<ev::EventAngle> angles{
        rational_angle(0),rational_angle(ExactRational(3)/7,1),
        ev::EventAngle::at(0,0,ev::AlgebraicRoot::quadratic(1,0,-2,ev::RootBranch::upper))};
    for (const auto& angle:angles) for (bool after:{false,true}) {
        const auto t=EventGerm::variable(angle,after);
        const auto a=(t+1)/(t+2),b=(t*t+3)/(t-1),c=(2*t-7)/(t*t+1);
        require((a+b)+c==a+(b+c),"addition associativity failed");
        require(a*(b+c)==a*b+a*c,"distributivity failed");
        require(a*b==b*a && (a*b)*c==a*(b*c),"multiplication field laws failed");
        require((a/b)*b==a && a-a==0,"inverse/cancellation field laws failed");
        require(-(a-b)==b-a && -(-a)==a,"unary sign laws failed");
        require((a+b)-(a+c)==b-c,"common-denominator cancellation failed");
        require((a<b)==(-a>-b),"ordered-field negation is inconsistent");
        require((a<b)==(a*c*c<b*c*c),"positive multiplication reversed order");
        auto compact=a;
        for (unsigned i=0;i<32;++i) {
            compact=(compact*(t+2)*(t+1))/((t+1)*(t+2));
            require(compact==a,"repeated factor cancellation changed value");
            require(compact.numerator_degree()==1 && compact.denominator_degree()==1,
                    "canceled symbolic factors accumulated in the representation");
        }
        require((2*t+2)/(2*t+4)==a,"scalar polynomial normalization failed");
        require((-t-1)/(-t-2)==a,"negative leading coefficient normalization failed");
    }
    const auto t=EventGerm::variable(rational_angle(0));
    std::vector<EventGerm> ordered{t*t,0,t,1};
    std::sort(ordered.begin(),ordered.end(),std::greater<EventGerm>());
    require(ordered==std::vector<EventGerm>{1,t,t*t,0},"generic ordered-field sorting failed");
    EventGerm value;
    value+=2; value*=3; value-=1; value/=5;
    require(value==1 && value.is_constant(),"constant compound arithmetic failed");
}

void contexts_and_zero_division() {
    const auto angle=rational_angle(1);
    const auto t=EventGerm::variable(angle),before=EventGerm::variable(angle,false);
    const auto other_root=EventGerm::variable(rational_angle(2));
    const auto other_quadrant=EventGerm::variable(rational_angle(1,1));
    const auto other_lap=EventGerm::variable(ev::EventAngle::at(1,0,ev::AlgebraicRoot::rational(1)));
    for (const auto& other:{before,other_root,other_quadrant,other_lap}) {
        rejects<std::invalid_argument>([&] { (void)(t+other); },"mixed germ contexts were added");
        rejects<std::invalid_argument>([&] { (void)(t*other); },"mixed germ contexts were multiplied");
        rejects<std::invalid_argument>([&] { (void)(t/other); },"mixed germ contexts were divided");
        rejects<std::invalid_argument>([&] { (void)(t==other); },"identity ignored different contexts");
        rejects<std::invalid_argument>([&] { (void)(t<other); },"ordering ignored different contexts");
        require(t/t+other==1+other,"a canceled constant could not enter another context");
        require((t-t)*other==0,"a canceled zero could not enter another context");
    }
    rejects<std::domain_error>([&] { (void)(t/0); },"division by constant zero accepted");
    rejects<std::domain_error>([&] { (void)(1/(t-t)); },"division by identically zero germ accepted");
    // A zero only at the event is a valid divisor in the one-sided field.
    require((1/(t-1))*(t-1)==1,"a genuine pole was incorrectly rejected");
}
}

int main() {
    try {
        rational_signs_and_identity();
        quadratic_roots_poles_and_repeated_zeros();
        canonical_reduction_and_field_laws();
        contexts_and_zero_division();
        std::cout << "event germ tests passed\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
