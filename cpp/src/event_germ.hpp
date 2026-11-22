#pragma once

// Ordered rational functions of the local rotation parameter, interpreted in
// an open one-sided neighborhood of an exact event. This is an exact ordered
// field, NOT evaluation at a perturbed floating-point angle or at the root.
#include "quadratic_value.hpp"

#include <algorithm>
#include <optional>
#include <vector>

namespace projectmir::detail::events {

namespace germ_detail {
using polynomial_detail::Polynomial;
using polynomial_detail::trim;
using polynomial_detail::add;
using polynomial_detail::multiply;
using polynomial_detail::divide;
using polynomial_detail::gcd;

// The first nonzero derivative at the algebraic root gives the local sign.
// Division by derivative factorials is unnecessary because they are positive.
// A finite nonzero polynomial cannot have all these derivatives vanish.
inline int side_sign(Polynomial polynomial,const AlgebraicRoot& root,bool after) {
    bool odd=false;
    while (!polynomial.empty()) {
        int sign=0;
        if (root.is_polynomial()) sign=root.sign_at(polynomial);
        else {
            const auto t=QuadraticValue::generator(root);
            QuadraticValue value;
            for (auto it=polynomial.rbegin();it!=polynomial.rend();++it)
                value=value*t+QuadraticValue(*it);
            sign=value.sign();
        }
        if (sign) return !after && odd ? -sign : sign;
        for (std::size_t i=1;i<polynomial.size();++i)
            polynomial[i-1]=polynomial[i]*ExactRational(i);
        polynomial.pop_back();
        odd=!odd;
    }
    return 0;
}
} // namespace germ_detail

class EventGerm {
public:
    EventGerm()=default;
    EventGerm(int value) : EventGerm(ExactRational(value)) {}
    EventGerm(ExactRational value) {
        if (value!=0) numerator_.push_back(std::move(value));
    }
    static EventGerm variable(const EventAngle& angle,bool after=true) {
        return make({0,1},{1},Context{angle,after});
    }

    // Constants are context-free and can be shared between helper frontiers.
    // Context is removed after exact cancellation to a rational constant.
    bool is_constant() const noexcept { return !context_; }
    std::size_t numerator_degree() const noexcept {
        return numerator_.empty() ? 0 : numerator_.size()-1;
    }
    std::size_t denominator_degree() const noexcept { return denominator_.size()-1; }
    // Reduced rational function, also reusable by rectangle-area consumers.
    // t remains a variable here, not its value at the contextual event key.
    const germ_detail::Polynomial& numerator() const noexcept { return numerator_; }
    const germ_detail::Polynomial& denominator() const noexcept { return denominator_; }
    int sign() const {
        if (!context_) return numerator_.empty() ? 0 : numerator_.front()<0 ? -1 : 1;
        return germ_detail::side_sign(numerator_,context_->angle.coordinate(),context_->after)*
               germ_detail::side_sign(denominator_,context_->angle.coordinate(),context_->after);
    }
    EventGerm operator-() const {
        EventGerm result=*this;
        for (auto& coefficient:result.numerator_) coefficient=-coefficient;
        return result;
    }
    friend EventGerm operator+(const EventGerm& a,const EventGerm& b) {
        const auto context=common(a,b);
        return make(germ_detail::add(germ_detail::multiply(a.numerator_,b.denominator_),
                                     germ_detail::multiply(b.numerator_,a.denominator_)),
                    germ_detail::multiply(a.denominator_,b.denominator_),context);
    }
    friend EventGerm operator-(const EventGerm& a,const EventGerm& b) { return a+(-b); }
    friend EventGerm operator*(const EventGerm& a,const EventGerm& b) {
        const auto context=common(a,b);
        return make(germ_detail::multiply(a.numerator_,b.numerator_),
                    germ_detail::multiply(a.denominator_,b.denominator_),context);
    }
    friend EventGerm operator/(const EventGerm& a,const EventGerm& b) {
        const auto context=common(a,b);
        if (b.numerator_.empty()) throw std::domain_error("event germ division by identically zero function");
        return make(germ_detail::multiply(a.numerator_,b.denominator_),
                    germ_detail::multiply(a.denominator_,b.numerator_),context);
    }
    EventGerm& operator+=(const EventGerm& other) { return *this=*this+other; }
    EventGerm& operator-=(const EventGerm& other) { return *this=*this-other; }
    EventGerm& operator*=(const EventGerm& other) { return *this=*this*other; }
    EventGerm& operator/=(const EventGerm& other) { return *this=*this/other; }

    // Equality is rational-function identity, NOT equality of values at the
    // event. Thus t-r is nonzero even if r is the rational event coordinate.
    // Context checks happen even when the two formal functions are identical.
    friend bool operator==(const EventGerm& a,const EventGerm& b) {
        (void)common(a,b);
        return a.numerator_==b.numerator_ && a.denominator_==b.denominator_;
    }
    friend bool operator!=(const EventGerm& a,const EventGerm& b) { return !(a==b); }
    friend bool operator<(const EventGerm& a,const EventGerm& b) { return (a-b).sign()<0; }
    friend bool operator>(const EventGerm& a,const EventGerm& b) { return b<a; }
    friend bool operator<=(const EventGerm& a,const EventGerm& b) { return !(b<a); }
    friend bool operator>=(const EventGerm& a,const EventGerm& b) { return !(a<b); }

private:
    struct Context { EventAngle angle; bool after; };
    germ_detail::Polynomial numerator_;
    germ_detail::Polynomial denominator_{1};
    std::optional<Context> context_;

    static std::optional<Context> common(const EventGerm& a,const EventGerm& b) {
        if (a.context_ && b.context_ &&
            (a.context_->angle!=b.context_->angle || a.context_->after!=b.context_->after))
            throw std::invalid_argument("event germs use different directed angles or sides");
        return a.context_ ? a.context_ : b.context_;
    }
    static EventGerm make(germ_detail::Polynomial numerator,germ_detail::Polynomial denominator,
                          std::optional<Context> context) {
        germ_detail::trim(numerator);
        germ_detail::trim(denominator);
        if (denominator.empty()) throw std::domain_error("event germ has an identically zero denominator");
        if (numerator.empty()) return {};
        // Reduced, monic-denominator representation makes identity checks
        // exact and stops canceled factors accumulating through ray/frontier
        // arithmetic. This does not substitute the event's minimal polynomial:
        // t remains a VARIABLE, including when the root is irrational.
        const auto divisor=germ_detail::gcd(numerator,denominator);
        numerator=germ_detail::divide(std::move(numerator),divisor).first;
        denominator=germ_detail::divide(std::move(denominator),divisor).first;
        const ExactRational lead=denominator.back();
        for (auto& coefficient:numerator) coefficient/=lead;
        for (auto& coefficient:denominator) coefficient/=lead;
        EventGerm result;
        result.numerator_=std::move(numerator);
        result.denominator_=std::move(denominator);
        if (result.numerator_.size()>1 || result.denominator_.size()>1) {
            if (!context) throw std::logic_error("nonconstant event germ lacks an angular context");
            result.context_=std::move(context);
        }
        return result;
    }
};

} // namespace projectmir::detail::events
