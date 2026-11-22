#pragma once

#include "exact_number.hpp"
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace projectmir::detail::events {
using ExactInteger = exact_number::Integer;
using ExactRational = exact_number::Rational;

// Shared by event keys and one-sided geometry. Coefficients increase in degree;
// the empty vector is zero. All root counts use exact Sturm arithmetic.
namespace polynomial_detail {
using Polynomial = std::vector<ExactRational>;
inline void trim(Polynomial& p) { while (!p.empty() && p.back()==0) p.pop_back(); }
inline Polynomial add(const Polynomial& a,const Polynomial& b,bool subtract=false) {
    Polynomial result(std::max(a.size(),b.size()));
    for (std::size_t i=0;i<a.size();++i) result[i]+=a[i];
    for (std::size_t i=0;i<b.size();++i) {
        if (subtract) result[i]-=b[i]; else result[i]+=b[i];
    }
    trim(result); return result;
}
inline Polynomial multiply(const Polynomial& a,const Polynomial& b) {
    if (a.empty() || b.empty()) return {};
    Polynomial result(a.size()+b.size()-1);
    for (std::size_t i=0;i<a.size();++i)
        for (std::size_t j=0;j<b.size();++j) result[i+j]+=a[i]*b[j];
    trim(result); return result;
}
inline std::pair<Polynomial,Polynomial> divide(Polynomial a,const Polynomial& b) {
    if (b.empty()) throw std::domain_error("polynomial division by zero");
    Polynomial quotient(a.size()>=b.size() ? a.size()-b.size()+1 : 0);
    while (!a.empty() && a.size()>=b.size()) {
        const std::size_t degree=a.size()-b.size();
        const ExactRational coefficient=a.back()/b.back();
        quotient[degree]=coefficient;
        for (std::size_t i=0;i<b.size();++i) a[i+degree]-=coefficient*b[i];
        trim(a);
    }
    trim(quotient); return {std::move(quotient),std::move(a)};
}
inline Polynomial monic(Polynomial p) {
    trim(p);
    if (!p.empty()) {
        const ExactRational lead=p.back();
        for (auto& c:p) c/=lead;
    }
    return p;
}
inline Polynomial gcd(Polynomial a,Polynomial b) {
    while (!b.empty()) {
        auto r=divide(std::move(a),b).second;
        a=std::move(b); b=std::move(r);
    }
    return monic(std::move(a));
}
inline Polynomial derivative(const Polynomial& p) {
    Polynomial result(p.empty() ? 0 : p.size()-1);
    for (std::size_t i=1;i<p.size();++i) result[i-1]=p[i]*ExactRational(i);
    return result;
}
inline ExactRational evaluate(const Polynomial& p,const ExactRational& x) {
    ExactRational result=0;
    for (auto it=p.rbegin();it!=p.rend();++it) result=result*x+*it;
    return result;
}
inline int sign(const ExactRational& x) { return x<0 ? -1 : x>0 ? 1 : 0; }
inline Polynomial square_free(Polynomial p) {
    p=monic(std::move(p));
    if (p.size()<2) return p;
    return divide(p,gcd(p,derivative(p))).first;
}
inline std::vector<Polynomial> sturm(const Polynomial& p) {
    if (p.size()<2) return {p};
    std::vector<Polynomial> result{p,derivative(p)};
    while (result.back().size()>1) {
        auto r=divide(result[result.size()-2],result.back()).second;
        if (r.empty()) break;
        for (auto& c:r) c=-c;
        result.push_back(std::move(r));
    }
    return result;
}
inline int variations(const std::vector<Polynomial>& chain,const ExactRational& x) {
    int previous=0,result=0;
    for (const auto& p:chain) {
        const int s=sign(evaluate(p,x));
        if (s && previous && s!=previous) ++result;
        if (s) previous=s;
    }
    return result;
}
// Callers use endpoints that are not roots of p.
inline int count(const Polynomial& p,const ExactRational& lo,const ExactRational& hi) {
    if (p.size()<2 || !(lo<hi)) return 0;
    const auto chain=sturm(p);
    return variations(chain,lo)-variations(chain,hi);
}
} // namespace polynomial_detail
} // namespace projectmir::detail::events
