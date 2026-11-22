#pragma once

#include "event_angle.hpp"
#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace projectmir::detail::events {

// One real quadratic field: a+b*r, r^2+B*r+C=0. Rational values carry no
// generator. Arithmetic between distinct irrational generators is rejected;
// comparison between quadratic fields is exact via the value's own minimal
// polynomial. At cubic sweep keys a reduced rational function is used instead.
// Their value polynomial also permits exact cross-key candidate ranking.
class QuadraticValue {
public:
    QuadraticValue() = default;
    QuadraticValue(int value) : a_(value) {}
    QuadraticValue(ExactRational value) : a_(std::move(value)) {}
    static QuadraticValue generator(const AlgebraicRoot& root) {
        if (root.is_rational()) return root.rational_value();
        if (root.is_polynomial()) return function({0,1},{1},root);
        return make(0,1,root);
    }
    AlgebraicRoot as_root() const {
        if (value_root_) return *value_root_;
        if (!root_) return AlgebraicRoot::rational(a_);
        if (root_->is_polynomial()) {
            using namespace polynomial_detail;
            // det(M_N - y M_D) vanishes at N(r)/D(r), where M denotes
            // multiplication in Q[x]/P. Remove factors where D is zero at
            // OTHER roots first (D(r)!=0 is already guaranteed). Fraction-free
            // elimination avoids a factorial permutation expansion when the
            // combined rectangle solver compares higher-degree area keys.
            const auto modulus=divide(root_->polynomial(),gcd(root_->polynomial(),denominator_)).first;
            const std::size_t n=modulus.size()-1;
            std::vector<std::vector<Polynomial>> matrix(n,std::vector<Polynomial>(n));
            for (std::size_t j=0;j<n;++j) {
                Polynomial shift(j+1); shift[j]=1;
                const auto a=divide(multiply(numerator_,shift),modulus).second;
                const auto b=divide(multiply(denominator_,shift),modulus).second;
                for (std::size_t i=0;i<n;++i) {
                    matrix[i][j]={i<a.size() ? a[i] : ExactRational(0),
                                  i<b.size() ? ExactRational(-b[i]) : ExactRational(0)};
                    trim(matrix[i][j]);
                }
            }
            Polynomial previous{1};bool negative=false;
            for (std::size_t k=0;k+1<n;++k) {
                std::size_t pivot=k;
                while (pivot<n && matrix[pivot][k].empty()) ++pivot;
                if (pivot==n) throw std::logic_error("singular algebraic value pencil");
                if (pivot!=k) {std::swap(matrix[pivot],matrix[k]);negative=!negative;}
                for (std::size_t i=k+1;i<n;++i) {
                    for (std::size_t j=k+1;j<n;++j) {
                        const auto numerator=add(multiply(matrix[k][k],matrix[i][j]),multiply(matrix[i][k],matrix[k][j]),true);
                        auto division=divide(numerator,previous);
                        if (!division.second.empty()) throw std::logic_error("nonexact Bareiss division");
                        matrix[i][j]=std::move(division.first);
                    }
                    matrix[i][k].clear();
                }
                previous=matrix[k][k];
            }
            Polynomial determinant=matrix.back().back();
            if (negative) for (auto& c:determinant) c=-c;
            auto compare_rational=[&](const ExactRational& value) {
                return root_->sign_at(add(numerator_,multiply(denominator_,{value}),true))*
                       root_->sign_at(denominator_);
            };
            for (const auto& candidate:AlgebraicRoot::real_roots(std::move(determinant))) {
                if (candidate.is_rational()) {
                    if (!compare_rational(candidate.rational_value())) {value_root_=candidate;return candidate;}
                } else {
                    const auto bounds=candidate.bounds();
                    if (compare_rational(bounds.first)>0 && compare_rational(bounds.second)<0) {value_root_=candidate;return candidate;}
                }
            }
            throw std::logic_error("algebraic value root selection failed");
        }
        const auto& B=root_->quadratic_linear();
        const auto& C=root_->quadratic_constant();
        auto branch=root_->branch();
        if (b_<0) branch=branch==RootBranch::lower ? RootBranch::upper : RootBranch::lower;
        value_root_=AlgebraicRoot::quadratic(1,b_*B-2*a_,a_*a_-a_*b_*B+b_*b_*C,branch);
        return *value_root_;
    }
    // Outward-rounded double bounds of this exact value, tightened by up to
    // `refinements` bisections of its generator. Only for filters that must
    // fall back to exact predicates when the bounds are inconclusive.
    std::pair<double,double> approximate(unsigned refinements=48) const {
        constexpr double infinity=std::numeric_limits<double>::infinity();
        auto outward=[&](const ExactRational& lo,const ExactRational& hi) {
            return std::pair<double,double>{exact_number::outward(lo).first,exact_number::outward(hi).second};
        };
        if (!root_) return outward(a_,a_);
        std::pair<double,double> best{-infinity,infinity};
        for (unsigned i=0;;++i) {
            if (const auto e=enclosure(root_->bounds())) {
                best=outward(e->first,e->second);
                if (best.second-best.first<=1e-12*std::max(1.0,std::max(std::abs(best.first),std::abs(best.second)))) return best;
            }
            if (i==refinements) return best;
            root_->narrow();
        }
    }
    int sign() const {
        if (!root_) return a_<0 ? -1 : a_>0 ? 1 : 0;
        if (root_->is_polynomial()) return root_->sign_at(numerator_)*root_->sign_at(denominator_);
        const int order=compare(*root_,AlgebraicRoot::rational(ExactRational(-a_/b_)));
        return b_>0 ? order : -order;
    }
    QuadraticValue operator-() const {
        if (root_ && root_->is_polynomial()) {
            auto p=numerator_; for (auto& c:p) c=-c;
            return function(std::move(p),denominator_,*root_);
        }
        return make(-a_,-b_,root_);
    }
    friend QuadraticValue operator+(const QuadraticValue& x,const QuadraticValue& y) {
        const auto root=common(x,y);
        if (root && root->is_polynomial()) {
            using namespace polynomial_detail;
            return function(add(multiply(x.numerator(),y.denominator()),multiply(y.numerator(),x.denominator())),
                            multiply(x.denominator(),y.denominator()),*root);
        }
        return make(x.a_+y.a_,x.b_+y.b_,root);
    }
    friend QuadraticValue operator-(const QuadraticValue& x,const QuadraticValue& y) { return x+(-y); }
    friend QuadraticValue operator*(const QuadraticValue& x,const QuadraticValue& y) {
        const auto root=common(x,y);
        if (!root) return ExactRational(x.a_*y.a_);
        if (root->is_polynomial())
            return function(polynomial_detail::multiply(x.numerator(),y.numerator()),
                            polynomial_detail::multiply(x.denominator(),y.denominator()),*root);
        return make(x.a_*y.a_-x.b_*y.b_*root->quadratic_constant(),
                    x.a_*y.b_+x.b_*y.a_-x.b_*y.b_*root->quadratic_linear(),root);
    }
    friend QuadraticValue operator/(const QuadraticValue& x,const QuadraticValue& y) {
        const auto root=common(x,y);
        if (root && root->is_polynomial()) {
            if (!y.sign()) throw std::domain_error("algebraic division by zero");
            return function(polynomial_detail::multiply(x.numerator(),y.denominator()),
                            polynomial_detail::multiply(x.denominator(),y.numerator()),*root);
        }
        if (!y.root_) {
            if (y.a_==0) throw std::domain_error("quadratic division by zero");
            return make(x.a_/y.a_,x.b_/y.a_,x.root_);
        }
        const auto& B=y.root_->quadratic_linear();
        const auto& C=y.root_->quadratic_constant();
        const ExactRational norm=y.a_*y.a_-y.a_*y.b_*B+y.b_*y.b_*C;
        // Nonzero a+b*r has nonzero field norm by irreducibility.
        return x*make((y.a_-y.b_*B)/norm,-y.b_/norm,y.root_);
    }
    friend int compare(const QuadraticValue& x,const QuadraticValue& y) {
        if (!x.root_ || !y.root_ || x.root_==y.root_) return (x-y).sign();
        // Disjoint exact enclosures decide most cross-key comparisons without
        // constructing either value polynomial. Overlap always falls through
        // to exact algebraic equality/order, including truly tied candidates.
        // Isolating intervals can start far wider than the values, so keep
        // bisecting while the enclosures are still wide relative to them.
        for (unsigned i=0;i<96;++i) {
            const auto av=x.enclosure(x.root_->bounds()),bv=y.enclosure(y.root_->bounds());
            if (av && bv) {
                if (av->second<bv->first) return -1;
                if (bv->second<av->first) return 1;
                const auto width=std::max(av->second-av->first,bv->second-bv->first);
                auto magnitude=std::max({abs(av->first),abs(av->second),abs(bv->first),abs(bv->second)});
                if (width*ExactRational(1000000000000LL)<magnitude) break; // near tie: decide exactly
            }
            x.root_->narrow();y.root_->narrow();
        }
        return compare(x.as_root(),y.as_root());
    }
    friend bool operator==(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)==0; }
    friend bool operator!=(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)!=0; }
    friend bool operator<(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)<0; }
    friend bool operator>(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)>0; }
    friend bool operator<=(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)<=0; }
    friend bool operator>=(const QuadraticValue& x,const QuadraticValue& y) { return compare(x,y)>=0; }
private:
    ExactRational a_=0,b_=0;
    std::optional<AlgebraicRoot> root_;
    mutable std::optional<AlgebraicRoot> value_root_;
    using Polynomial=polynomial_detail::Polynomial;
    Polynomial numerator_,denominator_{1};
    Polynomial numerator() const { return root_ && root_->is_polynomial() ? numerator_ : Polynomial{a_,b_}; }
    Polynomial denominator() const { return root_ && root_->is_polynomial() ? denominator_ : Polynomial{1}; }
    using Interval=std::pair<ExactRational,ExactRational>;
    std::optional<Interval> enclosure(const Interval& root_bounds) const {
        auto product=[](const Interval& a,const Interval& b) {
            const std::array<ExactRational,4> values{{a.first*b.first,a.first*b.second,a.second*b.first,a.second*b.second}};
            return Interval{*std::min_element(values.begin(),values.end()),*std::max_element(values.begin(),values.end())};
        };
        auto evaluate=[&](const Polynomial& p) {
            Interval out{0,0};
            for (auto it=p.rbegin();it!=p.rend();++it) {out=product(out,root_bounds);out.first+=*it;out.second+=*it;}
            return out;
        };
        const auto n=evaluate(numerator()),d=evaluate(denominator());
        if (d.first<=0 && 0<=d.second) return {};
        return product(n,{1/d.second,1/d.first});
    }
    static QuadraticValue function(Polynomial p,Polynomial q,const AlgebraicRoot& root) {
        using namespace polynomial_detail;
        trim(p); trim(q);
        const auto modulus=root.polynomial();
        p=divide(std::move(p),modulus).second;
        q=divide(std::move(q),modulus).second;
        if (!root.sign_at(q)) throw std::domain_error("algebraic function has a pole at event");
        if (!root.sign_at(p)) return {};
        // Keep numerator/denominator rather than inverting modulo a possibly
        // reducible certificate: a denominator can vanish at a DIFFERENT root.
        const auto divisor=gcd(p,q);
        p=divide(std::move(p),divisor).first;
        q=divide(std::move(q),divisor).first;
        if (p.size()==1 && q.size()==1) return ExactRational(p[0]/q[0]);
        const ExactRational lead=q.back();
        for (auto& c:p) c/=lead;
        for (auto& c:q) c/=lead;
        QuadraticValue result;
        result.root_=root; result.numerator_=std::move(p); result.denominator_=std::move(q);
        return result;
    }
    static QuadraticValue make(ExactRational a,ExactRational b,std::optional<AlgebraicRoot> root) {
        QuadraticValue result;
        result.a_=std::move(a); result.b_=std::move(b);
        if (result.b_!=0) result.root_=std::move(root);
        return result;
    }
    static std::optional<AlgebraicRoot> common(const QuadraticValue& x,const QuadraticValue& y) {
        if (x.root_ && y.root_ && x.root_!=y.root_)
            throw std::invalid_argument("arithmetic requires the same quadratic generator");
        // Equal roots may have different defining certificates. Prefer the
        // general representation if either operand has polynomial data.
        if (y.root_ && y.root_->is_polynomial()) return y.root_;
        return x.root_ ? x.root_ : y.root_;
    }
};
} // namespace projectmir::detail::events
