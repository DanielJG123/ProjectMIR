#pragma once

#include "exact_polynomial.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace projectmir::detail::events {

enum class RootBranch { lower, upper };

class AlgebraicRoot;
class EventAngle;
inline int compare(const AlgebraicRoot& lhs, const AlgebraicRoot& rhs);
inline int compare(const EventAngle& lhs, const EventAngle& rhs);

// Exact event roots. Rational/quadratic keys retain their fast canonical
// representation; higher-degree keys use a square-free polynomial and an
// isolating rational interval. No angular tolerance is used for identity.
// Producers must form coefficients in ExactRational from the input rationals;
// converting a rounded floating-point polynomial cannot recover exact events.
//
// Quadratic identity uses a minimal polynomial and branch; higher-degree identity
// uses gcds and isolating intervals, also across different certificates.
class AlgebraicRoot {
public:
    using Polynomial=polynomial_detail::Polynomial;
    using Interval=std::pair<ExactRational,ExactRational>;
    // All DISTINCT real roots, ordered. Repeated factors are removed; a
    // reducible polynomial need not be factored over Q to compare its selected root.
    // Distinct real roots in the closed window [lo,hi] (hi empty: unbounded),
    // ordered. Sturm isolation discards subintervals outside the window, so
    // callers needing only part of the line do not isolate the rest.
    static std::vector<AlgebraicRoot> real_roots_in(Polynomial polynomial,const ExactRational& lo,
                                                    const std::optional<ExactRational>& hi) {
        using namespace polynomial_detail;
        if (hi && *hi<lo) return {};
        auto inside=[&](const AlgebraicRoot& root) {
            return !(root<AlgebraicRoot::rational(lo)) && (!hi || !(AlgebraicRoot::rational(*hi)<root));
        };
        polynomial=square_free(std::move(polynomial));
        if (polynomial.empty()) throw std::invalid_argument("persistent event equality has no isolated roots");
        if (polynomial.size()<=3) {
            auto all=real_roots(std::move(polynomial));
            all.erase(std::remove_if(all.begin(),all.end(),[&](const AlgebraicRoot& r){return !inside(r);}),all.end());
            return all;
        }
        ExactRational bound=1;
        for (const auto& c:polynomial) bound+=c<0 ? -c : c;
        const ExactRational low=std::max(lo,ExactRational(-bound));
        const ExactRational high=hi ? std::min(*hi,bound) : bound;
        if (high<low) return {};
        std::vector<AlgebraicRoot> result;
        // Window ends that are roots are exact rational roots.
        const bool low_root=evaluate(polynomial,low)==0,high_root=low!=high && evaluate(polynomial,high)==0;
        if (low_root) result.push_back(rational(low));
        if (low==high) return result;
        const auto chain=sturm(polynomial);
        // Move each end that is a root to a nearby nonroot with no other root
        // in between. V(x)-V(y) counts distinct roots in (x,y], also when x or
        // y is itself a root of the square-free polynomial.
        ExactRational a=low,b=high;
        auto clear_end=[&](ExactRational& end,const ExactRational& towards,bool is_root) {
            if (!is_root) return;
            ExactRational step=(towards-end)/2;
            for (;;) {
                const ExactRational trial=end+step;
                if (evaluate(polynomial,trial)!=0 &&
                    variations(chain,std::min(end,trial))-variations(chain,std::max(end,trial))==(end<trial ? 0 : 1)) {
                    end=trial;return;
                }
                step/=2;
            }
        };
        clear_end(a,b,low_root);
        clear_end(b,a,high_root);
        std::vector<Interval> pending{{a,b}};
        std::vector<AlgebraicRoot> middle;
        while (!pending.empty()) {
            const auto interval=pending.back(); pending.pop_back();
            const int roots=variations(chain,interval.first)-variations(chain,interval.second);
            if (!roots) continue;
            if (roots==1) {
                AlgebraicRoot root(ExactRational(0));
                root.rational_=false; root.polynomial_=polynomial; root.interval_=interval;
                middle.push_back(std::move(root)); continue;
            }
            ExactRational mid=(interval.first+interval.second)/2;
            while (evaluate(polynomial,mid)==0) mid=(interval.first+mid)/2;
            pending.push_back({mid,interval.second});
            pending.push_back({interval.first,mid});
        }
        result.insert(result.end(),std::make_move_iterator(middle.begin()),std::make_move_iterator(middle.end()));
        if (high_root) result.push_back(rational(high));
        return result;
    }
    static std::vector<AlgebraicRoot> real_roots(Polynomial polynomial) {
        using namespace polynomial_detail;
        polynomial=square_free(std::move(polynomial));
        // Staircase certificates have degree at most three; rectangle-area
        // stationary equations need not. The same Sturm isolation below works
        // for these higher-degree polynomials without approximate root keys.
        if (polynomial.empty()) throw std::invalid_argument("persistent event equality has no isolated roots");
        if (polynomial.size()==1) return {};
        if (polynomial.size()==2) return {linear(polynomial[1],polynomial[0])};
        if (polynomial.size()==3) {
            if (polynomial[1]*polynomial[1]-4*polynomial[0]<0) return {};
            const auto a=quadratic(1,polynomial[1],polynomial[0],RootBranch::lower);
            const auto b=quadratic(1,polynomial[1],polynomial[0],RootBranch::upper);
            return a==b ? std::vector<AlgebraicRoot>{a} : std::vector<AlgebraicRoot>{a,b};
        }
        ExactRational bound=1;
        for (const auto& c:polynomial) bound+=c<0 ? -c : c;
        const auto chain=sturm(polynomial);
        std::vector<Interval> pending{{-bound,bound}};
        std::vector<AlgebraicRoot> result;
        while (!pending.empty()) {
            const auto interval=pending.back(); pending.pop_back();
            const int roots=variations(chain,interval.first)-variations(chain,interval.second);
            if (!roots) continue;
            if (roots==1) {
                AlgebraicRoot root(ExactRational(0));
                root.rational_=false; root.polynomial_=polynomial; root.interval_=interval;
                result.push_back(std::move(root)); continue;
            }
            // Choose a rational nonroot split, keeping Sturm endpoint rules
            // unambiguous even for reducible cubics with rational roots.
            ExactRational mid=(interval.first+interval.second)/2;
            while (evaluate(polynomial,mid)==0) mid=(interval.first+mid)/2;
            pending.push_back({mid,interval.second});
            pending.push_back({interval.first,mid});
        }
        return result;
    }
    static AlgebraicRoot rational(ExactRational value) {
        return AlgebraicRoot(std::move(value));
    }

    // a*x + b = 0. Constant and identically zero certificates are not isolated
    // roots, and must be handled explicitly by the certificate producer.
    static AlgebraicRoot linear(const ExactRational& a,
                                const ExactRational& b) {
        if (a == 0) throw std::invalid_argument("linear certificate has zero leading coefficient");
        return rational(ExactRational(-b / a));
    }

    // a*x*x + b*x + c = 0; root selection is by increasing real value,
    // independent of the sign of a. A double root has just one identity.
    static AlgebraicRoot quadratic(const ExactRational& a,
                                   const ExactRational& b,
                                   const ExactRational& c,
                                   RootBranch branch) {
        if (a == 0) throw std::invalid_argument("quadratic certificate has zero leading coefficient");
        if (branch != RootBranch::lower && branch != RootBranch::upper)
            throw std::invalid_argument("invalid quadratic root branch");
        const ExactRational monic_b = b / a;
        const ExactRational monic_c = c / a;
        const ExactRational discriminant = monic_b * monic_b - 4 * monic_c;
        if (discriminant < 0) throw std::invalid_argument("quadratic certificate has no real roots");

        const ExactInteger num = numerator(discriminant);
        const ExactInteger den = denominator(discriminant);
        const ExactInteger num_root = boost::multiprecision::sqrt(num);
        const ExactInteger den_root = boost::multiprecision::sqrt(den);
        if (num_root * num_root == num && den_root * den_root == den) {
            const ExactRational radical = ExactRational(num_root) / ExactRational(den_root);
            return rational(ExactRational((-monic_b +
                (branch == RootBranch::lower ? -radical : radical)) / 2));
        }
        return AlgebraicRoot(monic_b, monic_c, branch);
    }

    bool is_rational() const noexcept { return rational_; }
    bool is_polynomial() const noexcept { return !polynomial_.empty(); }
    Polynomial polynomial() const {
        if (rational_) return {-value_,1};
        return is_polynomial() ? polynomial_ : Polynomial{c_,b_,1};
    }
    // The tightest isolating interval found so far. Refinement is shared by
    // all copies of this root and only ever narrows an isolating interval.
    Interval bounds() const {
        if (rational_) return Interval{value_,value_};
        if (refined_) return *refined_;
        return is_polynomial() ? interval_ : isolating_interval();
    }
    void narrow() const {
        if (rational_) return;
        if (!refined_) refined_=std::make_shared<Interval>(bounds());
        refine_bounds(*refined_);
    }
    void refine_bounds(Interval& interval) const {
        if (interval.first==interval.second) return;
        if (!is_polynomial()) { refine(interval); return; }
        const ExactRational mid=(interval.first+interval.second)/2;
        const auto value=polynomial_detail::evaluate(polynomial_,mid);
        if (value==0) { interval={mid,mid}; return; }
        if (polynomial_detail::sign(value)==
            polynomial_detail::sign(polynomial_detail::evaluate(polynomial_,interval.first)))
            interval.first=mid;
        else interval.second=mid;
    }
    // Exact sign of p at this selected root, including reducible certificates.
    int sign_at(Polynomial p) const {
        using namespace polynomial_detail;
        trim(p);
        if (p.empty()) return 0;
        if (p.size()==1) return sign(p.front());
        if (rational_) return sign(evaluate(p,value_));
        // An exact rational enclosure of p over an isolating interval that
        // excludes zero proves the sign; this decides almost every query.
        for (unsigned attempt=0;attempt<8;++attempt) {
            if (const auto decided=enclosure_sign(p)) return *decided;
            narrow();
        }
        const auto defining=polynomial();
        p=divide(std::move(p),defining).second;
        if (p.empty()) return 0;
        // p vanishes at the root iff gcd(defining,p) has a root in an
        // isolating interval of the defining polynomial.
        const auto common=gcd(defining,p);
        const auto interval=bounds();
        if (common.size()>1 && count(common,interval.first,interval.second)>0) return 0;
        // Nonzero at the root: the enclosure converges to p(root)!=0.
        for (;;) {
            if (const auto decided=enclosure_sign(p)) return *decided;
            narrow();
        }
    }
    const ExactRational& quadratic_linear() const {
        if (rational_ || is_polynomial()) throw std::logic_error("root has no irreducible quadratic");
        return b_;
    }
    const ExactRational& quadratic_constant() const {
        if (rational_ || is_polynomial()) throw std::logic_error("root has no irreducible quadratic");
        return c_;
    }
    RootBranch branch() const {
        if (rational_ || is_polynomial()) throw std::logic_error("root has no quadratic branch");
        return branch_;
    }
    const ExactRational& rational_value() const {
        if (!rational_) throw std::logic_error("irrational root has no rational value");
        return value_;
    }

    friend int compare(const AlgebraicRoot& lhs, const AlgebraicRoot& rhs) {
        if (lhs.is_polynomial() || rhs.is_polynomial()) {
            if (lhs.is_polynomial() && rhs.is_polynomial() &&
                lhs.polynomial_==rhs.polynomial_ && lhs.interval_==rhs.interval_) return 0;
            if (rhs.rational_) return lhs.sign_at({-rhs.value_,1});
            if (lhs.rational_) return -rhs.sign_at({-lhs.value_,1});
            // Distinct roots usually separate after a few shared bisections.
            for (unsigned attempt=0;attempt<8;++attempt) {
                const auto a=lhs.bounds(),b=rhs.bounds();
                if (a.second<b.first) return -1;
                if (b.second<a.first) return 1;
                if (a.first==a.second || b.first==b.second) break;
                lhs.narrow(); rhs.narrow();
            }
            const auto common=polynomial_detail::gcd(lhs.polynomial(),rhs.polynomial());
            auto a=lhs.bounds(),b=rhs.bounds();
            for (;;) {
                if (a.second<b.first) return -1;
                if (b.second<a.first) return 1;
                if (a.first==a.second) return -rhs.sign_at({-a.first,1});
                if (b.first==b.second) return lhs.sign_at({-b.first,1});
                // Each interval isolates one root of its own defining
                // polynomial. A gcd root in their intersection is both roots.
                if (polynomial_detail::count(common,std::max(a.first,b.first),
                                               std::min(a.second,b.second))>0) return 0;
                lhs.refine_bounds(a); rhs.refine_bounds(b);
            }
        }
        if (lhs.rational_ && rhs.rational_)
            return lhs.value_ < rhs.value_ ? -1 : lhs.value_ > rhs.value_ ? 1 : 0;
        if (rhs.rational_) return lhs.compare_rational(rhs.value_);
        if (lhs.rational_) return -rhs.compare_rational(lhs.value_);
        if (lhs.b_ == rhs.b_ && lhs.c_ == rhs.c_) {
            if (lhs.branch_ == rhs.branch_) return 0;
            return lhs.branch_ == RootBranch::lower ? -1 : 1;
        }

        // Different monic irreducible quadratics cannot share a root over Q.
        // Rational isolating intervals therefore separate after finitely many
        // exact bisections. No iteration limit can turn uncertainty into an
        // invented order/equality. Cost depends on coefficient bit-size and
        // root separation, not merely the number of events.
        for (;;) {
            const auto left_interval = lhs.bounds(), right_interval = rhs.bounds();
            if (left_interval.second <= right_interval.first) return -1;
            if (right_interval.second <= left_interval.first) return 1;
            lhs.narrow();
            rhs.narrow();
        }
    }

    friend bool operator==(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) == 0; }
    friend bool operator!=(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) != 0; }
    friend bool operator<(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) < 0; }
    friend bool operator>(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) > 0; }
    friend bool operator<=(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const AlgebraicRoot& a, const AlgebraicRoot& b) { return compare(a, b) >= 0; }

private:
    explicit AlgebraicRoot(ExactRational value)
        : rational_(true), value_(std::move(value)) {}
    AlgebraicRoot(ExactRational b, ExactRational c, RootBranch branch)
        : rational_(false), b_(std::move(b)), c_(std::move(c)), branch_(branch) {}

    ExactRational polynomial_at(const ExactRational& value) const {
        return ExactRational((value + b_) * value + c_);
    }

    // Sign of p over the current isolating interval when it is decided by an
    // exact interval Horner enclosure; empty when the enclosure contains 0.
    std::optional<int> enclosure_sign(const Polynomial& p) const {
        using namespace polynomial_detail;
        const auto interval=bounds();
        if (interval.first==interval.second) return sign(evaluate(p,interval.first));
        const auto& lo=interval.first;const auto& hi=interval.second;
        ExactRational low=0,high=0;
        for (auto it=p.rbegin();it!=p.rend();++it) {
            const ExactRational a=low*lo,b=low*hi,c=high*lo,d=high*hi;
            low=std::min({a,b,c,d})+*it;high=std::max({a,b,c,d})+*it;
        }
        if (low>0) return 1;
        if (high<0) return -1;
        return std::nullopt;
    }

    int compare_rational(const ExactRational& value) const {
        const ExactRational vertex = -b_ / 2;
        if (branch_ == RootBranch::lower) {
            if (value >= vertex) return -1;
            return polynomial_at(value) > 0 ? 1 : -1;
        }
        if (value <= vertex) return 1;
        return polynomial_at(value) > 0 ? -1 : 1;
    }

    Interval isolating_interval() const {
        const ExactRational abs_b = b_ < 0 ? -b_ : b_;
        const ExactRational abs_c = c_ < 0 ? -c_ : c_;
        const ExactRational bound = 1 + abs_b + abs_c;
        const ExactRational vertex = -b_ / 2;
        // Cauchy's bound brackets both roots; the vertex separates them.
        return branch_ == RootBranch::lower ? Interval{-bound, vertex}
                                            : Interval{vertex, bound};
    }

    void refine(Interval& interval) const {
        const ExactRational middle = (interval.first + interval.second) / 2;
        const bool outside = polynomial_at(middle) > 0;
        // Irreducibility excludes a rational midpoint exactly on a root.
        if ((branch_ == RootBranch::lower) == outside) interval.first = middle;
        else interval.second = middle;
    }

    bool rational_;
    ExactRational value_ = 0;
    ExactRational b_ = 0;
    ExactRational c_ = 0;
    RootBranch branch_ = RootBranch::lower;
    Polynomial polynomial_;
    Interval interval_{0,0};
    mutable std::shared_ptr<Interval> refined_;
};

// A directed, unwrapped orientation. In quadrant q of lap k, the exact
// coordinate is t=tan(theta - 2*pi*k - q*pi/2), with 0 <= t < infinity.
// atan is strictly increasing here but is never evaluated for scheduling.
// Infinity is deliberately not a coordinate: use the NEXT quadrant's t=0
// cut. No normalization modulo pi/2 is allowed for a source's event history.
class EventAngle {
public:
    static EventAngle at(std::int64_t lap, unsigned quadrant, AlgebraicRoot coordinate) {
        if (quadrant > 4) throw std::invalid_argument("event quadrant must be in [0,4]");
        if (coordinate < AlgebraicRoot::rational(0))
            throw std::invalid_argument("event chart coordinate must be nonnegative");
        if (quadrant == 4) {
            if (lap == std::numeric_limits<std::int64_t>::max())
                throw std::overflow_error("event lap overflow at full-turn cut");
            ++lap;
            quadrant = 0;
        }
        return EventAngle(lap, quadrant, std::move(coordinate));
    }
    static EventAngle from_chart(std::int64_t lap, unsigned quadrant, AlgebraicRoot coordinate) {
        return at(lap, quadrant, std::move(coordinate));
    }
    static EventAngle cut(std::int64_t lap, unsigned quadrant) {
        return at(lap, quadrant, AlgebraicRoot::rational(0));
    }
    static EventAngle begin(std::int64_t lap = 0) { return cut(lap, 0); }

    std::int64_t lap() const noexcept { return lap_; }
    unsigned quadrant() const noexcept { return quadrant_; }
    const AlgebraicRoot& coordinate() const noexcept { return coordinate_; }

    EventAngle shifted_quarters(int count) const {
        const std::int64_t total = static_cast<std::int64_t>(quadrant_) + count;
        std::int64_t lap_shift = total / 4;
        std::int64_t quadrant = total % 4;
        if (quadrant < 0) { quadrant += 4; --lap_shift; }
        if ((lap_shift > 0 && lap_ > std::numeric_limits<std::int64_t>::max() - lap_shift) ||
            (lap_shift < 0 && lap_ < std::numeric_limits<std::int64_t>::min() - lap_shift))
            throw std::overflow_error("event lap overflow in quarter-turn shift");
        return EventAngle(lap_ + lap_shift, static_cast<unsigned>(quadrant), coordinate_);
    }

    friend int compare(const EventAngle& lhs, const EventAngle& rhs) {
        if (lhs.lap_ != rhs.lap_) return lhs.lap_ < rhs.lap_ ? -1 : 1;
        if (lhs.quadrant_ != rhs.quadrant_) return lhs.quadrant_ < rhs.quadrant_ ? -1 : 1;
        return compare(lhs.coordinate_, rhs.coordinate_);
    }
    friend bool operator==(const EventAngle& a, const EventAngle& b) { return compare(a, b) == 0; }
    friend bool operator!=(const EventAngle& a, const EventAngle& b) { return compare(a, b) != 0; }
    friend bool operator<(const EventAngle& a, const EventAngle& b) { return compare(a, b) < 0; }
    friend bool operator>(const EventAngle& a, const EventAngle& b) { return compare(a, b) > 0; }
    friend bool operator<=(const EventAngle& a, const EventAngle& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const EventAngle& a, const EventAngle& b) { return compare(a, b) >= 0; }

private:
    EventAngle(std::int64_t lap, unsigned quadrant, AlgebraicRoot coordinate)
        : lap_(lap), quadrant_(quadrant), coordinate_(std::move(coordinate)) {}
    std::int64_t lap_;
    unsigned quadrant_;
    AlgebraicRoot coordinate_;
};

} // namespace projectmir::detail::events
