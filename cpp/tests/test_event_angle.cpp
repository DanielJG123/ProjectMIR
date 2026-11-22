#include "../src/event_angle.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

using namespace projectmir::detail::events;

namespace {
void require(bool condition, const char* message) {
    if (!condition) { std::cerr << message << '\n'; std::exit(1); }
}
template<class Exception, class Action>
void rejects(Action action, const char* message) {
    try { action(); }
    catch (const Exception&) { return; }
    catch (...) { require(false, "unexpected exception type"); }
    require(false, message);
}
ExactRational fraction(long long numerator_value, long long denominator_value) {
    return ExactRational(numerator_value) / denominator_value;
}
}

int main() {
    // Cubic event keys: irreducible, reducible, repeated, shared quadratic
    // factors, scaled certificates, and distinct very close roots.
    const auto cube=AlgebraicRoot::real_roots({-2,0,0,1});
    require(cube.size()==1 && cube[0]>AlgebraicRoot::rational(1) &&
            cube[0]<AlgebraicRoot::rational(ExactRational(3)/2) &&
            cube[0].sign_at({-2,0,0,1})==0 &&
            cube[0].sign_at({-1,1})>0,"cubic root isolation/sign failed");
    require(cube==AlgebraicRoot::real_roots({14,0,0,-7}),"scaled cubic identity failed");
    const auto reducible=AlgebraicRoot::real_roots({2,-2,-1,1}); // (t-1)(t^2-2)
    require(reducible.size()==3 && reducible[1]==AlgebraicRoot::rational(1) &&
            reducible[2]==AlgebraicRoot::quadratic(1,0,-2,RootBranch::upper) &&
            reducible[0]==AlgebraicRoot::quadratic(1,0,-2,RootBranch::lower),
            "reducible cubic common-root identity failed");
    require(AlgebraicRoot::real_roots({-1,3,-3,1})==std::vector<AlgebraicRoot>{AlgebraicRoot::rational(1)},
            "repeated cubic root was not deduplicated");
    const auto different=AlgebraicRoot::real_roots({4,-2,-2,1}); // (t-2)(t^2-2)
    require(different[1]==reducible[2] && different[2]>reducible[2],
            "distinct cubic certificates with common irrational factor failed");
    const ExactRational cubic_gap=ExactRational(1)/ExactRational(ExactInteger(1)<<80);
    require(cube[0]<AlgebraicRoot::real_roots({-2-cubic_gap,0,0,1})[0],
            "close cubic roots were merged");
    rejects<std::invalid_argument>([] { (void)AlgebraicRoot::real_roots({0,0}); },
                                   "persistent equality accepted as isolated root");
    const auto zero = AlgebraicRoot::rational(0);
    const auto half = AlgebraicRoot::rational(fraction(1, 2));
    require(AlgebraicRoot::linear(2, -1) == half, "linear exact root");
    require(AlgebraicRoot::linear(-6, 3) == half, "linear negative scaling");
    require(AlgebraicRoot::quadratic(4, -4, 1, RootBranch::lower) == half &&
            AlgebraicRoot::quadratic(4, -4, 1, RootBranch::upper) == half,
            "double roots share one rational identity");
    require(AlgebraicRoot::quadratic(4, 0, -1, RootBranch::upper) == half,
            "distinct certificate polynomials with a common rational root");
    require(AlgebraicRoot::quadratic(1, 0, -fraction(1, 9), RootBranch::upper)
                == AlgebraicRoot::rational(fraction(1, 3)),
            "rational discriminant requires square numerator and denominator");
    require(AlgebraicRoot::quadratic(fraction(1, 3), -1, fraction(2, 3), RootBranch::lower)
                == AlgebraicRoot::rational(1), "rational coefficients and rational discriminant");
    require(AlgebraicRoot::quadratic(-1, 3, -2, RootBranch::upper)
                == AlgebraicRoot::rational(2), "branch order independent of leading sign");

    const auto minus_sqrt2 = AlgebraicRoot::quadratic(1, 0, -2, RootBranch::lower);
    const auto sqrt2 = AlgebraicRoot::quadratic(1, 0, -2, RootBranch::upper);
    require(!sqrt2.is_rational(), "nonsquare discriminant stays algebraic");
    require(sqrt2 == AlgebraicRoot::quadratic(-fraction(3, 7), 0, fraction(6, 7), RootBranch::upper),
            "scaled irreducible certificates identify the same irrational root");
    require(minus_sqrt2 < zero && zero < sqrt2 && minus_sqrt2 < sqrt2,
            "both branches and rational comparisons");
    require(AlgebraicRoot::rational(fraction(7, 5)) < sqrt2 &&
            sqrt2 < AlgebraicRoot::rational(fraction(3, 2)), "independent squared rational brackets");
    require(AlgebraicRoot::rational(-fraction(3, 2)) < minus_sqrt2 &&
            minus_sqrt2 < AlgebraicRoot::rational(-fraction(7, 5)), "negative branch bracket");
    require(half < AlgebraicRoot::quadratic(1, -4, 2, RootBranch::lower) &&
            AlgebraicRoot::quadratic(1, -4, 2, RootBranch::lower) < AlgebraicRoot::rational(1),
            "shifted lower root compares correctly on both sides of the vertex");

    const ExactRational tiny = ExactRational(1) / ExactRational(ExactInteger(1) << 4096);
    const auto one = AlgebraicRoot::rational(1);
    const auto one_plus_tiny = AlgebraicRoot::linear(1, -(1 + tiny));
    require(one < one_plus_tiny && one != one_plus_tiny,
            "arbitrarily close rationals must not epsilon-merge");
    require(AlgebraicRoot::linear(tiny, -tiny) == one,
            "tiny leading coefficients must not become zero");
    require(AlgebraicRoot::quadratic(1, -2, 1 - tiny * tiny, RootBranch::lower)
                == AlgebraicRoot::rational(1 - tiny) &&
            AlgebraicRoot::quadratic(1, -2, 1 - tiny * tiny, RootBranch::upper) == one_plus_tiny,
            "tiny positive discriminant must retain two distinct exact roots");
    rejects<std::invalid_argument>([&] {
        AlgebraicRoot::quadratic(1, -2, 1 + tiny * tiny, RootBranch::lower);
    }, "tiny negative discriminant must not manufacture a double root");

    const ExactRational separation = ExactRational(1) / ExactRational(ExactInteger(1) << 256);
    const auto slightly_larger = AlgebraicRoot::quadratic(1, 0, -(2 + separation), RootBranch::upper);
    require(sqrt2 < slightly_larger && compare(slightly_larger, sqrt2) == 1,
            "close different irreducible quadratics need exact interval separation");

    std::vector<AlgebraicRoot> ordered{
        AlgebraicRoot::quadratic(1, 0, -3, RootBranch::lower),
        minus_sqrt2, zero, half,
        AlgebraicRoot::quadratic(1, -4, 2, RootBranch::lower),
        one, one_plus_tiny, sqrt2, slightly_larger,
        AlgebraicRoot::quadratic(1, 0, -3, RootBranch::upper),
        AlgebraicRoot::quadratic(1, -4, 2, RootBranch::upper)};
    for (std::size_t i = 0; i < ordered.size(); ++i) {
        require(compare(ordered[i], ordered[i]) == 0, "reflexive algebraic identity");
        for (std::size_t j = i + 1; j < ordered.size(); ++j)
            require(ordered[i] < ordered[j] && ordered[j] > ordered[i],
                    "mixed-root strict total order and antisymmetry");
    }
    auto reversed = ordered;
    std::reverse(reversed.begin(), reversed.end());
    std::sort(reversed.begin(), reversed.end());
    require(reversed == ordered, "standard sort uses the same exact total order");

    const auto start = EventAngle::begin();
    const auto first = EventAngle::at(0, 0, half);
    const auto almost_cut = EventAngle::at(0, 0,
        AlgebraicRoot::rational(ExactRational(ExactInteger(1) << 4096)));
    require(start < first && first < almost_cut && almost_cut < EventAngle::cut(0, 1),
            "finite tangent coordinates are unbounded and precede next quadrant cut");
    require(EventAngle::cut(0, 4) == EventAngle::begin(1), "full-turn cut normalization");
    require(EventAngle::from_chart(-1, 4, half) == first, "negative lap chart normalization");
    require(EventAngle::cut(0, 3) < EventAngle::begin(1), "directed orientations retain lap");
    require(start.shifted_quarters(-1) == EventAngle::cut(-1, 3), "negative quarter-turn wrap");
    require(first.shifted_quarters(5) == EventAngle::at(1, 1, half), "positive quarter-turn wrap");
    require(first.shifted_quarters(-5).shifted_quarters(5) == first, "quarter shifts are reversible");
    std::set<EventAngle> event_times{
        EventAngle::at(0, 0, AlgebraicRoot::linear(2, -1)), first,
        EventAngle::at(0, 0, one), EventAngle::at(0, 0, one_plus_tiny)};
    require(event_times.size() == 3, "equal events coalesce, arbitrarily close events stay separate");
    require(EventAngle::at(0, 0, sqrt2) == EventAngle::at(0, 0,
        AlgebraicRoot::quadratic(2, 0, -4, RootBranch::upper)),
        "independent algebraic certificates are simultaneous");

    rejects<std::invalid_argument>([] { AlgebraicRoot::linear(0, 0); }, "zero polynomial rejected");
    rejects<std::invalid_argument>([] { AlgebraicRoot::linear(0, 1); }, "constant polynomial rejected");
    rejects<std::invalid_argument>([] { AlgebraicRoot::quadratic(0, 1, 2, RootBranch::lower); },
                                   "wrong certificate degree rejected");
    rejects<std::invalid_argument>([] { AlgebraicRoot::quadratic(1, 0, 1, RootBranch::upper); },
                                   "non-real certificate rejected");
    rejects<std::invalid_argument>([] { AlgebraicRoot::quadratic(1, 0, -1, static_cast<RootBranch>(3)); },
                                   "invalid root selector rejected");
    rejects<std::logic_error>([&] { sqrt2.rational_value(); }, "irrational-to-rational conversion rejected");
    rejects<std::invalid_argument>([&] { EventAngle::at(0, 0, minus_sqrt2); }, "negative chart root rejected");
    rejects<std::invalid_argument>([] { EventAngle::cut(0, 5); }, "unknown quadrant rejected");
    rejects<std::overflow_error>([] { EventAngle::cut(std::numeric_limits<std::int64_t>::max(), 4); },
                                "full-turn lap overflow rejected");
    rejects<std::overflow_error>([] { EventAngle::begin(std::numeric_limits<std::int64_t>::min()).shifted_quarters(-1); },
                                "backward lap overflow rejected");
    rejects<std::overflow_error>([] { EventAngle::cut(std::numeric_limits<std::int64_t>::max(), 3).shifted_quarters(1); },
                                "forward lap overflow rejected");

    std::cout << "exact event-angle tests passed\n";
}
