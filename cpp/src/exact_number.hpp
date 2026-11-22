#pragma once

// The single definition of the exact integer/rational types used by every
// exact predicate, root isolation and algebraic value. (GMP's mpq was
// measured slower here: these values are small and boost's cpp_int avoids
// a heap allocation per operation.)
#include <boost/multiprecision/cpp_int.hpp>

#include <cmath>
#include <limits>
#include <utility>

namespace projectmir::detail::exact_number {
using Integer = boost::multiprecision::cpp_int;
using Rational = boost::multiprecision::cpp_rational;

// Doubles lo <= value <= hi, verified exactly; the conversion's own accuracy
// is not relied upon. Values beyond the double range give infinite bounds.
inline std::pair<double,double> outward(const Rational& value) {
    constexpr double infinity=std::numeric_limits<double>::infinity();
    const double nearest=value.convert_to<double>();
    if (!std::isfinite(nearest))
        return value>0 ? std::pair<double,double>{std::numeric_limits<double>::max(),infinity}
                       : std::pair<double,double>{-infinity,std::numeric_limits<double>::lowest()};
    double lo=nearest,hi=nearest;
    while (std::isfinite(lo) && Rational(lo)>value) lo=std::nextafter(lo,-infinity);
    while (std::isfinite(hi) && Rational(hi)<value) hi=std::nextafter(hi,infinity);
    return {lo,hi};
}
} // namespace projectmir::detail::exact_number
