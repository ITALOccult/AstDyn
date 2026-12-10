#pragma once
/// Brent's method for a root of a function bracketed by a sign change.

#include <functional>

namespace astdyn::close_approach::closest {

/// Ends of the bracket and the function values there; fa and fb have
/// opposite signs.
struct Bracket {
    double ja;
    double fa;
    double jb;
    double fb;
};

/// Root of f in the bracket, to within tol.
double brent_root(const std::function<double(double)>& f, Bracket bracket,
                  double tol);

}  // namespace astdyn::close_approach::closest
