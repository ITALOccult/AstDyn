#pragma once
/// Values the Python bindings choose on behalf of the caller.

namespace astdyn::python {

/// First RKF78 step [days] of the propagator built by analyze_orbit.
inline constexpr double ANALYZE_ORBIT_INITIAL_STEP_DAYS = 0.1;

}  // namespace astdyn::python
