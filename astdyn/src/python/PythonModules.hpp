#pragma once
/// Pieces of the pyastdyn module, one per area of the library.

#include <pybind11/pybind11.h>

namespace astdyn::python {

/// Time, angles, Cartesian states and planetary ephemerides.
void bind_core(pybind11::module_& m);

/// Integrators, force-model settings and the propagator.
void bind_propagation(pybind11::module_& m);

/// Observations, initial orbits, filters, fits and the engine.
void bind_orbit_determination(pybind11::module_& m);

/// FitProfile, FitOptions and the enums of the fit choices.
void bind_fit_options(pybind11::module_& m);

/// Occultation geometry: event directions and parameters.
void bind_occultation(pybind11::module_& m);

/// Star analysis: options, epoch, analyze_star and analyze_star_csv.
void bind_star(pybind11::module_& m);

}  // namespace astdyn::python
