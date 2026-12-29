#pragma once
/// The asteroid perturbers of a force field, shared by the force fields that
/// ask for the same ones.

#include <memory>

#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"

namespace astdyn::propagation {

/// The perturbers that @p settings ask for: the last ones loaded when the
/// request and the ephemeris file are the same, otherwise loaded now. A
/// search builds a propagator for every point of the path, and each one
/// opened and read the file of the perturbers again. The file is closed when
/// the last force field that uses them goes; the records read are kept.
std::shared_ptr<const ephemeris::AsteroidPerturbations> shared_perturbers(
    const PropagatorSettings& settings);

}  // namespace astdyn::propagation
