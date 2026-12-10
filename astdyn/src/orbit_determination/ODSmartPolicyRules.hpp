#pragma once
/// Force model and weighting rules of the OD policy (see ODSmartPolicy.hpp).

#include <string>

#include "astdyn/orbit_determination/ODSmartPolicy.hpp"

namespace astdyn::orbit_determination::od_policy {

/// PPN relativity for perihelia inside 0.5 AU.
bool needs_relativity(const KeplerianElements& el);
/// Yarkovsky as a free parameter: NEO observed for more than 10 years.
bool should_fit_yarkovsky(const KeplerianElements& el, const ArcInfo& arc);
/// The orbit crosses the 0.9-1.1 AU belt (simplified MOID < 0.1 AU).
bool may_approach_earth(const KeplerianElements& el);
/// Recommended initial integrator step [days].
double suggested_step_days(const KeplerianElements& el);
/// Rules that fired, for diagnostics ("default" when none).
std::string rationale_of(const KeplerianElements& el, const ArcInfo& arc);
/// Observatory-code / epoch → recommended σ [arcsec].
double catalog_sigma_arcsec(const std::string& code, double mjd);

}  // namespace astdyn::orbit_determination::od_policy
