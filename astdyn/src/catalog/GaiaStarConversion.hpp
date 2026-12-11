#pragma once
/// Conversions between the Gaia reader types and astdyn::catalog types.

#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include <astdyn/catalog/gaia/types.h>

#include <vector>

namespace astdyn::catalog::gaia_dr3 {

Star star_from_gaia(const ioc::gaia::GaiaStar& gaia);
std::vector<Star> stars_from_gaia(const std::vector<ioc::gaia::GaiaStar>& gaia);

ioc::gaia::QueryParams to_gaia(const ConeQuery& query);
ioc::gaia::CorridorQueryParams to_gaia(const CorridorQuery& query);
ioc::gaia::OrbitQueryParams to_gaia(const OrbitQuery& query);

/// Corridor waypoints in degrees.
std::vector<ioc::gaia::CelestialPoint> corridor_path(const CorridorQuery& q);

/// The error model a star carries.
StarAstrometricErrors errors_of(const Star& star);

}  // namespace astdyn::catalog::gaia_dr3
