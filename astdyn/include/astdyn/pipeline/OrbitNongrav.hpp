/**
 * @file OrbitNongrav.hpp
 * @brief Non-gravitational parameters of an orbit: OrbFit's NGR records and
 *        the propagation settings that use them.
 */
#ifndef ASTDYN_PIPELINE_ORBIT_NONGRAV_HPP
#define ASTDYN_PIPELINE_ORBIT_NONGRAV_HPP

#include <optional>
#include <string>
#include <vector>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/pipeline/Orbit.hpp"

namespace astdyn::pipeline {

/**
 * @brief The A2 of OrbFit's model 1 (LSP 1, NGR area-to-mass A2), with its
 *        covariance when A2 was fitted; absent for any other model.
 *
 * The area to mass ratio of the NGR record (radiation pressure) is not
 * read: AstDyS and NEODyS fit it only for a handful of small NEOs.
 */
[[nodiscard]] std::optional<NongravParameters> nongrav_of(
    const io::AstDysOrbit& orbit);

/**
 * @brief The LSP, NGR and extended COV records of @p nongrav on @p out,
 *        whose elements are already set.
 *
 * OrbFit's model 1 has a place for A2 only: A1 and A3 are left out, and so
 * are their rows of the covariance.
 */
void set_nongrav_records(io::AstDysOrbit& out,
                         const NongravParameters& nongrav);

/**
 * @brief The A_k after a fit: those it fitted (@p fitted_parameters, with
 *        its covariance) or, when it fitted none, the given ones.
 */
[[nodiscard]] std::optional<NongravParameters> nongrav_after_fit(
    const OrbitDeterminationResult& outcome,
    const std::vector<int>& fitted_parameters,
    const std::optional<NongravParameters>& given);

/**
 * @brief @p refined with the A_k of nongrav_after_fit(); fitted ones make
 *        it an ITALOccult orbit and
 *        are reported on standard output under @p name.
 */
[[nodiscard]] LoadedOrbit with_fitted_nongrav(
    LoadedOrbit refined, const OrbitDeterminationResult& outcome,
    const std::vector<int>& fitted_parameters, const std::string& name);

/// "A2 = -4.60e-14 +/- 2.4e-16 au/d^2" for each fitted A_k; empty without.
[[nodiscard]] std::string nongrav_summary(const NongravParameters& nongrav);

/// @p config propagating with the A_k of @p nongrav, unchanged without.
[[nodiscard]] AstDynConfig with_nongrav(
    AstDynConfig config, const std::optional<NongravParameters>& nongrav);

}  // namespace astdyn::pipeline

#endif  // ASTDYN_PIPELINE_ORBIT_NONGRAV_HPP
