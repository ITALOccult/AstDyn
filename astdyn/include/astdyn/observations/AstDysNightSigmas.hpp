/**
 * @file AstDysNightSigmas.hpp
 * @brief The per-observation sigmas of an AstDyS .rwo, without the night
 *        factor AstDyS has already put in them.
 */
#ifndef ASTDYN_OBSERVATIONS_ASTDYS_NIGHT_SIGMAS_HPP
#define ASTDYN_OBSERVATIONS_ASTDYS_NIGHT_SIGMAS_HPP

#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/**
 * @brief Divides the sigma of every .rwo observation by sqrt(N), N being the
 *        .rwo observations of its station on the same UTC date.
 *
 * AstDyS (error model fcct14) writes in the .rwo the station's sigma times
 * sqrt(N): on pompeja_203.rwo and 820987.rwo, 4740 of 4786 sigmas are the
 * station's value times sqrt(N) counted that way (T05: 0.6" gives 1.039"
 * with 3 observations, 1.200" with 4). Another night model applied on top
 * would count the same correlation twice. Find_Orb does the same division.
 *
 * Only observations read from a .rwo (astdys_selected set) are changed,
 * counting all of them, selected or not, as AstDyS does.
 *
 * @return number of observations whose sigma was divided
 */
int remove_astdys_night_factor(std::vector<OpticalObservation>& observations);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_ASTDYS_NIGHT_SIGMAS_HPP
