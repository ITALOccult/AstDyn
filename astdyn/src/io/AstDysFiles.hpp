#pragma once
/// Readers of the files given to the AstDyS orbit fitter.

#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/physics_state.hpp>
#include <astdyn/observations/Observation.hpp>
#include <fstream>
#include <istream>
#include <string>
#include <vector>

namespace astdyn::io::astdys {

using EclipticElements = physics::KeplerianStateTyped<core::ECLIPJ2000>;

/// Format named by the extension of a file; "mpc" when none is known.
std::string format_of(const std::string& filename);

/// Format to use: the given one, or the one of the extension for "auto".
std::string resolved_format(const std::string& filename,
                            const std::string& format);

/// Observations of an .rwo ("rwo") or MPC ("mpc") file.
std::vector<observations::OpticalObservation> read_observations(
    const std::string& filename, const std::string& format);

/// Keplerian elements of an .eq1 or .oel file ("eq1" or "oel").
EclipticElements read_elements(const std::string& filename,
                               const std::string& format);

/// Opened JSON configuration file; throws when it cannot be opened.
std::ifstream open_config(const std::string& filename);

/// Reads the differential corrections settings of a JSON file into config.
void read_fit_config(std::istream& file, const std::string& filename,
                     AstDynConfig& config);

}  // namespace astdyn::io::astdys
