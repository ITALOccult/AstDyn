#ifndef ASTDYN_IO_ASTDYSORBITFITTER_HPP
#define ASTDYN_IO_ASTDYSORBITFITTER_HPP

#include <string>
#include <vector>
#include <optional>
#include "astdyn/core/physics_state.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Switch.hpp"

namespace astdyn {
namespace io {

/// Fitted orbit and residuals of a fit on AstDyS data.
struct AstDysFitStatistics {
    std::string object_name;
    physics::KeplerianStateTyped<core::ECLIPJ2000> fitted_orbit;
    bool converged = false;
    int num_iterations = 0;
    double rms_ra = 0.0;
    double rms_dec = 0.0;
    double chi_squared = 0.0;
};

struct AstDysFitResult : AstDysFitStatistics {
    int num_observations_loaded = 0;
    int num_observations_used = 0;
    int num_outliers = 0;

    std::optional<physics::KeplerianStateTyped<core::ECLIPJ2000>>
        reference_orbit;
    std::optional<double> delta_a_km;
    std::optional<double> delta_e;
    std::optional<double> delta_i_arcsec;
};

/// Equinoctial elements as AstDyS writes them in .eq1 and .oel files:
/// semi-major axis in AU, mean longitude in degrees.
struct AstDysEquinoctial {
    double a_au = 0.0;
    double h = 0.0;
    double k = 0.0;
    double p = 0.0;
    double q = 0.0;
    double lambda_deg = 0.0;
};

/** @brief Observations and starting elements of the fit. */
class AstDysFitData {
public:
    void set_observations_file(const std::string& filename,
                               const std::string& format = "auto");
    void set_observations(
        const std::vector<observations::OpticalObservation>& observations);

    void set_elements_file(const std::string& filename,
                           const std::string& format = "auto");
    void set_elements(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements);

    /// Converte elementi equinoziali AstDyS (a, h, k, p, q, lambda + epoca) in
    /// elementi kepleriani tipizzati nel frame ECLIPJ2000. Utility pura.
    static physics::KeplerianStateTyped<core::ECLIPJ2000>
    equinoctial_to_keplerian(const AstDysEquinoctial& elements,
                             time::EpochTDB epoch);

protected:
    std::vector<observations::OpticalObservation> observations_;
    std::optional<physics::KeplerianStateTyped<core::ECLIPJ2000>>
        initial_elements_;
    bool verbose_ = false;
};

/** @brief Configuration, reference orbit and verbosity of the fit. */
class AstDysFitOptions : public AstDysFitData {
public:
    AstDysFitOptions() = default;

    void set_config_file(const std::string& filename);
    void set_config(const AstDynConfig& config) { config_ = config; }
    void set_reference_orbit(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements);

    void set_verbose(core::Switch progress) {
        verbose_ = core::is_on(progress);
    }
    [[deprecated(
        "use set_verbose(core::Switch); will be removed by 2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_verbose(bool verbose) {
        set_verbose(core::Switch{verbose});
    }

protected:
    std::optional<physics::KeplerianStateTyped<core::ECLIPJ2000>>
        reference_orbit_;
    std::optional<AstDynConfig> config_;
};

class AstDysOrbitFitter : public AstDysFitOptions {
public:
    using AstDysFitOptions::AstDysFitOptions;

    AstDysFitResult fit();

    static AstDysFitResult fit_from_astdys(
        const std::string& object_name, const std::string& download_dir = ".");
};

}  // namespace io
}  // namespace astdyn

#endif  // ASTDYN_IO_ASTDYSORBITFITTER_HPP
