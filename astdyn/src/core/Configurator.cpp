/**
 * @file Configurator.cpp
 * @brief Settings of the AstDyn components from a JSON configuration.
 */
#include "astdyn/core/Configurator.hpp"

#include "ConfigurationFields.hpp"

#include <iostream>

namespace astdyn::core {

using json = nlohmann::json;

namespace {

void read_force_model(const json& p, propagation::PropagatorSettings& s) {
    read_field(p, "include_planets", s.include_planets);
    read_field(p, "include_relativity", s.include_relativity);
    read_field(p, "include_moon", s.include_moon);
    read_field(p, "include_asteroids", s.include_asteroids);
    read_field(p, "central_body_gm", s.central_body_gm);
    read_field(p, "ppn_beta", s.ppn_beta);
    read_field(p, "ppn_gamma", s.ppn_gamma);
    read_field(p, "include_earth_j2", s.include_earth_j2);
    read_field(p, "include_sun_j2", s.include_sun_j2);
    read_field(p, "integrate_in_ecliptic", s.integrate_in_ecliptic);
}

void read_perturbed_planets(const json& p,
                            propagation::PropagatorSettings& s) {
    read_field(p, "perturb_mercury", s.perturb_mercury);
    read_field(p, "perturb_venus", s.perturb_venus);
    read_field(p, "perturb_earth", s.perturb_earth);
    read_field(p, "perturb_mars", s.perturb_mars);
    read_field(p, "perturb_jupiter", s.perturb_jupiter);
    read_field(p, "perturb_saturn", s.perturb_saturn);
    read_field(p, "perturb_uranus", s.perturb_uranus);
    read_field(p, "perturb_neptune", s.perturb_neptune);
}

void read_asteroid_perturbers(const json& p,
                              propagation::PropagatorSettings& s) {
    read_field(p, "asteroid_ephemeris_file", s.asteroid_ephemeris_file);
    read_field(p, "include_asteroids_list", s.include_asteroids_list);
    read_field(p, "exclude_asteroids_list", s.exclude_asteroids_list);
    read_field(p, "use_default_asteroid_set", s.use_default_asteroid_set);
    read_field(p, "use_default_30_set", s.use_default_30_set);
}

void read_nongravitational(const json& p,
                           propagation::PropagatorSettings& s) {
    read_field(p, "include_yarkovsky", s.include_yarkovsky);
    read_field(p, "yarkovsky_a1", s.yarkovsky_a1);
    read_field(p, "yarkovsky_a2", s.yarkovsky_a2);
    read_field(p, "yarkovsky_a3", s.yarkovsky_a3);
    read_field(p, "include_radiation_pressure", s.include_radiation_pressure);
    read_field(p, "srp_area_to_mass_m2_kg", s.srp_area_to_mass_m2_kg);
    read_field(p, "srp_reflectivity_coefficient",
               s.srp_reflectivity_coefficient);
}

void read_outlier_rejection(
    const json& d, orbit_determination::DifferentialCorrectorSettings& s) {
    read_field(d, "outlier_sigma", s.outlier_sigma);
    read_field(d, "outlier_max_sigma", s.outlier_max_sigma);
    read_field(d, "outlier_min_sigma", s.outlier_min_sigma);
    read_field(d, "reject_outliers", s.reject_outliers);
}

}  // namespace

propagation::PropagatorSettings DynamicsConfigurator::parsePropagatorSettings(
    const json& j) {
    propagation::PropagatorSettings s;
    if (!j.contains("propagator")) return s;
    const json& p = j["propagator"];
    read_force_model(p, s);
    read_perturbed_planets(p, s);
    read_asteroid_perturbers(p, s);
    read_nongravitational(p, s);
    return s;
}

orbit_determination::DifferentialCorrectorSettings
OrbitFitConfigurator::parseDifferentialCorrectorSettings(const json& j) {
    orbit_determination::DifferentialCorrectorSettings s;
    if (!j.contains("differential_corrector")) return s;
    const json& d = j["differential_corrector"];
    read_field(d, "max_iterations", s.max_iterations);
    if (d.contains("convergence_tolerance_au"))
        s.convergence_tolerance = physics::Distance::from_au(
            d["convergence_tolerance_au"].get<double>());
    read_outlier_rejection(d, s);
    read_field(d, "compute_covariance", s.compute_covariance);
    read_field(d, "verbose", s.verbose);
    read_field(d, "use_line_search", s.use_line_search);
    read_field(d, "line_search_min_alpha", s.line_search_min_alpha);
    read_field(d, "rms_tolerance_arcsec", s.rms_tolerance_arcsec);
    read_field(d, "check_energy_barrier", s.check_energy_barrier);
    read_field(d, "energy_barrier_fraction", s.energy_barrier_fraction);
    return s;
}

std::shared_ptr<propagation::Propagator> DynamicsConfigurator::createPropagator(
    const json& j, std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem) {
    auto integr = createIntegrator(j);
    auto settings = parsePropagatorSettings(j);
    return std::make_shared<propagation::Propagator>(integr, ephem, settings);
}

orbit_determination::GaussIODSettings
OrbitFitConfigurator::parseGaussIODSettings(const json& j) {
    orbit_determination::GaussIODSettings s;
    if (!j.contains("gauss_iod")) return s;
    const json& g = j["gauss_iod"];
    read_field(g, "max_iterations", s.max_iterations);
    if (g.contains("tolerance_au"))
        s.tolerance =
            physics::Distance::from_au(g["tolerance_au"].get<double>());
    if (g.contains("min_separation_days"))
        s.min_separation = time::TimeDuration::from_days(
            g["min_separation_days"].get<double>());
    if (g.contains("max_separation_days"))
        s.max_separation = time::TimeDuration::from_days(
            g["max_separation_days"].get<double>());
    read_field(g, "use_light_time", s.use_light_time);
    read_field(g, "verbose", s.verbose);
    return s;
}

close_approach::CloseApproachSettings
DynamicsConfigurator::parseCloseApproachSettings(const json& j) {
    close_approach::CloseApproachSettings s;
    if (!j.contains("close_approach")) return s;
    const json& ca = j["close_approach"];
    if (ca.contains("detection_distance_au"))
        s.detection_distance =
            ca["detection_distance_au"].get<double>() * constants::AU;
    if (ca.contains("min_distance_au"))
        s.min_distance = ca["min_distance_au"].get<double>() * constants::AU;
    read_field(ca, "compute_b_plane", s.compute_b_plane);
    read_field(ca, "refine_time", s.refine_time);
    read_field(ca, "time_tolerance", s.time_tolerance);
    read_field(ca, "max_refinement_iter", s.max_refinement_iter);
    return s;
}

orbit_determination::GoodingIOD::Settings
OrbitFitConfigurator::parseGoodingIODSettings(const json& j) {
    orbit_determination::GoodingIOD::Settings s;
    if (!j.contains("gooding_iod")) return s;
    const json& g = j["gooding_iod"];
    read_field(g, "max_iterations", s.max_iterations);
    read_field(g, "tolerance_rad", s.tolerance_rad);
    read_field(g, "verbose", s.verbose);
    return s;
}

orbit_determination::ExtendedKalmanFilter::Settings
OrbitFitConfigurator::parseEKFSettings(const json& j) {
    orbit_determination::ExtendedKalmanFilter::Settings s;
    if (j.contains("ekf")) {
        auto e = j["ekf"];
        if (e.contains("default_ra_sigma_arcsec"))
            s.default_ra_sigma = e["default_ra_sigma_arcsec"].get<double>() *
                                 constants::ARCSEC_TO_RAD;
        if (e.contains("default_dec_sigma_arcsec"))
            s.default_dec_sigma = e["default_dec_sigma_arcsec"].get<double>() *
                                  constants::ARCSEC_TO_RAD;
    }
    return s;
}

astrometry::AstrometricSettings Configurator::parseAstrometricSettings(
    const json& j) {
    astrometry::AstrometricSettings s;
    if (j.contains("astrometry")) {
        auto a = j["astrometry"];
        if (a.contains("light_time_correction"))
            s.light_time_correction = a["light_time_correction"];
        if (a.contains("stellar_aberration"))
            s.aberrazione_differenziale = a["stellar_aberration"];
        if (a.contains("frame_conversion_to_equatorial"))
            s.frame_conversion_to_equatorial =
                a["frame_conversion_to_equatorial"];
    }
    return s;
}

orbit_determination::STMSettings DynamicsConfigurator::parseSTMSettings(
    const json& j) {
    orbit_determination::STMSettings s;
    if (j.contains("stm")) {
        auto stm = j["stm"];
        if (stm.contains("use_numerical_jacobian"))
            s.use_numerical_jacobian =
                stm["use_numerical_jacobian"].get<bool>();
        if (stm.contains("differentiation_step"))
            s.differentiation_step = stm["differentiation_step"].get<double>();
        if (stm.contains("jacobian"))
            orbit_determination::select_stm_jacobian(
                s, stm["jacobian"].get<std::string>());
        if (stm.contains("integrator"))
            orbit_determination::select_stm_integrator(
                s, stm["integrator"].get<std::string>());
        if (stm.contains("transport"))
            orbit_determination::select_stm_transport(
                s, stm["transport"].get<std::string>());
    }
    return s;
}

}  // namespace astdyn::core
