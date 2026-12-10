#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/eigen.h>

#include "astdyn/AstDyn.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/io/MPCParser.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/orbit_determination/GoodingIOD.hpp"
#include "astdyn/orbit_determination/ExtendedKalmanFilter.hpp"
#include "astdyn/orbit_determination/ResidualAnalysis.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/orbit_determination/CovariancePropagator.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/io/HorizonsClient.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"
#include "astdyn/orbit_determination/DifferentialCorrector.hpp"
#include "astdyn/orbit_determination/OrbFitAPI.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/Astrometry.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"

namespace py = pybind11;
using namespace astdyn;

PYBIND11_MODULE(pyastdyn, m) {
    m.doc() = "Python bindings for AstDyn - High-precision Asteroid Dynamics";

    // --- Time Module ---
    py::class_<time::EpochTDB>(m, "EpochTDB")
        .def_static("from_jd", &time::EpochTDB::from_jd)
        .def_static("from_mjd", &time::EpochTDB::from_mjd)
        .def_static("now",
                    []() {
                        return time::to_tdb(
                            time::EpochTT::from_mjd(time::now(TimeScale::TT)));
                    })
        .def("jd", &time::EpochTDB::jd)
        .def("mjd", &time::EpochTDB::mjd)
        .def("__repr__", [](const time::EpochTDB& self) {
            return "<pyastdyn.EpochTDB MJD=" + std::to_string(self.mjd()) + ">";
        });

    py::class_<time::EpochUTC>(m, "EpochUTC")
        .def_static("from_mjd", &time::EpochUTC::from_mjd)
        .def("mjd", &time::EpochUTC::mjd)
        .def("to_tdb",
             [](const time::EpochUTC& self) { return time::to_tdb(self); });

    // --- Astrometry Module ---
    py::class_<astrometry::Angle>(m, "Angle")
        .def_static("from_deg", &astrometry::Angle::from_deg)
        .def_static("from_rad", &astrometry::Angle::from_rad)
        .def_static("from_arcsec", &astrometry::Angle::from_arcsec)
        .def("to_deg", &astrometry::Angle::to_deg)
        .def("to_rad", &astrometry::Angle::to_rad);

    py::class_<astrometry::RightAscension, astrometry::Angle>(m,
                                                              "RightAscension")
        .def(py::init<astrometry::Angle>());

    py::class_<astrometry::Declination, astrometry::Angle>(m, "Declination")
        .def(py::init<astrometry::Angle>());

    // --- Physics Module ---
    py::class_<physics::CartesianStateTyped<core::GCRF>>(m,
                                                         "CartesianStateGCRF")
        .def_property_readonly(
            "epoch",
            [](const physics::CartesianStateTyped<core::GCRF>& self) {
                return self.epoch;
            })
        .def_property_readonly(
            "position",
            [](const physics::CartesianStateTyped<core::GCRF>& self) {
                return self.position.to_eigen_si();
            })
        .def_property_readonly(
            "velocity",
            [](const physics::CartesianStateTyped<core::GCRF>& self) {
                return self.velocity.to_eigen_si();
            })
        .def("norm_au",
             [](const physics::CartesianStateTyped<core::GCRF>& self) {
                 return self.position.norm().to_au();
             });

    // --- Ephemeris Module ---
    py::enum_<astdyn::ephemeris::CelestialBody>(m, "CelestialBody")
        .value("SUN", astdyn::ephemeris::CelestialBody::SUN)
        .value("MERCURY", astdyn::ephemeris::CelestialBody::MERCURY)
        .value("VENUS", astdyn::ephemeris::CelestialBody::VENUS)
        .value("EARTH", astdyn::ephemeris::CelestialBody::EARTH)
        .value("MARS", astdyn::ephemeris::CelestialBody::MARS)
        .value("JUPITER", astdyn::ephemeris::CelestialBody::JUPITER)
        .value("SATURN", astdyn::ephemeris::CelestialBody::SATURN)
        .value("URANUS", astdyn::ephemeris::CelestialBody::URANUS)
        .value("NEPTUNE", astdyn::ephemeris::CelestialBody::NEPTUNE)
        .value("MOON", astdyn::ephemeris::CelestialBody::MOON)
        .export_values();

    py::class_<astdyn::ephemeris::PlanetaryEphemeris,
               std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris>>(
        m, "PlanetaryEphemeris")
        .def(py::init<>())  // Add default constructor for Python to create
                            // instances
        .def("get_position",
             [](astdyn::ephemeris::PlanetaryEphemeris& self,
                astdyn::ephemeris::CelestialBody body,
                astdyn::time::EpochTDB t) {
                 return self.getPosition(body, t)
                     .to_eigen_si();  // returns Eigen::Vector3d in meters
             })
        .def_static("set_provider",
                    &astdyn::ephemeris::PlanetaryEphemeris::setGlobalProvider);

    // --- IO Module ---
    py::class_<io::MPCParser>(m, "MPCParser")
        .def_static("parse_line", &io::MPCParser::parse_line)
        .def_static("parse_file", &io::MPCParser::parse_file);

    m.def(
        "load_observatory_codes",
        [](const std::string& path) {
            return observations::ObservatoryDatabase::getInstance()
                .loadFromMPCFile(path);
        },
        py::arg("path"));

    py::class_<observations::OpticalObservation>(m, "OpticalObservation")
        .def(py::init<>())
        .def_readwrite("time", &observations::OpticalObservation::time)
        .def_readwrite("ra", &observations::OpticalObservation::ra)
        .def_readwrite("dec", &observations::OpticalObservation::dec)
        .def_readwrite("sigma_ra", &observations::OpticalObservation::sigma_ra)
        .def_readwrite("sigma_dec",
                       &observations::OpticalObservation::sigma_dec)
        .def_readwrite("magnitude",
                       &observations::OpticalObservation::magnitude);

    // --- OD Module ---
    py::class_<orbit_determination::GoodingIOD>(m, "GoodingIOD")
        .def(py::init<std::shared_ptr<ephemeris::PlanetaryEphemeris>>(),
             py::arg("ephem"))
        .def("compute", &orbit_determination::GoodingIOD::compute);

    py::class_<orbit_determination::GoodingIODResult>(m, "GoodingIODResult")
        .def_readwrite("success",
                       &orbit_determination::GoodingIODResult::success)
        .def_readwrite("error_message",
                       &orbit_determination::GoodingIODResult::error_message)
        .def_readwrite("solutions",
                       &orbit_determination::GoodingIODResult::solutions);

    py::class_<orbit_determination::GoodingIODResult::Solution>(
        m, "GoodingSolution")
        .def_readwrite("state",
                       &orbit_determination::GoodingIODResult::Solution::state)
        .def_readwrite("rho1",
                       &orbit_determination::GoodingIODResult::Solution::rho1)
        .def_readwrite("rho3",
                       &orbit_determination::GoodingIODResult::Solution::rho3);

    py::class_<orbit_determination::ExtendedKalmanFilter>(m, "EKF")
        .def(py::init<std::shared_ptr<propagation::Propagator>>())
        .def("update", &orbit_determination::ExtendedKalmanFilter::update);

    py::class_<orbit_determination::EKFResult>(m, "EKFResult")
        .def_readwrite("state", &orbit_determination::EKFResult::state)
        .def_readwrite("covariance",
                       &orbit_determination::EKFResult::covariance)
        .def_readwrite("innovation",
                       &orbit_determination::EKFResult::innovation);

    py::class_<orbit_determination::CovariancePropagator<core::GCRF>>(
        m, "CovariancePropagator")
        .def(py::init<std::shared_ptr<propagation::Propagator>>())
        .def(
            "set_initial",
            &orbit_determination::CovariancePropagator<core::GCRF>::set_initial)
        .def("propagate",
             &orbit_determination::CovariancePropagator<core::GCRF>::propagate)
        .def("get_covariance", &orbit_determination::CovariancePropagator<
                                   core::GCRF>::get_covariance)
        .def("get_state",
             &orbit_determination::CovariancePropagator<core::GCRF>::get_state)
        .def("get_stm",
             &orbit_determination::CovariancePropagator<core::GCRF>::get_stm);

    // --- Propagation Module ---
    py::class_<propagation::PropagatorSettings>(m, "PropagatorSettings")
        .def(py::init<>())
        .def_readwrite("include_planets",
                       &propagation::PropagatorSettings::include_planets)
        .def_readwrite("include_relativity",
                       &propagation::PropagatorSettings::include_relativity)
        .def_readwrite("include_moon",
                       &propagation::PropagatorSettings::include_moon)
        .def_readwrite("include_asteroids",
                       &propagation::PropagatorSettings::include_asteroids)
        .def_readwrite("perturb_mercury",
                       &propagation::PropagatorSettings::perturb_mercury)
        .def_readwrite("perturb_venus",
                       &propagation::PropagatorSettings::perturb_venus)
        .def_readwrite("perturb_earth",
                       &propagation::PropagatorSettings::perturb_earth)
        .def_readwrite("perturb_mars",
                       &propagation::PropagatorSettings::perturb_mars)
        .def_readwrite("perturb_jupiter",
                       &propagation::PropagatorSettings::perturb_jupiter)
        .def_readwrite("perturb_saturn",
                       &propagation::PropagatorSettings::perturb_saturn)
        .def_readwrite("perturb_uranus",
                       &propagation::PropagatorSettings::perturb_uranus)
        .def_readwrite("perturb_neptune",
                       &propagation::PropagatorSettings::perturb_neptune)
        .def_readwrite("central_body_gm",
                       &propagation::PropagatorSettings::central_body_gm)
        .def_readwrite("ppn_beta", &propagation::PropagatorSettings::ppn_beta)
        .def_readwrite("ppn_gamma", &propagation::PropagatorSettings::ppn_gamma)
        .def_readwrite(
            "asteroid_ephemeris_file",
            &propagation::PropagatorSettings::asteroid_ephemeris_file)
        .def_readwrite("integrate_in_ecliptic",
                       &propagation::PropagatorSettings::integrate_in_ecliptic)
        .def_readwrite("include_yarkovsky",
                       &propagation::PropagatorSettings::include_yarkovsky)
        .def_readwrite("yarkovsky_a1",
                       &propagation::PropagatorSettings::yarkovsky_a1)
        .def_readwrite("yarkovsky_a2",
                       &propagation::PropagatorSettings::yarkovsky_a2)
        .def_readwrite("yarkovsky_a3",
                       &propagation::PropagatorSettings::yarkovsky_a3)
        .def_readwrite(
            "include_radiation_pressure",
            &propagation::PropagatorSettings::include_radiation_pressure)
        .def_readwrite("srp_area_to_mass_m2_kg",
                       &propagation::PropagatorSettings::srp_area_to_mass_m2_kg)
        .def_readwrite(
            "srp_reflectivity_coefficient",
            &propagation::PropagatorSettings::srp_reflectivity_coefficient);

    py::class_<propagation::Integrator,
               std::shared_ptr<propagation::Integrator>>(m, "Integrator")
        .def("reset_statistics", &propagation::Integrator::reset_statistics);

    py::class_<propagation::RK4Integrator, propagation::Integrator,
               std::shared_ptr<propagation::RK4Integrator>>(m, "RK4Integrator")
        .def(py::init<double>());

    py::class_<propagation::RKF78Integrator, propagation::Integrator,
               std::shared_ptr<propagation::RKF78Integrator>>(m,
                                                              "RKF78Integrator")
        .def(py::init<double, double>());

    py::class_<propagation::AASIntegrator, propagation::Integrator,
               std::shared_ptr<propagation::AASIntegrator>>(m, "AASIntegrator")
        .def(
            py::init<double, std::vector<double>>(),
            py::arg("precision") = propagation::AAS_DEFAULT_PRECISION,
            py::arg("gms") = std::vector<double>{propagation::SUN_GM_AU3_DAY2});

    py::class_<propagation::SABA4Integrator, propagation::Integrator,
               std::shared_ptr<propagation::SABA4Integrator>>(m,
                                                              "SABA4Integrator")
        .def(py::init<double, double, double, double>(),
             py::arg("initial_step") = 1.0, py::arg("tolerance") = 1e-6,
             py::arg("min_step") = 1e-6, py::arg("max_step") = 100.0);

    py::class_<propagation::Propagator,
               std::shared_ptr<propagation::Propagator>>(m, "Propagator")
        .def(py::init<std::shared_ptr<propagation::Integrator>,
                      std::shared_ptr<ephemeris::PlanetaryEphemeris>,
                      const propagation::PropagatorSettings&>(),
             py::arg("integrator"), py::arg("ephem"),
             py::arg("settings") = propagation::PropagatorSettings())
        .def("propagate_cartesian",
             [](propagation::Propagator& self,
                const physics::CartesianStateTyped<core::GCRF>& initial,
                const time::EpochTDB& t) {
                 return self.propagate_cartesian(initial, t);
             });

    // --- Ephemeris Providers ---
    py::class_<ephemeris::EphemerisProvider,
               std::shared_ptr<ephemeris::EphemerisProvider>>(
        m, "EphemerisProvider");

    py::class_<ephemeris::DE441Provider, ephemeris::EphemerisProvider,
               std::shared_ptr<ephemeris::DE441Provider>>(m, "DE441Provider")
        .def(py::init<const std::string&>());

    // --- High-Level APIs ---
    py::class_<AstDynEngine>(m, "AstDynEngine")
        .def(py::init<>())
        .def("load_observations", &AstDynEngine::load_observations)
        .def("fit_orbit", &AstDynEngine::fit_orbit)
        .def("compute_ephemeris", &AstDynEngine::compute_ephemeris);

    py::class_<orbit_determination::OrbFitResult>(m, "OrbFitResult")
        .def_readonly("success", &orbit_determination::OrbFitResult::success)
        .def_readonly("message", &orbit_determination::OrbFitResult::message)
        .def_readonly("iterations",
                      &orbit_determination::OrbFitResult::iterations)
        .def_readonly("num_observations",
                      &orbit_determination::OrbFitResult::num_observations)
        .def_readonly("num_outliers",
                      &orbit_determination::OrbFitResult::num_outliers)
        .def_readonly("delta_a_km",
                      &orbit_determination::OrbFitResult::delta_a_km)
        .def_readonly("delta_e", &orbit_determination::OrbFitResult::delta_e)
        .def_property_readonly(
            "rms_ra_mas",
            [](const orbit_determination::OrbFitResult& self) {
                return self.rms_ra.value;
            })
        .def_property_readonly(
            "rms_dec_mas", [](const orbit_determination::OrbFitResult& self) {
                return self.rms_dec.value;
            });

    py::class_<orbit_determination::OrbFitAPI>(m, "OrbFitAPI")
        .def_static("run_fit", [](const std::string& eq1_file,
                                  const std::string& rwo_file,
                                  const std::string& config_file, bool verbose,
                                  const std::string& de441_path) {
            return orbit_determination::OrbFitAPI::run_fit(
                {eq1_file, rwo_file, config_file, de441_path, verbose});
        });

    m.def("analyze_orbit",
          [](const physics::CartesianStateTyped<core::GCRF>& state,
             const std::vector<observations::OpticalObservation>& obs) {
              // Default to non-perturbing if no provider set
              auto propagator = std::make_shared<propagation::Propagator>(
                  std::make_unique<propagation::RKF78Integrator>(0.1),
                  std::make_shared<ephemeris::PlanetaryEphemeris>(),
                  propagation::PropagatorSettings{.include_planets = false});
              auto summary =
                  orbit_determination::ResidualAnalysis::analyze_orbit(
                      state, obs, propagator);
              return summary.report_text;
          });

    // --- Occultation Module ---
    py::class_<astrometry::SkyDirection>(m, "SkyDirection")
        .def(py::init<astrometry::RightAscension, astrometry::Declination>(),
             py::arg("ra"), py::arg("dec"));

    py::class_<astrometry::AsteroidSighting>(m, "AsteroidSighting")
        .def(py::init([](const astrometry::SkyDirection& place,
                         double distance_km, const astrometry::Angle& dra_dt,
                         const astrometry::Angle& ddec_dt) {
                 return astrometry::AsteroidSighting{
                     place, physics::Distance::from_km(distance_km), dra_dt,
                     ddec_dt};
             }),
             py::arg("place"), py::arg("distance_km"),
             py::arg("dra_dt_per_hour"), py::arg("ddec_dt_per_hour"));

    py::class_<astrometry::EventDirections>(m, "EventDirections")
        .def(py::init<astrometry::SkyDirection, astrometry::AsteroidSighting>(),
             py::arg("star"), py::arg("asteroid"));

    py::class_<astrometry::OccultationParameters>(m, "OccultationParameters")
        .def_property_readonly(
            "xi_ca_km",
            [](const astrometry::OccultationParameters& self) {
                return self.xi_ca.to_km();
            })
        .def_property_readonly(
            "eta_ca_km",
            [](const astrometry::OccultationParameters& self) {
                return self.eta_ca.to_km();
            })
        .def_property_readonly(
            "impact_parameter_km",
            [](const astrometry::OccultationParameters& self) {
                return self.impact_parameter.to_km();
            })
        .def_property_readonly(
            "shadow_velocity_km_s",
            [](const astrometry::OccultationParameters& self) {
                return self.shadow_velocity.to_km_s();
            })
        .def_property_readonly(
            "position_angle_deg",
            [](const astrometry::OccultationParameters& self) {
                return self.position_angle.to_deg();
            })
        .def_readonly("t_ca", &astrometry::OccultationParameters::t_ca);

    py::class_<astrometry::OccultationLogic>(m, "OccultationLogic")
        .def_static("compute_parameters",
                    &astrometry::OccultationLogic::compute_parameters,
                    py::arg("event"), py::arg("t_ca"),
                    py::arg("ephem") =
                        std::shared_ptr<ephemeris::PlanetaryEphemeris>{});

    m.attr("VERSION") = Version::string;
}
