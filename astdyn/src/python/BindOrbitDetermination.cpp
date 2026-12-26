#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonDefaults.hpp"
#include "PythonModules.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/pipeline/FitOptions.hpp"
#include "astdyn/io/MPCParser.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/orbit_determination/CovariancePropagator.hpp"
#include "astdyn/orbit_determination/ExtendedKalmanFilter.hpp"
#include "astdyn/orbit_determination/GoodingIOD.hpp"
#include "astdyn/orbit_determination/OrbFitAPI.hpp"
#include "astdyn/orbit_determination/ResidualAnalysis.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/Propagator.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

namespace od = orbit_determination;
using observations::OpticalObservation;
using GcrfState = physics::CartesianStateTyped<core::GCRF>;

void bind_observation_files(py::module_& m) {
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
}

void bind_optical_observation(py::module_& m) {
    py::class_<OpticalObservation>(m, "OpticalObservation")
        .def(py::init<>())
        .def_readwrite("time", &OpticalObservation::time)
        .def_readwrite("ra", &OpticalObservation::ra)
        .def_readwrite("dec", &OpticalObservation::dec)
        .def_readwrite("sigma_ra", &OpticalObservation::sigma_ra)
        .def_readwrite("sigma_dec", &OpticalObservation::sigma_dec)
        .def_readwrite("magnitude", &OpticalObservation::magnitude);
}

void bind_gooding_guess(py::module_& m) {
    using Guess = od::GoodingRangeGuess;
    py::class_<Guess>(m, "GoodingRangeGuess")
        .def(py::init([](physics::Distance rho1, physics::Distance rho3) {
                 return Guess{rho1, rho3};
             }),
             py::arg("rho1"), py::arg("rho3"))
        .def_readwrite("rho1", &Guess::rho1)
        .def_readwrite("rho3", &Guess::rho3);
}

void bind_gooding(py::module_& m) {
    using Result = od::GoodingIODResult;
    bind_gooding_guess(m);
    py::class_<od::GoodingIOD>(m, "GoodingIOD")
        .def(py::init<std::shared_ptr<ephemeris::PlanetaryEphemeris>>(),
             py::arg("ephem"))
        .def("compute", &od::GoodingIOD::compute);

    py::class_<Result>(m, "GoodingIODResult")
        .def_readwrite("success", &Result::success)
        .def_readwrite("error_message", &Result::error_message)
        .def_readwrite("solutions", &Result::solutions);

    py::class_<Result::Solution>(m, "GoodingSolution")
        .def_readwrite("state", &Result::Solution::state)
        .def_readwrite("rho1", &Result::Solution::rho1)
        .def_readwrite("rho3", &Result::Solution::rho3);
}

void bind_kalman_filter(py::module_& m) {
    py::class_<od::ExtendedKalmanFilter>(m, "EKF")
        .def(py::init<std::shared_ptr<propagation::Propagator>>())
        .def("update", &od::ExtendedKalmanFilter::update);

    py::class_<od::EKFResult>(m, "EKFResult")
        .def_readwrite("state", &od::EKFResult::state)
        .def_readwrite("covariance", &od::EKFResult::covariance)
        .def_readwrite("innovation", &od::EKFResult::innovation);
}

void bind_covariance_propagator(py::module_& m) {
    using Covariance = od::CovariancePropagator<core::GCRF>;
    py::class_<Covariance>(m, "CovariancePropagator")
        .def(py::init<std::shared_ptr<propagation::Propagator>>())
        .def("set_initial", &Covariance::set_initial)
        .def("propagate", &Covariance::propagate)
        .def("get_covariance", &Covariance::get_covariance)
        .def("get_state", &Covariance::get_state)
        .def("get_stm", &Covariance::get_stm);
}

void set_engine_fit_options(AstDynEngine& engine,
                            const pipeline::FitOptions& options) {
    AstDynConfig config = engine.config();
    pipeline::apply_fit_options(options, config);
    engine.set_config(config);
}

void bind_engine(py::module_& m) {
    py::class_<AstDynEngine>(m, "AstDynEngine")
        .def(py::init<>())
        .def("load_config", &AstDynEngine::load_config)
        .def("fit_options",
             [](const AstDynEngine& engine) {
                 return pipeline::fit_options_of(engine.config());
             })
        .def("set_fit_options", &set_engine_fit_options)
        .def("load_observations", &AstDynEngine::load_observations)
        .def("fit_orbit", &AstDynEngine::fit_orbit)
        .def("compute_ephemeris", &AstDynEngine::compute_ephemeris);
}

void bind_orbfit_result(py::module_& m) {
    using od::OrbFitResult;
    py::class_<OrbFitResult>(m, "OrbFitResult")
        .def_readonly("success", &OrbFitResult::success)
        .def_readonly("message", &OrbFitResult::message)
        .def_readonly("iterations", &OrbFitResult::iterations)
        .def_readonly("num_observations", &OrbFitResult::num_observations)
        .def_readonly("num_outliers", &OrbFitResult::num_outliers)
        .def_readonly("delta_a_km", &OrbFitResult::delta_a_km)
        .def_readonly("delta_e", &OrbFitResult::delta_e)
        .def_property_readonly(
            "rms_ra_mas",
            [](const OrbFitResult& self) { return self.rms_ra.value; })
        .def_property_readonly("rms_dec_mas", [](const OrbFitResult& self) {
            return self.rms_dec.value;
        });
}

void bind_orbfit_api(py::module_& m) {
    py::class_<od::OrbFitAPI>(m, "OrbFitAPI")
        .def_static("run_fit", [](const std::string& eq1_file,
                                  const std::string& rwo_file,
                                  const std::string& config_file, bool verbose,
                                  const std::string& de441_path) {
            return od::OrbFitAPI::run_fit(
                {eq1_file, rwo_file, config_file, de441_path, verbose});
        });
}

propagation::PropagatorSettings settings_without_planets() {
    propagation::PropagatorSettings settings;
    settings.include_planets = false;
    return settings;
}

/// Residual report of an orbit with the planets switched off.
std::string analyze_orbit(const GcrfState& state,
                          const std::vector<OpticalObservation>& obs) {
    auto propagator = std::make_shared<propagation::Propagator>(
        std::make_unique<propagation::RKF78Integrator>(
            ANALYZE_ORBIT_INITIAL_STEP_DAYS),
        std::make_shared<ephemeris::PlanetaryEphemeris>(),
        settings_without_planets());
    return od::ResidualAnalysis::analyze_orbit(state, obs, propagator)
        .report_text;
}

}  // namespace

void bind_orbit_determination(py::module_& m) {
    bind_observation_files(m);
    bind_optical_observation(m);
    bind_gooding(m);
    bind_kalman_filter(m);
    bind_covariance_propagator(m);
    bind_engine(m);
    bind_orbfit_result(m);
    bind_orbfit_api(m);
    m.def("analyze_orbit", &analyze_orbit);
}

}  // namespace astdyn::python
