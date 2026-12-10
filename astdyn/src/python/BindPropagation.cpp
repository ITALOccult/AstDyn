#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonModules.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

using propagation::PropagatorSettings;
using SettingsClass = py::class_<PropagatorSettings>;

void add_model_switches(SettingsClass& settings) {
    settings.def(py::init<>())
        .def_readwrite("include_planets", &PropagatorSettings::include_planets)
        .def_readwrite("include_relativity",
                       &PropagatorSettings::include_relativity)
        .def_readwrite("include_moon", &PropagatorSettings::include_moon)
        .def_readwrite("include_asteroids",
                       &PropagatorSettings::include_asteroids)
        .def_readwrite("central_body_gm", &PropagatorSettings::central_body_gm)
        .def_readwrite("ppn_beta", &PropagatorSettings::ppn_beta)
        .def_readwrite("ppn_gamma", &PropagatorSettings::ppn_gamma)
        .def_readwrite("asteroid_ephemeris_file",
                       &PropagatorSettings::asteroid_ephemeris_file)
        .def_readwrite("integrate_in_ecliptic",
                       &PropagatorSettings::integrate_in_ecliptic);
}

void add_planet_switches(SettingsClass& settings) {
    settings
        .def_readwrite("perturb_mercury", &PropagatorSettings::perturb_mercury)
        .def_readwrite("perturb_venus", &PropagatorSettings::perturb_venus)
        .def_readwrite("perturb_earth", &PropagatorSettings::perturb_earth)
        .def_readwrite("perturb_mars", &PropagatorSettings::perturb_mars)
        .def_readwrite("perturb_jupiter", &PropagatorSettings::perturb_jupiter)
        .def_readwrite("perturb_saturn", &PropagatorSettings::perturb_saturn)
        .def_readwrite("perturb_uranus", &PropagatorSettings::perturb_uranus)
        .def_readwrite("perturb_neptune", &PropagatorSettings::perturb_neptune);
}

void add_non_gravitational(SettingsClass& settings) {
    settings
        .def_readwrite("include_yarkovsky",
                       &PropagatorSettings::include_yarkovsky)
        .def_readwrite("yarkovsky_a1", &PropagatorSettings::yarkovsky_a1)
        .def_readwrite("yarkovsky_a2", &PropagatorSettings::yarkovsky_a2)
        .def_readwrite("yarkovsky_a3", &PropagatorSettings::yarkovsky_a3)
        .def_readwrite("include_radiation_pressure",
                       &PropagatorSettings::include_radiation_pressure)
        .def_readwrite("srp_area_to_mass_m2_kg",
                       &PropagatorSettings::srp_area_to_mass_m2_kg)
        .def_readwrite("srp_reflectivity_coefficient",
                       &PropagatorSettings::srp_reflectivity_coefficient);
}

void bind_settings(py::module_& m) {
    SettingsClass settings(m, "PropagatorSettings");
    add_model_switches(settings);
    add_planet_switches(settings);
    add_non_gravitational(settings);
}

void bind_runge_kutta(py::module_& m) {
    using propagation::Integrator;
    py::class_<Integrator, std::shared_ptr<Integrator>>(m, "Integrator")
        .def("reset_statistics", &Integrator::reset_statistics);

    py::class_<propagation::RK4Integrator, Integrator,
               std::shared_ptr<propagation::RK4Integrator>>(m, "RK4Integrator")
        .def(py::init<double>());

    py::class_<propagation::RKF78Integrator, Integrator,
               std::shared_ptr<propagation::RKF78Integrator>>(m,
                                                              "RKF78Integrator")
        .def(py::init<double, double>());
}

void bind_symplectic(py::module_& m) {
    using namespace propagation;
    py::class_<AASIntegrator, Integrator, std::shared_ptr<AASIntegrator>>(
        m, "AASIntegrator")
        .def(py::init<double, std::vector<double>>(),
             py::arg("precision") = AAS_DEFAULT_PRECISION,
             py::arg("gms") = std::vector<double>{SUN_GM_AU3_DAY2});

    py::class_<SABA4Integrator, Integrator, std::shared_ptr<SABA4Integrator>>(
        m, "SABA4Integrator")
        .def(py::init<double, double, double, double>(),
             py::arg("initial_step") = SABA4_DEFAULT_INITIAL_STEP_DAYS,
             py::arg("tolerance") = SABA4_DEFAULT_TOLERANCE,
             py::arg("min_step") = SABA4_DEFAULT_MIN_STEP_DAYS,
             py::arg("max_step") = DEFAULT_MAX_STEP_DAYS);
}

void bind_propagator(py::module_& m) {
    using propagation::Propagator;
    py::class_<Propagator, std::shared_ptr<Propagator>>(m, "Propagator")
        .def(py::init<std::shared_ptr<propagation::Integrator>,
                      std::shared_ptr<ephemeris::PlanetaryEphemeris>,
                      const PropagatorSettings&>(),
             py::arg("integrator"), py::arg("ephem"),
             py::arg("settings") = PropagatorSettings())
        .def("propagate_cartesian",
             [](Propagator& self,
                const physics::CartesianStateTyped<core::GCRF>& initial,
                const time::EpochTDB& t) {
                 return self.propagate_cartesian(initial, t);
             });
}

}  // namespace

void bind_propagation(py::module_& m) {
    bind_settings(m);
    bind_runge_kutta(m);
    bind_symplectic(m);
    bind_propagator(m);
}

}  // namespace astdyn::python
