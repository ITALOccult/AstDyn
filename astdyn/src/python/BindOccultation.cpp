#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonModules.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

using namespace astrometry;
using ParametersClass = py::class_<OccultationParameters>;

AsteroidSighting make_sighting(const SkyDirection& place, double distance_km,
                               const Angle& dra_dt, const Angle& ddec_dt) {
    return AsteroidSighting{place, physics::Distance::from_km(distance_km),
                            dra_dt, ddec_dt};
}

void bind_event_directions(py::module_& m) {
    py::class_<SkyDirection>(m, "SkyDirection")
        .def(py::init<RightAscension, Declination>(), py::arg("ra"),
             py::arg("dec"));

    py::class_<AsteroidSighting>(m, "AsteroidSighting")
        .def(py::init(&make_sighting), py::arg("place"), py::arg("distance_km"),
             py::arg("dra_dt_per_hour"), py::arg("ddec_dt_per_hour"));

    py::class_<EventDirections>(m, "EventDirections")
        .def(py::init<SkyDirection, AsteroidSighting>(), py::arg("star"),
             py::arg("asteroid"));
}

void add_fundamental_plane(ParametersClass& parameters) {
    parameters
        .def_property_readonly("xi_ca_km",
                               [](const OccultationParameters& self) {
                                   return self.xi_ca.to_km();
                               })
        .def_property_readonly("eta_ca_km",
                               [](const OccultationParameters& self) {
                                   return self.eta_ca.to_km();
                               })
        .def_property_readonly("impact_parameter_km",
                               [](const OccultationParameters& self) {
                                   return self.impact_parameter.to_km();
                               });
}

void add_shadow_motion(ParametersClass& parameters) {
    parameters
        .def_property_readonly("shadow_velocity_km_s",
                               [](const OccultationParameters& self) {
                                   return self.shadow_velocity.to_km_s();
                               })
        .def_property_readonly("position_angle_deg",
                               [](const OccultationParameters& self) {
                                   return self.position_angle.to_deg();
                               })
        .def_readonly("t_ca", &OccultationParameters::t_ca);
}

void bind_parameters(py::module_& m) {
    ParametersClass parameters(m, "OccultationParameters");
    add_fundamental_plane(parameters);
    add_shadow_motion(parameters);

    py::class_<OccultationLogic>(m, "OccultationLogic")
        .def_static("compute_parameters", &OccultationLogic::compute_parameters,
                    py::arg("event"), py::arg("t_ca"),
                    py::arg("ephem") =
                        std::shared_ptr<ephemeris::PlanetaryEphemeris>{});
}

}  // namespace

void bind_occultation(py::module_& m) {
    bind_event_directions(m);
    bind_parameters(m);
}

}  // namespace astdyn::python
