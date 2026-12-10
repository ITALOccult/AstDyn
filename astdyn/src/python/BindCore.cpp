#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonModules.hpp"
#include "astdyn/AstDyn.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/time/epoch.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

using GcrfState = physics::CartesianStateTyped<core::GCRF>;

void bind_epochs(py::module_& m) {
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
}

void bind_angles(py::module_& m) {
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
}

void bind_cartesian_state(py::module_& m) {
    py::class_<GcrfState>(m, "CartesianStateGCRF")
        .def_property_readonly("epoch",
                               [](const GcrfState& self) { return self.epoch; })
        .def_property_readonly(
            "position",
            [](const GcrfState& self) { return self.position.to_eigen_si(); })
        .def_property_readonly(
            "velocity",
            [](const GcrfState& self) { return self.velocity.to_eigen_si(); })
        .def("norm_au", [](const GcrfState& self) {
            return self.position.norm().to_au();
        });
}

void bind_celestial_bodies(py::module_& m) {
    using ephemeris::CelestialBody;
    py::enum_<CelestialBody>(m, "CelestialBody")
        .value("SUN", CelestialBody::SUN)
        .value("MERCURY", CelestialBody::MERCURY)
        .value("VENUS", CelestialBody::VENUS)
        .value("EARTH", CelestialBody::EARTH)
        .value("MARS", CelestialBody::MARS)
        .value("JUPITER", CelestialBody::JUPITER)
        .value("SATURN", CelestialBody::SATURN)
        .value("URANUS", CelestialBody::URANUS)
        .value("NEPTUNE", CelestialBody::NEPTUNE)
        .value("MOON", CelestialBody::MOON)
        .export_values();
}

void bind_planetary_ephemeris(py::module_& m) {
    using ephemeris::PlanetaryEphemeris;
    py::class_<PlanetaryEphemeris, std::shared_ptr<PlanetaryEphemeris>>(
        m, "PlanetaryEphemeris")
        .def(py::init<>())
        .def("get_position",
             [](PlanetaryEphemeris& self, ephemeris::CelestialBody body,
                time::EpochTDB t) {
                 return self.getPosition(body, t).to_eigen_si();
             })
        .def_static("set_provider", &PlanetaryEphemeris::setGlobalProvider);
}

void bind_ephemeris_providers(py::module_& m) {
    py::class_<ephemeris::EphemerisProvider,
               std::shared_ptr<ephemeris::EphemerisProvider>>(
        m, "EphemerisProvider");

    py::class_<ephemeris::DE441Provider, ephemeris::EphemerisProvider,
               std::shared_ptr<ephemeris::DE441Provider>>(m, "DE441Provider")
        .def(py::init<const std::string&>());
}

}  // namespace

void bind_core(py::module_& m) {
    bind_epochs(m);
    bind_angles(m);
    bind_cartesian_state(m);
    bind_celestial_bodies(m);
    bind_planetary_ephemeris(m);
    bind_ephemeris_providers(m);
}

}  // namespace astdyn::python
