#include <pybind11/pybind11.h>

#include "PythonModules.hpp"
#include "astdyn/AstDyn.hpp"

PYBIND11_MODULE(pyastdyn, m) {
    m.doc() = "Python bindings for AstDyn - High-precision Asteroid Dynamics";
    astdyn::python::bind_core(m);
    astdyn::python::bind_fit_options(m);
    astdyn::python::bind_orbit_determination(m);
    astdyn::python::bind_propagation(m);
    astdyn::python::bind_occultation(m);
    astdyn::python::bind_star(m);
    m.attr("VERSION") = astdyn::Version::string;
}
