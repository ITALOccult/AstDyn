#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonModules.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/star/StarAnalysisReport.hpp"
#include "astdyn/star/StarRecords.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

using namespace star;
using Ephemeris = std::shared_ptr<ephemeris::PlanetaryEphemeris>;

/// The report as Python dicts and lists, through the json module.
py::object analysed(const std::vector<StarRecord>& records,
                    const StarAnalysisOptions& options,
                    const AnalysisEpoch& epoch, const Ephemeris& ephem) {
    const EphemerisStarDataProvider provider(ephem);
    std::vector<StarAnalysis> analyses;
    for (const auto& record : records)
        analyses.push_back(analyze(record, options, epoch, provider));
    return py::module_::import("json").attr("loads")(
        report_json({analyses, options}));
}

using OptionsClass = py::class_<StarAnalysisOptions>;

/// The models, read and written by name as in the configuration file.
void bind_option_names(OptionsClass& options) {
    options
        .def_property(
            "light_deflection",
            [](const StarAnalysisOptions& o) {
                return name_of(o.light_deflection);
            },
            [](StarAnalysisOptions& o, const std::string& name) {
                o.light_deflection = light_deflection_model_named(name);
            })
        .def_property(
            "diameter_source",
            [](const StarAnalysisOptions& o) {
                return name_of(o.diameter_source);
            },
            [](StarAnalysisOptions& o, const std::string& name) {
                o.diameter_source = diameter_source_named(name);
            });
}

void bind_options(py::module_& m) {
    OptionsClass options(m, "StarAnalysisOptions");
    options.def(py::init<>())
        .def_readwrite("rotation_correction",
                       &StarAnalysisOptions::rotation_correction)
        .def_readwrite("gaia_error_inflation",
                       &StarAnalysisOptions::gaia_error_inflation)
        .def_readwrite("inflate_unreliable",
                       &StarAnalysisOptions::inflate_unreliable)
        .def_readwrite("catalog_comparison",
                       &StarAnalysisOptions::catalog_comparison);
    bind_option_names(options);
}

void bind_epoch(py::module_& m) {
    py::class_<AnalysisEpoch>(m, "AnalysisEpoch")
        .def(py::init<time::EpochTDB, double>(), py::arg("t"),
             py::arg("asteroid_distance_au") = 0.0)
        .def_readwrite("t", &AnalysisEpoch::t)
        .def_readwrite("asteroid_distance_au",
                       &AnalysisEpoch::asteroid_distance_au);
}

void bind_csv_analysis(py::module_& m) {
    m.def(
        "analyze_star_csv",
        [](const std::string& path, const StarAnalysisOptions& options,
           const AnalysisEpoch& epoch, const Ephemeris& ephem) {
            return analysed(star_records_from_csv(path), options, epoch,
                            ephem);
        },
        py::arg("path"), py::arg("options"), py::arg("epoch"),
        py::arg("ephemeris") = Ephemeris{},
        "star::analyze of every star of a gaia_source CSV, as dicts");
}

}  // namespace

void bind_star(py::module_& m) {
    bind_options(m);
    bind_epoch(m);
    bind_csv_analysis(m);
    m.def(
        "analyze_star",
        [](std::int64_t source_id, const StarAnalysisOptions& options,
           const AnalysisEpoch& epoch, const Ephemeris& ephem) {
            return analysed({star_record_from_gaia(source_id)}, options,
                            epoch, ephem);
        },
        py::arg("source_id"), py::arg("options"), py::arg("epoch"),
        py::arg("ephemeris") = Ephemeris{},
        "star::analyze of a Gaia DR3 source (archive, or local catalogue "
        "off line), as dicts");
}

}  // namespace astdyn::python
