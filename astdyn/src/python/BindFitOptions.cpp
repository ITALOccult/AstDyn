/**
 * @file BindFitOptions.cpp
 * @brief Python bindings of the choices of the orbit fit (FitOptions).
 */
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PythonModules.hpp"
#include "astdyn/FitProfile.hpp"
#include "astdyn/pipeline/FitOptions.hpp"

namespace py = pybind11;

namespace astdyn::python {
namespace {

namespace od = orbit_determination;
using NightModel = observations::NightWeightingModel;

void bind_fit_enums(py::module_& m) {
    py::enum_<FitProfile>(m, "FitProfile")
        .value("ITALOCCULT", FitProfile::ITALOCCULT)
        .value("LEGACY", FitProfile::LEGACY);
    py::enum_<GaiaFprSource>(m, "GaiaFprSource")
        .value("OFF", GaiaFprSource::OFF)
        .value("COMPANION", GaiaFprSource::COMPANION)
        .value("ARCHIVE", GaiaFprSource::ARCHIVE);
    py::enum_<CatalogDebiasing>(m, "CatalogDebiasing")
        .value("FCCT14", CatalogDebiasing::FCCT14)
        .value("EGGL2020", CatalogDebiasing::EGGL2020)
        .value("NONE", CatalogDebiasing::NONE);
}

void bind_weight_enums(py::module_& m) {
    py::enum_<NightModel>(m, "NightWeightingModel")
        .value("VERES_ON_INPUT", NightModel::VERES_ON_INPUT)
        .value("JPL", NightModel::JPL)
        .value("ASTDYS", NightModel::ASTDYS)
        .value("CORRELATED", NightModel::CORRELATED);
    py::enum_<od::GroupWeightingMode>(m, "GroupWeightingMode")
        .value("OFF", od::GroupWeightingMode::OFF)
        .value("K", od::GroupWeightingMode::K)
        .value("K_BLOCK", od::GroupWeightingMode::K_BLOCK)
        .value("K_BLOCK_BIAS", od::GroupWeightingMode::K_BLOCK_BIAS);
}

void bind_fit_option_parts(py::module_& m) {
    using namespace pipeline;
    py::class_<GaiaFprOptions>(m, "GaiaFprOptions")
        .def(py::init<>())
        .def_readwrite("source", &GaiaFprOptions::source)
        .def_readwrite("cache_dir", &GaiaFprOptions::cache_dir)
        .def_readwrite("has_light_deflection",
                       &GaiaFprOptions::has_light_deflection)
        .def_readwrite("has_photocentre", &GaiaFprOptions::has_photocentre);
    py::class_<WeightOptions>(m, "WeightOptions")
        .def(py::init<>())
        .def_readwrite("night_weighting", &WeightOptions::night_weighting)
        .def_readwrite("has_station_floor", &WeightOptions::has_station_floor)
        .def_readwrite("group_weighting", &WeightOptions::group_weighting)
        .def_readwrite("station_weight_min",
                       &WeightOptions::station_weight_min);
}

void bind_fit_option_choices(py::module_& m) {
    using namespace pipeline;
    py::class_<DebiasingOptions>(m, "DebiasingOptions")
        .def(py::init<>())
        .def_readwrite("catalog", &DebiasingOptions::catalog)
        .def_readwrite("eggl2020_table", &DebiasingOptions::eggl2020_table);
    py::class_<CovarianceOptions>(m, "CovarianceOptions")
        .def(py::init<>())
        .def_readwrite("is_jackknife", &CovarianceOptions::is_jackknife)
        .def_readwrite("jackknife_min_groups",
                       &CovarianceOptions::jackknife_min_groups)
        .def_readwrite("is_cluster", &CovarianceOptions::is_cluster);
    py::class_<RejectionOptions>(m, "RejectionOptions")
        .def(py::init<>())
        .def_readwrite("is_carpino", &RejectionOptions::is_carpino)
        .def_readwrite("keeps_gaia_fpr", &RejectionOptions::keeps_gaia_fpr);
}

}  // namespace

void bind_fit_options(py::module_& m) {
    using pipeline::FitOptions;
    bind_fit_enums(m);
    bind_weight_enums(m);
    bind_fit_option_parts(m);
    bind_fit_option_choices(m);
    py::class_<FitOptions>(m, "FitOptions")
        .def(py::init<>())
        .def_static("of", &FitOptions::of)
        .def_readwrite("profile", &FitOptions::profile)
        .def_readwrite("gaia_fpr", &FitOptions::gaia_fpr)
        .def_readwrite("weights", &FitOptions::weights)
        .def_readwrite("debiasing", &FitOptions::debiasing)
        .def_readwrite("covariance", &FitOptions::covariance)
        .def_readwrite("rejection", &FitOptions::rejection)
        .def_readwrite("is_rkf78", &FitOptions::is_rkf78);
}

}  // namespace astdyn::python
