#include "astdyn/astrometry/OccultationLogic.hpp"

#include <stdexcept>

namespace astdyn::astrometry {

LightDeflectionModel light_deflection_model_named(const std::string& name) {
    if (name == "none") return LightDeflectionModel::none;
    if (name == "star") return LightDeflectionModel::star;
    if (name == "differential") return LightDeflectionModel::differential;
    throw std::invalid_argument(
        "occultation.light_deflection: '" + name +
        "' is not one of none, star, differential");
}

}  // namespace astdyn::astrometry
