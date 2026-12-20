#pragma once
/// StarAnalysis as nlohmann::json (internal to the report writers).

#include "astdyn/star/StarAnalysis.hpp"

#include <nlohmann/json.hpp>

namespace astdyn::star::report {

using json = nlohmann::json;

/// The switches of the analysis.
[[nodiscard]] json options_json(const StarAnalysisOptions& options);

/// One star (see StarAnalysisReport.hpp for the layout).
[[nodiscard]] json analysis_json(const StarAnalysis& analysis);

}  // namespace astdyn::star::report
