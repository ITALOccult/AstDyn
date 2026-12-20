/**
 * @file StarAnalysisReport.hpp
 * @brief star::analyze results as JSON, XML and plain text.
 */

#ifndef ASTDYN_STAR_STAR_ANALYSIS_REPORT_HPP
#define ASTDYN_STAR_STAR_ANALYSIS_REPORT_HPP

#include "astdyn/star/StarAnalysis.hpp"

#include <string>
#include <vector>

namespace astdyn::star {

/// The analyses and the options they were made with.
struct AnalysisReport {
    const std::vector<StarAnalysis>& analyses;
    const StarAnalysisOptions& options;
};

/// {"options": {...}, "stars": [...]}: every field of StarAnalysis, angles
/// in degrees, offsets in mas, covariances as row-major arrays.
[[nodiscard]] std::string report_json(const AnalysisReport& report);

/// <StarAnalyses> with one <StarAnalysis> element per star, the same
/// content as the JSON.
[[nodiscard]] std::string report_xml(const AnalysisReport& report);

/// A few lines per star for the terminal.
[[nodiscard]] std::string report_text(const AnalysisReport& report);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_ANALYSIS_REPORT_HPP
