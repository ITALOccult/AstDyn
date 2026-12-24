#pragma once
/**
 * @file ShapeBands.hpp
 * @brief Optional phase 9b: shadow bands of the DAMIT shape models.
 *
 * @code
 * const shape::DamitArchive archive("~/.ioccultcalc/damit");
 * const auto shapes = archive.shapes_of("216");
 * const auto bands = shape_bands(event, shapes, physics.diameter_km);
 * for (const auto& path : bands.paths) ...   // one path per model
 * record.shape_report = bands.report;        // JSON "shape"
 * @endcode
 *
 * The models are DAMIT's (https://damit.cuni.cz, CC BY 4.0): whoever shows
 * them cites Durech et al. 2010 and the paper of the model.
 */

#include "astdyn/pipeline/Search.hpp"
#include "astdyn/shape/DamitArchive.hpp"
#include "astdyn/shape/ShapeReport.hpp"

#include <vector>

namespace astdyn::pipeline {

struct ShapeBands {
    shape::ShapeReport report;
    std::vector<ShadowPath> paths;  ///< in the order of report.models
};

/// The band of every model of @p shapes for @p candidate. Models without a
/// size get @p diameter_km as their mean projected diameter.
[[nodiscard]] ShapeBands shape_bands(const Candidate& candidate,
                                     const shape::AsteroidShapes& shapes,
                                     double diameter_km);

}  // namespace astdyn::pipeline
