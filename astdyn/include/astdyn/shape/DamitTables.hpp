#pragma once
/**
 * @file DamitTables.hpp
 * @brief The DAMIT tables that say which models an asteroid has.
 *
 * They are the CSV exports asteroids, asteroid_models, references and
 * asteroid_models_references of https://damit.cuni.cz/projects/damit/exports
 */

#include "astdyn/shape/ShapeModel.hpp"

#include <string>
#include <vector>

namespace astdyn::shape {

/// A model as listed by the tables, before its files are read.
struct ListedModel {
    ModelInfo info;
    double yorp_rad_day2 = 0.0;
};

/// Models of one asteroid. An asteroid that DAMIT knows without any listed
/// model is a tumbler: it has no fixed axis and cannot be used here.
struct ModelListing {
    bool is_in_damit = false;
    std::vector<ListedModel> models;
};

/// Looks up @p asteroid_number in the tables of @p directory.
/// @throws std::runtime_error when a table is missing or malformed.
[[nodiscard]] ModelListing listed_models(const std::string& directory,
                                         const std::string& asteroid_number);

}  // namespace astdyn::shape
