#pragma once
/**
 * @file DamitArchive.hpp
 * @brief Local copy of the DAMIT models, completed on request.
 *
 * Only the tables and the models of the asteroids asked for are downloaded,
 * one request at a time with a pause. Off line (io::set_offline_mode) the
 * local copy is all there is. Delete a file to have it downloaded again.
 *
 *   <directory>/tables/<table>.csv
 *   <directory>/models/<id>/spin.txt, shape.obj or shape.txt
 */

#include "astdyn/shape/ShapeModel.hpp"

#include <string>
#include <vector>

namespace astdyn::shape {

inline constexpr const char* DAMIT_URL =
    "https://damit.cuni.cz/projects/damit";
inline constexpr const char* DAMIT_LICENSE = "CC BY 4.0";
inline constexpr const char* DAMIT_CITATION =
    "Durech, J., Sidorin, V., Kaasalainen, M. 2010, A&A 513, A46";

/// What is known of the shape of an asteroid: the usable models, and why
/// others, or all of them, are not usable.
struct AsteroidShapes {
    std::vector<ShapeModel> models;
    std::vector<std::string> notes;
};

/** @brief Local copy of the archive, completed from the network. */
class DamitFiles {
public:
    /// @p directory: the local copy, "~" allowed. @p url: the DAMIT site, or
    /// a file:// copy of it.
    explicit DamitFiles(const std::string& directory,
                        std::string url = DAMIT_URL);

protected:
    void complete_tables() const;
    void complete_model(const std::string& model_id) const;
    void complete_shape(const std::string& model_id) const;
    [[nodiscard]] std::string model_directory(
        const std::string& model_id) const;

    std::string directory_;
    std::string url_;
};

class DamitArchive : public DamitFiles {
public:
    using DamitFiles::DamitFiles;

    /// Every model of @p asteroid_number, none chosen. Never throws for a
    /// missing or malformed model: it says so in the notes.
    [[nodiscard]] AsteroidShapes shapes_of(
        const std::string& asteroid_number) const;

private:
    [[nodiscard]] ShapeModel read_model(const std::string& model_id) const;
    void add_listed_shapes(const std::string& asteroid_number,
                           AsteroidShapes& shapes) const;
};

}  // namespace astdyn::shape
