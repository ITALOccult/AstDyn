#include "astdyn/shape/DamitArchive.hpp"

#include "DamitDownload.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/shape/DamitFiles.hpp"
#include "astdyn/shape/DamitTables.hpp"

#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace astdyn::shape {

namespace {

bool exists(const std::string& path) { return std::filesystem::exists(path); }

/// Reads the file at @p path with @p read.
template <typename Reader>
auto read_file(const std::string& path, Reader read) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open " + path);
    return read(file, path);
}

/// Checks @p text with the reader of its format before it is stored: an
/// error page must not enter the local copy as a model.
template <typename Reader>
void store_checked(const std::string& path, const std::string& text,
                   Reader read) {
    std::istringstream input(text);
    static_cast<void>(read(input, path));
    store_text(path, text);
}

/// Where the page of a model links its original shape.txt.
std::string shape_txt_location(const std::string& page) {
    static const std::regex link("stored_files/open/[0-9]+/shape\\.txt");
    std::smatch match;
    if (!std::regex_search(page, match, link))
        throw std::runtime_error("the page of the model has no shape.txt");
    return match.str();
}

}  // namespace

DamitArchive::DamitArchive(const std::string& directory, std::string url)
    : directory_(io::expand_home(directory)), url_(std::move(url)) {}

std::string DamitArchive::model_directory(const std::string& model_id) const {
    return directory_ + "/models/" + model_id;
}

void DamitArchive::complete_tables() const {
    for (const std::string name :
         {"asteroids", "asteroid_models", "references",
          "asteroid_models_references"}) {
        const std::string path = directory_ + "/tables/" + name + ".csv";
        if (exists(path)) continue;
        const std::string text =
            downloaded_text(url_ + "/exports/table/" + name);
        if (text.find("\"id\"") == std::string::npos)
            throw std::runtime_error("unexpected DAMIT table " + name);
        store_text(path, text);
    }
}

void DamitArchive::complete_model(const std::string& model_id) const {
    const std::string spin_path = model_directory(model_id) + "/spin.txt";
    if (!exists(spin_path))
        store_checked(spin_path,
                      downloaded_text(url_ +
                                      "/generated_files/open/AsteroidModel/" +
                                      model_id + "/spin.txt"),
                      read_spin);
    complete_shape(model_id);
}

/// DAMIT cannot generate shape.obj for some models (error 500, e.g. 16321):
/// their page links the shape.txt it would be made from.
void DamitArchive::complete_shape(const std::string& model_id) const {
    const std::string path = model_directory(model_id) + "/shape";
    if (exists(path + ".obj") || exists(path + ".txt")) return;
    std::string obj_text;
    try {
        obj_text = downloaded_text(url_ +
                                   "/generated_files/open/AsteroidModel/" +
                                   model_id + "/shape.obj");
    } catch (const std::runtime_error&) {
        const std::string page =
            downloaded_text(url_ + "/asteroid_models/view/" + model_id);
        store_checked(path + ".txt",
                      downloaded_text(url_ + "/" + shape_txt_location(page)),
                      read_shape_txt);
        return;
    }
    store_checked(path + ".obj", obj_text, read_shape_obj);
}

ShapeModel DamitArchive::read_model(const std::string& model_id) const {
    complete_model(model_id);
    const std::string directory = model_directory(model_id);
    ShapeModel model;
    model.spin = read_file(directory + "/spin.txt", read_spin);
    model.mesh = exists(directory + "/shape.obj")
                     ? read_file(directory + "/shape.obj", read_shape_obj)
                     : read_file(directory + "/shape.txt", read_shape_txt);
    return model;
}

void DamitArchive::add_listed_shapes(const std::string& asteroid_number,
                                     AsteroidShapes& shapes) const {
    complete_tables();
    const ModelListing listing =
        listed_models(directory_ + "/tables", asteroid_number);
    if (!listing.is_in_damit) shapes.notes.push_back("no model in DAMIT");
    if (listing.is_in_damit && listing.models.empty())
        shapes.notes.push_back(
            "DAMIT has only a tumbling model, without a fixed axis");
    for (const auto& listed : listing.models) try {
            ShapeModel model = read_model(listed.info.id);
            model.info = listed.info;
            model.spin.yorp_rad_day2 = listed.yorp_rad_day2;
            shapes.models.push_back(std::move(model));
        } catch (const std::exception& e) {
            shapes.notes.push_back("model " + listed.info.id +
                                   " not usable: " + e.what());
        }
}

AsteroidShapes DamitArchive::shapes_of(
    const std::string& asteroid_number) const {
    AsteroidShapes shapes;
    try {
        add_listed_shapes(asteroid_number, shapes);
    } catch (const std::exception& e) {
        shapes.notes.push_back(std::string("DAMIT not available: ") +
                               e.what());
    }
    return shapes;
}

}  // namespace astdyn::shape
