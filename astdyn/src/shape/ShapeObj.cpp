#include "astdyn/shape/DamitFiles.hpp"

#include "MeshChecks.hpp"

#include <locale>
#include <sstream>

namespace astdyn::shape {

namespace {

/// "7", "7/1" and "7//3" all name vertex 7 of a Wavefront file.
int face_vertex(const std::string& word) {
    return std::stoi(word.substr(0, word.find('/'))) - 1;
}

Eigen::Vector3d vertex_in(std::istream& fields) {
    Eigen::Vector3d vertex;
    fields >> vertex.x() >> vertex.y() >> vertex.z();
    return vertex;
}

Face face_in(std::istream& fields) {
    Face face{};
    std::string word;
    for (int& vertex : face) {
        fields >> word;
        if (fields) vertex = face_vertex(word);
    }
    return face;
}

void add_record(const std::string& line, Mesh& mesh) {
    std::istringstream fields(line);
    fields.imbue(std::locale::classic());
    std::string kind;
    fields >> kind;
    if (kind == "v") mesh.vertices.push_back(vertex_in(fields));
    if (kind == "f") mesh.faces.push_back(face_in(fields));
    if ((kind == "v" || kind == "f") && fields.fail())
        throw std::invalid_argument("bad record '" + line + "'");
}

}  // namespace

Mesh read_shape_obj(std::istream& input, const std::string& source_name) {
    Mesh mesh;
    std::string line;
    try {
        while (std::getline(input, line)) add_record(line, mesh);
    } catch (const std::logic_error& e) {
        throw malformed(source_name, e.what());
    }
    return checked(std::move(mesh), source_name);
}

}  // namespace astdyn::shape
