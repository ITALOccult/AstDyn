#include "astdyn/shape/DamitFiles.hpp"

#include "MeshChecks.hpp"
#include "ShapeConstants.hpp"

#include <algorithm>
#include <locale>

namespace astdyn::shape {

namespace {

/// The numbers up to the first word that is not one.
std::vector<double> numbers_in(std::istream& input) {
    input.imbue(std::locale::classic());
    std::vector<double> numbers;
    double number = 0.0;
    while (input >> number) numbers.push_back(number);
    return numbers;
}

/// Counts of shape.txt; 0 vertices when they are not there.
struct MeshCounts {
    std::size_t vertices = 0;
    std::size_t faces = 0;

    [[nodiscard]] std::size_t face_start() const {
        return 2 + VERTICES_PER_FACE * vertices;
    }
};

MeshCounts counts_in(const std::vector<double>& numbers) {
    const bool has_counts =
        numbers.size() > 2 && numbers[0] > 0.0 && numbers[1] > 0.0 &&
        std::max(numbers[0], numbers[1]) < static_cast<double>(numbers.size());
    if (!has_counts) return {};
    return {static_cast<std::size_t>(numbers[0]),
            static_cast<std::size_t>(numbers[1])};
}

/// Numbers written for each face; 0 when they do not fit the counts.
std::size_t fields_per_face(const std::vector<double>& numbers,
                            const MeshCounts& counts) {
    for (const std::size_t fields : {VERTICES_PER_FACE, COUNTED_FACE_FIELDS})
        if (counts.vertices > 0 &&
            numbers.size() == counts.face_start() + fields * counts.faces)
            return fields;
    return 0;
}

std::vector<Eigen::Vector3d> vertices_in(const std::vector<double>& numbers,
                                         std::size_t count) {
    std::vector<Eigen::Vector3d> vertices;
    for (std::size_t i = 0; i < count; ++i)
        vertices.emplace_back(
            Eigen::Vector3d::Map(&numbers[2 + VERTICES_PER_FACE * i]));
    return vertices;
}

/// The face whose vertex numbers, from 1, start at @p first.
Face face_at(const std::vector<double>& numbers, std::size_t first) {
    Face face{};
    for (std::size_t k = 0; k < face.size(); ++k)
        face[k] = static_cast<int>(numbers[first + k]) - 1;
    return face;
}

}  // namespace

Mesh read_shape_txt(std::istream& input, const std::string& source_name) {
    const std::vector<double> numbers = numbers_in(input);
    const MeshCounts counts = counts_in(numbers);
    const std::size_t fields = fields_per_face(numbers, counts);
    if (fields == 0) throw malformed(source_name, "truncated or not a mesh");
    Mesh mesh{vertices_in(numbers, counts.vertices), {}};
    const std::size_t first_vertex =
        counts.face_start() + fields - VERTICES_PER_FACE;
    for (std::size_t i = 0; i < counts.faces; ++i)
        mesh.faces.push_back(face_at(numbers, first_vertex + fields * i));
    return checked(std::move(mesh), source_name);
}

}  // namespace astdyn::shape
