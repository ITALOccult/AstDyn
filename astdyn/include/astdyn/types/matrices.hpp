#ifndef ASTDYN_TYPES_MATRICES_HPP
#define ASTDYN_TYPES_MATRICES_HPP

#include <array>
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/math/frame_algebra.hpp"

namespace astdyn::types {

/**
 * @brief Strong-typed 3x3 Matrix for orbital transformations.
 * Implicitly assumes consistent units.
 *
 * CTFYH adherence: Immutable, minimalist.
 */
struct Matrix3x3 {
    using Elements = std::array<double, MATRIX3_ELEMENTS>;
    const Elements elements;

    explicit constexpr Matrix3x3(const Elements& el) noexcept : elements(el) {}

    /** @brief Matrix-Vector multiplication. */
    template <typename Frame, typename Unit>
    [[nodiscard]] constexpr math::Vector3<Frame, Unit> multiply(
        const math::Vector3<Frame, Unit>& vec) const noexcept {
        const double vx = vec.x_si();
        const double vy = vec.y_si();
        const double vz = vec.z_si();
        return math::Vector3<Frame, Unit>::from_si(row_times(0, vx, vy, vz),
                                                   row_times(1, vx, vy, vz),
                                                   row_times(2, vx, vy, vz));
    }

    /** @brief Matrix-Matrix multiplication. */
    [[nodiscard]] constexpr Matrix3x3 multiply(
        const Matrix3x3& other) const noexcept {
        Elements product{};
        for (int row = 0; row < SPACE_DIMENSIONS; ++row)
            for (int col = 0; col < SPACE_DIMENSIONS; ++col)
                product[row * SPACE_DIMENSIONS + col] =
                    row_times(row, other.elements[col],
                              other.elements[SPACE_DIMENSIONS + col],
                              other.elements[2 * SPACE_DIMENSIONS + col]);
        return Matrix3x3(product);
    }

private:
    /// Row @p row of the matrix times the column vector (a, b, c).
    [[nodiscard]] constexpr double row_times(int row, double a, double b,
                                             double c) const noexcept {
        const int first = row * SPACE_DIMENSIONS;
        return elements[first] * a + elements[first + 1] * b +
               elements[first + 2] * c;
    }
};

}  // namespace astdyn::types

#endif  // ASTDYN_TYPES_MATRICES_HPP
