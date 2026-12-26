#ifndef ASTDYN_TYPES_VECTORS_HPP
#define ASTDYN_TYPES_VECTORS_HPP

#include "astdyn/types/VectorConstants.hpp"
#include <Eigen/Dense>
#include <cmath>

namespace astdyn::types {

/** @brief Components of a vector and their norm. */
template <typename Frame, typename Unit>
struct FramedComponents {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr FramedComponents() noexcept = default;
    explicit constexpr FramedComponents(const double v1, const double v2,
                                        const double v3) noexcept
        : x(v1), y(v2), z(v3) {}

    /** @brief Construct from Eigen vector. */
    explicit FramedComponents(const Eigen::Vector3d& v) noexcept
        : x(v.x()), y(v.y()), z(v.z()) {}

    /** @brief Convert to Eigen vector. */
    [[nodiscard]] Eigen::Vector3d to_eigen() const noexcept {
        return Eigen::Vector3d(x, y, z);
    }

    /** @brief Dot product. */
    [[nodiscard]] constexpr double dot(
        const FramedComponents& other) const noexcept {
        return (x * other.x) + (y * other.y) + (z * other.z);
    }

    /** @brief Vector norm (magnitude). */
    [[nodiscard]] double norm() const noexcept {
        return std::sqrt(x * x + y * y + z * z);
    }

    /** @brief Squared norm. */
    [[nodiscard]] constexpr double squaredNorm() const noexcept {
        return x * x + y * y + z * z;
    }
};

/**
 * @brief Strong-typed 3D Vector with Reference Frame and Physical Unit tagging.
 * @tparam Frame Reference frame tag (e.g., core::GCRF, core::ITRF).
 * @tparam Unit Physical unit tag (e.g., core::Meter).
 */
template <typename Frame, typename Unit>
struct Vector3 : public FramedComponents<Frame, Unit> {
    using FramedComponents<Frame, Unit>::FramedComponents;

public:
    using FramedComponents<Frame, Unit>::x;
    using FramedComponents<Frame, Unit>::y;
    using FramedComponents<Frame, Unit>::z;
    using FramedComponents<Frame, Unit>::norm;

    /** @brief Cross product. */
    [[nodiscard]] constexpr Vector3 cross(const Vector3& other) const noexcept {
        return Vector3((y * other.z) - (z * other.y),
                       (z * other.x) - (x * other.z),
                       (x * other.y) - (y * other.x));
    }

    /** @brief Normalized vector (unit vector). */
    [[nodiscard]] Vector3 normalized() const noexcept {
        double n = norm();
        if (n < MIN_NORMALIZABLE_NORM) return Vector3(0, 0, 0);
        return Vector3(x / n, y / n, z / n);
    }

    /** @brief In-place addition. */
    constexpr Vector3& operator+=(const Vector3& other) noexcept {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    /** @brief In-place subtraction. */
    constexpr Vector3& operator-=(const Vector3& other) noexcept {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    /** @brief In-place addition from Eigen vector (component-wise). */
    Vector3& operator+=(const Eigen::Vector3d& other) noexcept {
        x += other.x();
        y += other.y();
        z += other.z();
        return *this;
    }
};

/** @brief Subtraction. */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator-(
    const Vector3<Frame, Unit>& a, const Vector3<Frame, Unit>& b) noexcept {
    return Vector3<Frame, Unit>(a.x - b.x, a.y - b.y, a.z - b.z);
}

/** @brief Addition. */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator+(
    const Vector3<Frame, Unit>& a, const Vector3<Frame, Unit>& b) noexcept {
    return Vector3<Frame, Unit>(a.x + b.x, a.y + b.y, a.z + b.z);
}

/** @brief Negation. */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator-(
    const Vector3<Frame, Unit>& v) noexcept {
    return Vector3<Frame, Unit>(-v.x, -v.y, -v.z);
}

/** @brief Scalar multiplication. */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator*(
    const Vector3<Frame, Unit>& v, double scalar) noexcept {
    return Vector3<Frame, Unit>(v.x * scalar, v.y * scalar, v.z * scalar);
}

/** @brief Scalar multiplication (scalar * vector). */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator*(
    double scalar, const Vector3<Frame, Unit>& v) noexcept {
    return v * scalar;
}

/** @brief Scalar division. */
template <typename Frame, typename Unit>
[[nodiscard]] constexpr Vector3<Frame, Unit> operator/(
    const Vector3<Frame, Unit>& v, double scalar) noexcept {
    return Vector3<Frame, Unit>(v.x / scalar, v.y / scalar, v.z / scalar);
}

}  // namespace astdyn::types

#endif  // ASTDYN_TYPES_VECTORS_HPP
