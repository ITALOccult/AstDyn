#ifndef ASTDYN_MATH_FRAME_ALGEBRA_HPP
#define ASTDYN_MATH_FRAME_ALGEBRA_HPP

#include <Eigen/Core>
#include <cmath>

namespace astdyn::math {

/// Three components in the SI unit of the physical quantity they describe.
class SiComponents {
public:
    // Extraction methods
    [[nodiscard]] constexpr double x_si() const noexcept { return x_; }
    [[nodiscard]] constexpr double y_si() const noexcept { return y_; }
    [[nodiscard]] constexpr double z_si() const noexcept { return z_; }

    // Interop with existing Eigen APIs (must acknowledge it returns raw SI
    // values)
    [[nodiscard]] Eigen::Vector3d to_eigen_si() const noexcept {
        return {x_, y_, z_};
    }

    // Magnitudes
    [[nodiscard]] constexpr double squared_norm_si() const noexcept {
        return x_ * x_ + y_ * y_ + z_ * z_;
    }

protected:
    constexpr SiComponents() noexcept = default;
    explicit constexpr SiComponents(double x, double y, double z) noexcept
        : x_(x), y_(y), z_(z) {}
    double x_ = 0.0;
    double y_ = 0.0;
    double z_ = 0.0;
};

// ============================================================================
// Strongly-Typed Frame Vector
// ============================================================================
template <typename Frame, typename PhysUnit>
class Vector3 : public SiComponents {
public:
    // Constructors
    constexpr Vector3() noexcept = default;

    // Factory method (expecting standard SI parameters of PhysUnit)
    [[nodiscard]] static constexpr Vector3 from_si(double x, double y,
                                                   double z) noexcept {
        return Vector3(x, y, z);
    }

    [[nodiscard]] PhysUnit norm() const noexcept {
        return PhysUnit::from_si(std::sqrt(squared_norm_si()));
    }

    constexpr Vector3& operator+=(const Vector3& o) noexcept {
        x_ += o.x_;
        y_ += o.y_;
        z_ += o.z_;
        return *this;
    }
    constexpr Vector3& operator-=(const Vector3& o) noexcept {
        x_ -= o.x_;
        y_ -= o.y_;
        z_ -= o.z_;
        return *this;
    }

private:
    explicit constexpr Vector3(double x, double y, double z) noexcept
        : SiComponents(x, y, z) {}
};

// Arithmetic is defined only between vectors of the SAME Frame and SAME Unit:
// a mixed-frame sum or difference finds no operator and does not compile.
template <typename Frame, typename PhysUnit>
[[nodiscard]] constexpr Vector3<Frame, PhysUnit> operator+(
    const Vector3<Frame, PhysUnit>& a,
    const Vector3<Frame, PhysUnit>& b) noexcept {
    return Vector3<Frame, PhysUnit>::from_si(
        a.x_si() + b.x_si(), a.y_si() + b.y_si(), a.z_si() + b.z_si());
}
template <typename Frame, typename PhysUnit>
[[nodiscard]] constexpr Vector3<Frame, PhysUnit> operator-(
    const Vector3<Frame, PhysUnit>& a,
    const Vector3<Frame, PhysUnit>& b) noexcept {
    return Vector3<Frame, PhysUnit>::from_si(
        a.x_si() - b.x_si(), a.y_si() - b.y_si(), a.z_si() - b.z_si());
}
template <typename Frame, typename PhysUnit>
[[nodiscard]] constexpr Vector3<Frame, PhysUnit> operator*(
    const Vector3<Frame, PhysUnit>& v, double scalar) noexcept {
    return Vector3<Frame, PhysUnit>::from_si(
        v.x_si() * scalar, v.y_si() * scalar, v.z_si() * scalar);
}
template <typename Frame, typename PhysUnit>
[[nodiscard]] constexpr Vector3<Frame, PhysUnit> operator/(
    const Vector3<Frame, PhysUnit>& v, double scalar) noexcept {
    return Vector3<Frame, PhysUnit>::from_si(
        v.x_si() / scalar, v.y_si() / scalar, v.z_si() / scalar);
}

// ============================================================================
// Strongly-Typed Rotation Matrix
// ============================================================================
template <typename FromFrame, typename ToFrame>
class RotationMatrix {
public:
    // Factory
    [[nodiscard]] static RotationMatrix from_eigen(
        Eigen::Matrix3d mat) noexcept {
        return RotationMatrix(mat);
    }

    // Rotation Multiplication:
    // Rotates a FromFrame vector, yielding a ToFrame vector with the SAME Unit.
    // The compiler ENFORCES that v is in FromFrame.
    template <typename PhysUnit>
    [[nodiscard]] Vector3<ToFrame, PhysUnit> operator*(
        const Vector3<FromFrame, PhysUnit>& v) const noexcept {
        const Eigen::Vector3d res = mat_ * v.to_eigen_si();
        return Vector3<ToFrame, PhysUnit>::from_si(res.x(), res.y(), res.z());
    }

    // Adjoint / Inverse: swaps FromFrame and ToFrame
    [[nodiscard]] RotationMatrix<ToFrame, FromFrame> inverse() const noexcept {
        return RotationMatrix<ToFrame, FromFrame>::from_eigen(mat_.transpose());
    }

    // Composition:
    // RotationMatrix<B,C> * RotationMatrix<A,B> -> RotationMatrix<A,C>
    template <typename IntermediateFrame>
    [[nodiscard]] RotationMatrix<IntermediateFrame, ToFrame> operator*(
        const RotationMatrix<IntermediateFrame, FromFrame>& other)
        const noexcept {
        return RotationMatrix<IntermediateFrame, ToFrame>::from_eigen(
            mat_ * other.to_eigen());
    }

    // Extraction
    [[nodiscard]] const Eigen::Matrix3d& to_eigen() const noexcept {
        return mat_;
    }

private:
    explicit RotationMatrix(Eigen::Matrix3d mat) noexcept : mat_(mat) {}
    Eigen::Matrix3d mat_;
};

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_FRAME_ALGEBRA_HPP
