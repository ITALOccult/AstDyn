/**
 * @file ReferenceFrame.hpp
 * @brief Reference frame definitions and transformations
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Provides transformation matrices between various astronomical reference
 * frames:
 * - J2000.0 (FK5): Mean equator and equinox at J2000.0
 * - ICRS: International Celestial Reference System
 * - Ecliptic: Mean ecliptic and equinox at J2000.0
 * - ITRF: International Terrestrial Reference Frame (Earth-fixed)
 *
 * Reference:
 * - IERS Conventions (2010)
 * - Seidelmann, "Explanatory Supplement to the Astronomical Almanac"
 * - Vallado, "Fundamentals of Astrodynamics and Applications"
 */

#ifndef ASTDYN_COORDINATES_REFERENCEFRAME_HPP
#define ASTDYN_COORDINATES_REFERENCEFRAME_HPP

#include "astdyn/core/Types.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/CartesianState.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/coordinates/ReferenceFrameConstants.hpp"
#include <cmath>
#include <string>

namespace astdyn {
namespace coordinates {

/**
 * @brief Enumeration of supported reference frames
 */
enum class FrameType {
    J2000,     ///< Mean equator and equinox at J2000.0 (FK5)
    ICRS,      ///< International Celestial Reference System
    ECLIPTIC,  ///< Mean ecliptic and equinox at J2000.0
    ITRF,      ///< International Terrestrial Reference Frame (Earth-fixed)
    MOD,       ///< Mean Of Date equator and equinox
    TOD        ///< True Of Date equator and equinox
};

/**
 * @brief Convert frame type to string
 */
inline std::string frame_type_to_string(FrameType type) {
    switch (type) {
        case FrameType::J2000:
            return "J2000";
        case FrameType::ICRS:
            return "ICRS";
        case FrameType::ECLIPTIC:
            return "ECLIPTIC";
        case FrameType::ITRF:
            return "ITRF";
        case FrameType::MOD:
            return "MOD";
        case FrameType::TOD:
            return "TOD";
        default:
            return "UNKNOWN";
    }
}

/**
 * @brief Elementary (passive) rotations about the coordinate axes.
 */
class ElementaryFrameRotations {
public:
    /** @brief Rotation matrix about the X axis (angle in rad). */
    static Matrix3d rotation_x(double angle) {
        double c = std::cos(angle);
        double s = std::sin(angle);

        Matrix3d R;
        R << 1.0, 0.0, 0.0, 0.0, c, s, 0.0, -s, c;
        return R;
    }

    /** @brief Rotation matrix about the Y axis (angle in rad). */
    static Matrix3d rotation_y(double angle) {
        double c = std::cos(angle);
        double s = std::sin(angle);

        Matrix3d R;
        R << c, 0.0, -s, 0.0, 1.0, 0.0, s, 0.0, c;
        return R;
    }

    /** @brief Rotation matrix about the Z axis (angle in rad). */
    static Matrix3d rotation_z(double angle) {
        double c = std::cos(angle);
        double s = std::sin(angle);

        Matrix3d R;
        R << c, s, 0.0, -s, c, 0.0, 0.0, 0.0, 1.0;
        return R;
    }
};

/**
 * @brief Rotations between the inertial frames: ICRS, J2000 (FK5) and the
 *        J2000 ecliptic.
 */
class CelestialFrameRotations : public ElementaryFrameRotations {
public:
    /** @brief Obliquity that defines ECLIPJ2000 [arcsec] (IAU 1976). */
    static constexpr double OBLIQUITY_ECLIPJ2000_ARCSEC =
        frame_constants::OBLIQUITY_ECLIPJ2000_ARCSEC;

    /** @brief ICRS -> J2000 frame bias (IERS Conventions 2010). */
    static Matrix3d icrs_to_j2000_frame_bias() {
        using namespace frame_constants;
        constexpr double xi0_rad =
            FRAME_BIAS_XI0_ARCSEC * constants::ARCSEC_TO_RAD;
        constexpr double eta0_rad =
            FRAME_BIAS_ETA0_ARCSEC * constants::ARCSEC_TO_RAD;
        constexpr double d_alpha0_rad =
            FRAME_BIAS_DALPHA0_ARCSEC * constants::ARCSEC_TO_RAD;
        return rotation_x(-eta0_rad) * rotation_y(xi0_rad) *
               rotation_z(d_alpha0_rad);
    }

    /** @brief J2000 -> ICRS. */
    static Matrix3d j2000_to_icrs() {
        return icrs_to_j2000_frame_bias().transpose();
    }

    /** @brief ICRS -> J2000. */
    static Matrix3d icrs_to_j2000() { return j2000_to_icrs().transpose(); }

    /** @brief IAU 2006 mean obliquity of the ecliptic at t [rad]. */
    static double mean_obliquity(time::EpochTDB t) {
        using namespace frame_constants;
        // T is Julian centuries from J2000.0
        double T = (t.mjd() - constants::MJD2000) / constants::DAYS_PER_CENTURY;
        double eps_arcsec = OBLIQUITY_0_ARCSEC - OBLIQUITY_1_ARCSEC * T -
                            OBLIQUITY_2_ARCSEC * T * T +
                            OBLIQUITY_3_ARCSEC * T * T * T -
                            OBLIQUITY_4_ARCSEC * T * T * T * T -
                            OBLIQUITY_5_ARCSEC * T * T * T * T * T;
        return eps_arcsec * constants::ARCSEC_TO_RAD;
    }

    /**
     * @brief J2000 equator -> ECLIPJ2000. The frame is defined by the IAU
     *        1976 obliquity, so t is not used.
     */
    static Matrix3d j2000_to_ecliptic(
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000)) {
        return rotation_x(constants::OBLIQUITY_ECLIPJ2000);
    }

    /** @brief ECLIPJ2000 -> J2000 equator (t not used). */
    static Matrix3d ecliptic_to_j2000(
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000)) {
        return rotation_x(-constants::OBLIQUITY_ECLIPJ2000);
    }
};

/**
 * @brief Simplified Earth rotation: Earth Rotation Angle, GMST and the
 *        J2000 <-> ITRF rotation about the pole.
 */
class EarthFrameRotation : public CelestialFrameRotations {
public:
    /** @brief Earth Rotation Angle in [0, 2π) (dut1 = UT1 - UTC [s]). */
    static double computeERA(time::EpochUTC t_utc, double dut1 = 0.0) {
        using namespace frame_constants;
        double mjd_ut1 = t_utc.mjd() + dut1 / constants::SECONDS_PER_DAY;
        double era =
            2.0 * constants::PI * (ERA_0 + ERA_1 * (mjd_ut1 - ERA_EPOCH_MJD));
        era = std::fmod(era, 2.0 * constants::PI);
        if (era < 0.0) era += 2.0 * constants::PI;
        return era;
    }

    /** @brief J2000 -> ITRF, rotation by the ERA only. */
    static Matrix3d j2000_to_itrf_simple(time::EpochUTC t_utc) {
        double era = computeERA(t_utc, 0.0);

        // rotation_z e' PASSIVA (+sin sopra la diagonale): applicata a un
        // vettore lo ruota di -angolo. Perche' itrf_to_j2000_simple (=
        // trasposta di questa) porti Greenwich (R,0,0) in (R cos ERA, +R sin
        // ERA, 0), qui serve +era. Con -era la Terra ruotava nel verso
        // sbagliato: errore fino a 2*R_Terra.
        return rotation_z(era);
    }

    /** @brief ITRF -> J2000 (transpose of j2000_to_itrf_simple). */
    static Matrix3d itrf_to_j2000_simple(time::EpochUTC t_utc) {
        return j2000_to_itrf_simple(t_utc).transpose();
    }

    /** @brief Inertial (non-rotating) frame. */
    static bool is_inertial(FrameType frame) {
        return frame != FrameType::ITRF;
    }

    /** @brief Rotating (Earth-fixed) frame. */
    static bool is_rotating(FrameType frame) {
        return frame == FrameType::ITRF;
    }

    /** @brief Greenwich Mean Sidereal Time [rad] (IAU 1982 polynomial). */
    static double gmst(time::EpochUTC t_utc) {
        using namespace frame_constants;
        double mjd_ut1 = t_utc.mjd();
        double T = (mjd_ut1 - constants::MJD2000) / constants::DAYS_PER_CENTURY;
        double gmst0 =
            GMST_0_S + GMST_1_S * T + GMST_2_S * T * T - GMST_3_S * T * T * T;
        gmst0 /= constants::SECONDS_PER_DAY;
        double frac_day = mjd_ut1 - std::floor(mjd_ut1);
        double gmst_days = gmst0 + frac_day * SIDEREAL_PER_SOLAR_DAY;
        return 2.0 * constants::PI * (gmst_days - std::floor(gmst_days));
    }
};

/**
 * @brief Reference frame transformation utilities
 *
 * Static methods for transforming coordinates between different
 * astronomical reference frames, by run-time FrameType or by compile-time
 * frame tags (core::GCRF, core::ECLIPJ2000, core::ITRF).
 */
class ReferenceFrame : public EarthFrameRotation {
public:
    /**
     * @brief Rotation from one frame to another at epoch t; identity for
     *        the same frame and for unsupported pairs (MOD, TOD).
     */
    static Matrix3d get_transformation(
        FrameType from, FrameType to,
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000));

    /**
     * @brief Type-safe rotation matrix: the compiler prevents mixing
     *        frames, e.g. get_rotation<core::ECLIPJ2000, core::GCRF>().
     */
    template <typename FromFrame, typename ToFrame>
    static math::RotationMatrix<FromFrame, ToFrame> get_rotation(
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000));

    /** @brief Position rotated to ToFrame. */
    template <typename FromFrame, typename ToFrame, typename PhysUnit>
    static math::Vector3<ToFrame, PhysUnit> transform_pos(
        const math::Vector3<FromFrame, PhysUnit>& pos,
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000)) {
        auto R = get_rotation<FromFrame, ToFrame>(t);
        return R * pos;
    }

    /**
     * @brief Velocity rotated to ToFrame; the ITRF specializations add the
     *        Coriolis term.
     */
    template <typename FromFrame, typename ToFrame>
    static math::Vector3<ToFrame, physics::Velocity> transform_vel(
        const math::Vector3<FromFrame, physics::Distance>& pos,
        const math::Vector3<FromFrame, physics::Velocity>& vel,
        time::EpochTDB t = time::EpochTDB::from_mjd(constants::MJD2000)) {
        auto R = get_rotation<FromFrame, ToFrame>(t);
        return R * vel;  // Default: pure rotation (inertial-to-inertial)
    }
};

// ============================================================================
// Template specializations for get_rotation
// ============================================================================

// --- Identity (same frame) ---
template <>
inline math::RotationMatrix<core::GCRF, core::GCRF>
ReferenceFrame::get_rotation<core::GCRF, core::GCRF>(time::EpochTDB) {
    return math::RotationMatrix<core::GCRF, core::GCRF>::from_eigen(
        Matrix3d::Identity());
}
template <>
inline math::RotationMatrix<core::ECLIPJ2000, core::ECLIPJ2000>
ReferenceFrame::get_rotation<core::ECLIPJ2000, core::ECLIPJ2000>(
    time::EpochTDB) {
    return math::RotationMatrix<core::ECLIPJ2000, core::ECLIPJ2000>::from_eigen(
        Matrix3d::Identity());
}
template <>
inline math::RotationMatrix<core::ITRF, core::ITRF>
ReferenceFrame::get_rotation<core::ITRF, core::ITRF>(time::EpochTDB) {
    return math::RotationMatrix<core::ITRF, core::ITRF>::from_eigen(
        Matrix3d::Identity());
}

// --- ECLIPJ2000 ↔ GCRF ---
template <>
inline math::RotationMatrix<core::ECLIPJ2000, core::GCRF>
ReferenceFrame::get_rotation<core::ECLIPJ2000, core::GCRF>(time::EpochTDB) {
    // ECLIPJ2000 is the Mean Ecliptic of J2000.0. It MUST NOT depend on the
    // current epoch t. ECLIPJ2000 is the ICRF rotated about x by the IAU 1976
    // obliquity, with NO frame bias: that is how JPL, SPICE and AstDyS define
    // the plane their elements refer to. Horizons gives x identical to the bit
    // in both frames (3830 Trelleborg, JD 2461500.5); inserting the FK5->ICRS
    // bias here moved its heliocentric position by 47 km and the shadow path by
    // up to 50 km.
    return math::RotationMatrix<core::ECLIPJ2000, core::GCRF>::from_eigen(
        ecliptic_to_j2000());
}
template <>
inline math::RotationMatrix<core::GCRF, core::ECLIPJ2000>
ReferenceFrame::get_rotation<core::GCRF, core::ECLIPJ2000>(time::EpochTDB) {
    // No frame bias: see get_rotation<ECLIPJ2000, GCRF>.
    return math::RotationMatrix<core::GCRF, core::ECLIPJ2000>::from_eigen(
        j2000_to_ecliptic());
}

// --- GCRF ↔ ITRF ---
template <>
inline math::RotationMatrix<core::GCRF, core::ITRF>
ReferenceFrame::get_rotation<core::GCRF, core::ITRF>(time::EpochTDB t) {
    return math::RotationMatrix<core::GCRF, core::ITRF>::from_eigen(
        j2000_to_itrf_simple(time::EpochUTC::from_mjd(t.mjd())) *
        icrs_to_j2000());
}
template <>
inline math::RotationMatrix<core::ITRF, core::GCRF>
ReferenceFrame::get_rotation<core::ITRF, core::GCRF>(time::EpochTDB t) {
    return math::RotationMatrix<core::ITRF, core::GCRF>::from_eigen(
        j2000_to_icrs() *
        itrf_to_j2000_simple(time::EpochUTC::from_mjd(t.mjd())));
}

// --- ECLIPJ2000 ↔ ITRF (chained via GCRF) ---
template <>
inline math::RotationMatrix<core::ECLIPJ2000, core::ITRF>
ReferenceFrame::get_rotation<core::ECLIPJ2000, core::ITRF>(time::EpochTDB t) {
    return math::RotationMatrix<core::ECLIPJ2000, core::ITRF>::from_eigen(
        j2000_to_itrf_simple(time::EpochUTC::from_mjd(t.mjd())) *
        ecliptic_to_j2000(t));
}
template <>
inline math::RotationMatrix<core::ITRF, core::ECLIPJ2000>
ReferenceFrame::get_rotation<core::ITRF, core::ECLIPJ2000>(time::EpochTDB t) {
    return math::RotationMatrix<core::ITRF, core::ECLIPJ2000>::from_eigen(
        j2000_to_ecliptic(t) *
        itrf_to_j2000_simple(time::EpochUTC::from_mjd(t.mjd())));
}

// ============================================================================
// Velocity specializations for ITRF (adds Coriolis term)
// ============================================================================

template <>
inline math::Vector3<core::ITRF, physics::Velocity>
ReferenceFrame::transform_vel<core::GCRF, core::ITRF>(
    const math::Vector3<core::GCRF, physics::Distance>& pos,
    const math::Vector3<core::GCRF, physics::Velocity>& vel, time::EpochTDB t) {
    auto R = get_rotation<core::GCRF, core::ITRF>(t);
    auto vel_rotated = R * vel;
    auto pos_rotated = R * pos;

    // ω_earth cross r (in ITRF)
    constexpr double omega_earth = frame_constants::EARTH_ROTATION_RAD_S;
    // ω = (0, 0, ω_earth) cross pos_rotated
    double wx = -omega_earth * pos_rotated.y_si();
    double wy = omega_earth * pos_rotated.x_si();

    return vel_rotated -
           math::Vector3<core::ITRF, physics::Velocity>::from_si(wx, wy, 0.0);
}

template <>
inline math::Vector3<core::GCRF, physics::Velocity>
ReferenceFrame::transform_vel<core::ITRF, core::GCRF>(
    const math::Vector3<core::ITRF, physics::Distance>& pos,
    const math::Vector3<core::ITRF, physics::Velocity>& vel, time::EpochTDB t) {
    auto R = get_rotation<core::ITRF, core::GCRF>(t);
    auto vel_rotated = R * vel;
    auto pos_rotated = R * pos;

    // ω_earth cross r (in GCRF)
    constexpr double omega_earth = frame_constants::EARTH_ROTATION_RAD_S;
    double wx = -omega_earth * pos_rotated.y_si();
    double wy = omega_earth * pos_rotated.x_si();

    return vel_rotated +
           math::Vector3<core::GCRF, physics::Velocity>::from_si(wx, wy, 0.0);
}

}  // namespace coordinates
}  // namespace astdyn

#endif  // ASTDYN_COORDINATES_REFERENCEFRAME_HPP
