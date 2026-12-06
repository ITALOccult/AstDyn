/**
 * @file test_reference_frames.cpp
 * @brief Unit tests for reference frame transformations
 */

#include <gtest/gtest.h>
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/coordinates/CartesianState.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/time/TimeScale.hpp"

using namespace astdyn;
using namespace astdyn::coordinates;
using namespace astdyn::constants;

// ========== Rotation Matrix Tests ==========

TEST(ReferenceFrameTest, RotationMatrices) {
    // Test that rotation matrices are orthogonal
    double angle = PI / 4.0; // 45 degrees
    
    Matrix3d Rx = ReferenceFrame::rotation_x(angle);
    Matrix3d Ry = ReferenceFrame::rotation_y(angle);
    Matrix3d Rz = ReferenceFrame::rotation_z(angle);
    

    
    // Check orthogonality: R * R^T = I
    EXPECT_TRUE((Rx * Rx.transpose()).isApprox(Matrix3d::Identity(), 1e-10));
    EXPECT_TRUE((Ry * Ry.transpose()).isApprox(Matrix3d::Identity(), 1e-10));
    EXPECT_TRUE((Rz * Rz.transpose()).isApprox(Matrix3d::Identity(), 1e-10));
    
    // Check determinant = 1
    EXPECT_NEAR(Rx.determinant(), 1.0, 1e-10);
    EXPECT_NEAR(Ry.determinant(), 1.0, 1e-10);
    EXPECT_NEAR(Rz.determinant(), 1.0, 1e-10);
}

TEST(ReferenceFrameTest, RotationXAxis) {
    // Rotation about X-axis should not change X-component
    Vector3d vec(1.0, 2.0, 3.0);
    double angle = PI / 3.0;
    
    Matrix3d R = ReferenceFrame::rotation_x(angle);
    Vector3d rotated = R * vec;
    
    EXPECT_NEAR(rotated.x(), vec.x(), 1e-10);
}

TEST(ReferenceFrameTest, RotationYAxis) {
    // Rotation about Y-axis should not change Y-component
    Vector3d vec(1.0, 2.0, 3.0);
    double angle = PI / 3.0;
    
    Matrix3d R = ReferenceFrame::rotation_y(angle);
    Vector3d rotated = R * vec;
    
    EXPECT_NEAR(rotated.y(), vec.y(), 1e-10);
}

TEST(ReferenceFrameTest, RotationZAxis) {
    // Rotation about Z-axis should not change Z-component
    Vector3d vec(1.0, 2.0, 3.0);
    double angle = PI / 3.0;
    
    Matrix3d R = ReferenceFrame::rotation_z(angle);
    Vector3d rotated = R * vec;
    
    EXPECT_NEAR(rotated.z(), vec.z(), 1e-10);
}

// ========== Frame Bias Tests (J2000 ↔ ICRS) ==========

TEST(ReferenceFrameTest, J2000ToICRS) {
    Matrix3d bias = ReferenceFrame::j2000_to_icrs();
    
    // Frame bias should be very close to identity (offset ~0.02 arcsec)
    EXPECT_TRUE(bias.isApprox(Matrix3d::Identity(), 1e-5));
    
    // Should be orthogonal
    EXPECT_TRUE((bias * bias.transpose()).isApprox(Matrix3d::Identity(), 1e-10));
}

TEST(ReferenceFrameTest, FrameBiasDirectionMatchesErfa) {
    // ERFA eraBp06(2451545, 0) rb: GCRS (ICRS) -> mean J2000, pyerfa 2.0.1.5.
    const double rb[9] = {0.9999999999999941, -7.078368960971559e-08, 8.056213977613186e-08,
                          7.078368694637678e-08, 0.9999999999999969, 3.305943738009795e-08,
                          -8.056214211620057e-08, -3.305943169468331e-08, 0.9999999999999962};
    Matrix3d icrs_to_j2000_erfa;
    for (int i = 0; i < 9; ++i) icrs_to_j2000_erfa(i / 3, i % 3) = rb[i];
    const Matrix3d residual = ReferenceFrame::icrs_to_j2000() * icrs_to_j2000_erfa.transpose();
    const Eigen::Vector3d rotation(residual(2, 1) - residual(1, 2), residual(0, 2) - residual(2, 0), residual(1, 0) - residual(0, 1));
    constexpr double RAD_TO_MAS = 206264806.247;
    // Before 2026-12-06 j2000_to_icrs() returned this matrix itself: 46 mas off.
    EXPECT_LT(0.5 * rotation.norm() * RAD_TO_MAS, 0.001);
}

TEST(ReferenceFrameTest, ICRSToJ2000Inverse) {
    Matrix3d j2000_to_icrs = ReferenceFrame::j2000_to_icrs();
    Matrix3d icrs_to_j2000 = ReferenceFrame::icrs_to_j2000();
    
    // Should be inverses
    EXPECT_TRUE((j2000_to_icrs * icrs_to_j2000).isApprox(Matrix3d::Identity(), 1e-10));
}

TEST(ReferenceFrameTest, J2000ICRSRoundTrip) {
    Vector3d pos_j2000(7000.0, 0.0, 0.0);

    // J2000 → ICRS → J2000 via rotation matrices
    Matrix3d R_fwd = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ICRS);
    Matrix3d R_inv = ReferenceFrame::get_transformation(FrameType::ICRS, FrameType::J2000);
    Vector3d pos_icrs  = R_fwd * pos_j2000;
    Vector3d pos_final = R_inv * pos_icrs;

    EXPECT_TRUE(pos_final.isApprox(pos_j2000, 1e-6));
}

// ========== Ecliptic Transformations ==========

TEST(ReferenceFrameTest, J2000ToEcliptic) {
    Matrix3d R = ReferenceFrame::j2000_to_ecliptic();

    // Il frame ECLIPJ2000 e' definito dall'obliquita' IAU 1976, 84381.448
    // arcsec, NON dalla migliore stima moderna (IAU 2006, 84381.406). Non e'
    // una questione di accuratezza: gli elementi orbitali di AstDyS, NEODyS e
    // JPL sono riferiti a un piano eclittico costruito con quell'angolo.
    //
    // Il valore e' scritto qui esplicitamente, non ricavato dalla funzione in
    // prova: un test che chiede al codice quale numero usi non verifica nulla.
    constexpr double EPS_FRAME_RAD = 84381.448 / 3600.0 * constants::DEG_TO_RAD;
    Matrix3d expected = ReferenceFrame::rotation_x(EPS_FRAME_RAD);

    EXPECT_TRUE(R.isApprox(expected, 1e-12));

    // E resta distinta dalla serie IAU 2006, che descrive l'obliquita' MEDIA
    // ALLA DATA ed e' un'altra grandezza.
    EXPECT_NE(constants::OBLIQUITY_ECLIPJ2000, constants::OBLIQUITY_J2000);
}

TEST(ReferenceFrameTest, EclipticToJ2000Inverse) {
    Matrix3d to_ecliptic = ReferenceFrame::j2000_to_ecliptic();
    Matrix3d from_ecliptic = ReferenceFrame::ecliptic_to_j2000();
    
    // Should be inverses
    EXPECT_TRUE((to_ecliptic * from_ecliptic).isApprox(Matrix3d::Identity(), 1e-10));
}

TEST(ReferenceFrameTest, EclipticCoordinates) {
    // Point on equator in J2000 should have non-zero Z in ecliptic
    Vector3d pos_j2000(AU, 0.0, 0.0);

    Matrix3d R = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ECLIPTIC);
    Vector3d pos_ecliptic = R * pos_j2000;

    // X-component should be unchanged (rotation about X)
    EXPECT_NEAR(pos_ecliptic.x(), pos_j2000.x(), 1e-6);

    // Should preserve magnitude
    EXPECT_NEAR(pos_ecliptic.norm(), pos_j2000.norm(), 1e-6);
}

TEST(ReferenceFrameTest, EclipticRoundTrip) {
    Vector3d pos_j2000(1.5e8, 5.0e7, 2.0e7); // Arbitrary position

    Matrix3d R_fwd = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ECLIPTIC);
    Matrix3d R_inv = ReferenceFrame::get_transformation(FrameType::ECLIPTIC, FrameType::J2000);
    Vector3d pos_ecliptic = R_fwd * pos_j2000;
    Vector3d pos_final    = R_inv * pos_ecliptic;

    EXPECT_TRUE(pos_final.isApprox(pos_j2000, 1e-3));
}

// ========== ITRF Transformations ==========

TEST(ReferenceFrameTest, J2000ToITRFSimple) {
    // At J2000.0 epoch
    
    Matrix3d R = ReferenceFrame::j2000_to_itrf_simple(time::EpochUTC::from_mjd(MJD2000));
    
    // Should be orthogonal
    EXPECT_TRUE((R * R.transpose()).isApprox(Matrix3d::Identity(), 1e-10));
    
    // Determinant should be 1
    EXPECT_NEAR(R.determinant(), 1.0, 1e-10);
}

TEST(ReferenceFrameTest, ITRFToJ2000Inverse) {
    time::EpochUTC mjd_instant = time::EpochUTC::from_mjd(MJD2000 + 1.0); // One day after J2000
    
    Matrix3d to_itrf = ReferenceFrame::j2000_to_itrf_simple(mjd_instant);
    Matrix3d from_itrf = ReferenceFrame::itrf_to_j2000_simple(mjd_instant);
    
    // Should be inverses
    EXPECT_TRUE((to_itrf * from_itrf).isApprox(Matrix3d::Identity(), 1e-10));
}

TEST(ReferenceFrameTest, ITRFRotation) {
    // Position at different times should show Earth rotation
    Vector3d pos_j2000(7000.0, 0.0, 0.0);

    time::EpochTDB mjd1_instant = time::EpochTDB::from_mjd(MJD2000);
    time::EpochTDB mjd2_instant = time::EpochTDB::from_mjd(MJD2000 + 0.25); // 6 hours later

    Matrix3d R1 = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ITRF, mjd1_instant);
    Matrix3d R2 = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ITRF, mjd2_instant);
    Vector3d pos_itrf1 = R1 * pos_j2000;
    Vector3d pos_itrf2 = R2 * pos_j2000;

    // Positions should be different (Earth has rotated)
    EXPECT_GT((pos_itrf2 - pos_itrf1).norm(), 1000.0);

    // But magnitude should be preserved
    EXPECT_NEAR(pos_itrf1.norm(), pos_j2000.norm(), 1e-6);
    EXPECT_NEAR(pos_itrf2.norm(), pos_j2000.norm(), 1e-6);
}

// ========== Generic Transformation Tests ==========

TEST(ReferenceFrameTest, IdentityTransformation) {
    // Same frame should return identity
    Matrix3d R = ReferenceFrame::get_transformation(
        FrameType::J2000, FrameType::J2000);
    
    EXPECT_TRUE(R.isApprox(Matrix3d::Identity(), 1e-10));
}

TEST(ReferenceFrameTest, ChainedTransformation) {
    // ICRS → ECLIPTIC should equal ICRS → J2000 → ECLIPTIC
    Vector3d pos_icrs(AU, 0.0, 0.0);

    // Direct transformation
    Matrix3d R_direct = ReferenceFrame::get_transformation(FrameType::ICRS, FrameType::ECLIPTIC);
    Vector3d pos_ecliptic1 = R_direct * pos_icrs;

    // Chained through J2000
    Matrix3d R_to_j2000   = ReferenceFrame::get_transformation(FrameType::ICRS, FrameType::J2000);
    Matrix3d R_to_ecl     = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ECLIPTIC);
    Vector3d pos_j2000    = R_to_j2000 * pos_icrs;
    Vector3d pos_ecliptic2 = R_to_ecl * pos_j2000;

    EXPECT_TRUE(pos_ecliptic1.isApprox(pos_ecliptic2, 1e-3));
}

// ========== State Transformation Tests ==========

// Helper: apply a rotation matrix to both position and velocity of a CartesianState.
// For rotating frames (ITRF) the Coriolis term is not included here;
// use the typed ReferenceFrame::transform_vel<F,T>() API for that.
static CartesianState apply_rotation(const CartesianState& s, const Matrix3d& R) {
    return CartesianState(R * s.position(), R * s.velocity(), s.mu());
}

TEST(ReferenceFrameTest, StateTransformationPosition) {
    // Create a state in J2000
    Vector3d pos(7000.0, 0.0, 0.0);
    Vector3d vel(0.0, 7.5, 0.0);
    CartesianState state_j2000(pos, vel, GM_EARTH);

    // Transform to ICRS via rotation matrix
    Matrix3d R = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ICRS);
    CartesianState state_icrs = apply_rotation(state_j2000, R);

    // Position should change slightly (frame bias ~0.02 arcsec)
    EXPECT_TRUE(state_icrs.position().isApprox(pos, 1e-2));

    // Magnitude should be preserved
    EXPECT_NEAR(state_icrs.radius(), state_j2000.radius(), 1e-6);
}

TEST(ReferenceFrameTest, StateTransformationVelocity) {
    Vector3d pos(7000.0, 0.0, 0.0);
    Vector3d vel(0.0, 7.5, 0.0);
    CartesianState state_j2000(pos, vel, GM_EARTH);

    // Transform to Ecliptic via rotation matrix
    Matrix3d R = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ECLIPTIC);
    CartesianState state_ecliptic = apply_rotation(state_j2000, R);

    // Speed should be preserved (pure rotation, no Coriolis)
    EXPECT_NEAR(state_ecliptic.speed(), state_j2000.speed(), 1e-6);
}

TEST(ReferenceFrameTest, StateTransformationRoundTrip) {
    Vector3d pos(7000.0, 3000.0, 1000.0);
    Vector3d vel(2.0, 5.0, -3.0);
    CartesianState state_orig(pos, vel, GM_EARTH);

    // J2000 → ECLIPTIC → J2000
    Matrix3d R_fwd = ReferenceFrame::get_transformation(FrameType::J2000, FrameType::ECLIPTIC);
    Matrix3d R_inv = ReferenceFrame::get_transformation(FrameType::ECLIPTIC, FrameType::J2000);
    CartesianState state_ecliptic = apply_rotation(state_orig, R_fwd);
    CartesianState state_final    = apply_rotation(state_ecliptic, R_inv);

    EXPECT_TRUE(state_final.position().isApprox(pos, 1e-3));
    EXPECT_TRUE(state_final.velocity().isApprox(vel, 1e-3));
}

TEST(ReferenceFrameTest, ITRFVelocityTransformation) {
    // Test that ITRF velocity differs from inertial (rotation effect).
    // Use the typed API which correctly handles the Coriolis term.
    using namespace astdyn::core;
    using namespace astdyn::physics;
    using namespace astdyn::math;

    time::EpochTDB t = time::EpochTDB::from_mjd(MJD2000);

    // Construct typed state in GCRF (≈J2000)
    auto pos_gcrf = Vector3<GCRF, Distance>::from_si(7000.0e3, 0.0, 0.0); // 7000 km in meters
    auto vel_gcrf = Vector3<GCRF, Velocity>::from_si(0.0, 7500.0, 0.0);   // 7.5 km/s in m/s

    // Transform velocity to ITRF (includes Coriolis)
    auto vel_itrf = ReferenceFrame::transform_vel<GCRF, ITRF>(pos_gcrf, vel_gcrf, t);

    // Speed in ITRF should differ from GCRF speed due to Earth rotation
    double speed_gcrf = vel_gcrf.norm().to_ms();
    double speed_itrf = vel_itrf.norm().to_ms();
    EXPECT_NE(speed_gcrf, speed_itrf);
}

// ========== Utility Function Tests ==========

TEST(ReferenceFrameTest, IsInertial) {
    EXPECT_TRUE(ReferenceFrame::is_inertial(FrameType::J2000));
    EXPECT_TRUE(ReferenceFrame::is_inertial(FrameType::ICRS));
    EXPECT_TRUE(ReferenceFrame::is_inertial(FrameType::ECLIPTIC));
    EXPECT_FALSE(ReferenceFrame::is_inertial(FrameType::ITRF));
}

TEST(ReferenceFrameTest, IsRotating) {
    EXPECT_FALSE(ReferenceFrame::is_rotating(FrameType::J2000));
    EXPECT_FALSE(ReferenceFrame::is_rotating(FrameType::ICRS));
    EXPECT_FALSE(ReferenceFrame::is_rotating(FrameType::ECLIPTIC));
    EXPECT_TRUE(ReferenceFrame::is_rotating(FrameType::ITRF));
}

TEST(ReferenceFrameTest, GMSTCalculation) {
    // GMST at J2000.0 should be approximately 6h 41m 50.5s = 100.4606° = 1.753368 rad
    double gmst0 = ReferenceFrame::gmst(time::EpochUTC::from_mjd(MJD2000));
    
    // Check it's in valid range [0, 2π)
    EXPECT_GE(gmst0, 0.0);
    EXPECT_LT(gmst0, 2.0 * PI);
    
    // GMST should increase with time
    double gmst_later = ReferenceFrame::gmst(time::EpochUTC::from_mjd(MJD2000 + 1.0));
    EXPECT_NE(gmst0, gmst_later);
}

TEST(ReferenceFrameTest, FrameTypeToString) {
    EXPECT_EQ(frame_type_to_string(FrameType::J2000), "J2000");
    EXPECT_EQ(frame_type_to_string(FrameType::ICRS), "ICRS");
    EXPECT_EQ(frame_type_to_string(FrameType::ECLIPTIC), "ECLIPTIC");
    EXPECT_EQ(frame_type_to_string(FrameType::ITRF), "ITRF");
}


// JPL Horizons, (3830) Trelleborg heliocentric at JD 2461500.5 TDB, same vector
// requested in REF_PLANE=FRAME (ICRF) and REF_PLANE=ECLIPTIC. x is identical to
// the bit: the JPL ecliptic is the ICRF rotated about x, with no frame bias.
// With the FK5->ICRS bias inserted this vector came out 47 km off.
TEST(ReferenceFrameTest, GcrfToEclipJ2000MatchesJplWithoutFrameBias) {
    const double au_m = AU * 1000.0;
    const auto icrf = math::Vector3<core::GCRF, physics::Distance>::from_si(
        -2.346263627969152 * au_m, -1.619451541115787 * au_m, -1.050121180687752 * au_m);
    const Eigen::Vector3d jpl_ecliptic_au(-2.346263627969152, -1.903531956001864, -0.3192865180853305);

    const Eigen::Vector3d ours_au =
        ReferenceFrame::transform_pos<core::GCRF, core::ECLIPJ2000>(icrf).to_eigen_si() / au_m;
    EXPECT_LT((ours_au - jpl_ecliptic_au).norm() * au_m, 1.0);   // metres
}

// (316) Goberta, 2026-07-13: the same JPL orbit gave x,y on J2000 axes
// (-0.2195179, 0.8946834) Earth radii; Occult4, on the equator of date,
// (-0.2216140, 0.8941676). The chords came 1 s early with the former.
// The rotation varies by microradians across the star's 20" of aberration,
// so the catalogue direction serves.
TEST(ReferenceFrameTest, BesselianElementsRotatedToEquatorOfDateLikeOccult4) {
    const auto tt = time::to_tt(time::EpochUTC::from_mjd(61234.0 + 22.8413480 / 24.0));
    const Eigen::Matrix2d m = coordinates::fundamental_plane_j2000_to_date(
        tt, 19.98415721 * 15.0 * DEG_TO_RAD, -20.1632248 * DEG_TO_RAD);
    const Eigen::Vector2d of_date = m * Eigen::Vector2d(-0.2195179, 0.8946834);
    EXPECT_NEAR(of_date.x(), -0.2216140, 1.0e-4);   // 0.6 km
    EXPECT_NEAR(of_date.y(), 0.8941676, 1.0e-4);
}
