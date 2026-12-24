#pragma once
/**
 * @file ShapeModel.hpp
 * @brief Shape and spin of an asteroid, as distributed by DAMIT.
 *
 * DAMIT, the Database of Asteroid Models from Inversion Techniques:
 * https://damit.cuni.cz, CC BY 4.0, Durech et al. 2010, A&A 513, A46.
 */

#include <Eigen/Dense>

#include <array>
#include <string>
#include <vector>

namespace astdyn::shape {

/// Vertex indices of one triangle, from 0.
using Face = std::array<int, 3>;

/// Closed triangular mesh in the body frame: km when the model is
/// calibrated, arbitrary units (unit volume) otherwise.
struct Mesh {
    std::vector<Eigen::Vector3d> vertices;
    std::vector<Face> faces;
};

/**
 * @brief Rotation about a fixed axis.
 *
 * r_ecl = Rz(lambda) Ry(90 deg - beta) Rz(phase(t)) r_body, with
 * phase(t) = phase_deg + 360 (t - t0) / P + yorp (t - t0)^2 / 2; ecliptic
 * J2000, t corrected for the light time.
 */
struct SpinState {
    double pole_longitude_deg = 0.0;
    double pole_latitude_deg = 0.0;
    double period_h = 0.0;
    double reference_jd = 0.0;
    double phase_deg = 0.0;  ///< rotation angle at reference_jd
    double yorp_rad_day2 = 0.0;
};

/// Size of a model scaled to km: that of the sphere of the same volume.
struct CalibratedSize {
    double diameter_km = 0.0;  ///< 0: the model is not calibrated
    double sigma_km = 0.0;     ///< 0: not given
};

/// What DAMIT says of a model besides its geometry.
struct ModelInfo {
    std::string id;
    bool is_calibrated = false;
    CalibratedSize size;
    /// One unit of the last digit DAMIT gives for the period [h].
    double period_unit_h = 0.0;
    std::string version;  ///< date, YYYY-MM-DD; empty when not given
    std::string quality;  ///< DAMIT quality flag; empty when not given
    std::vector<std::string> references;
};

struct ShapeModel {
    ModelInfo info;
    SpinState spin;
    Mesh mesh;
};

}  // namespace astdyn::shape
