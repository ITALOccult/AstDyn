/**
 * @file CovarianceIO.hpp
 * @brief Reading orbit covariance matrices, in particular AstDyS .eq1 files.
 */
#ifndef ASTDYN_IO_COVARIANCE_IO_HPP
#define ASTDYN_IO_COVARIANCE_IO_HPP

#include <Eigen/Dense>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::io {

/// Elements, covariance and magnitude of an .eq1 file.
struct AstDysElementsAndMagnitude {
    /// a [AU], h, k, p, q [-], lambda [deg] -- ECLM J2000.
    Eigen::Matrix<double, 6, 1> elements = Eigen::Matrix<double, 6, 1>::Zero();
    /// Covariance in the same units as @c elements.
    Eigen::Matrix<double, 6, 6> covariance =
        Eigen::Matrix<double, 6, 6>::Zero();
    /// MJD, TDT (i.e. TT).
    double epoch_mjd_tt = 0.0;
    /// Absolute magnitude and slope, when the MAG record is present.
    double h_mag = 0.0, g_slope = 0.15;
    /// True when the file has a MAG record (h_mag and g_slope come from it).
    bool has_magnitude = false;
};

/**
 * @brief An AstDyS orbit: equinoctial elements, their covariance, and the
 * epoch.
 *
 * Units are as published by AstDyS, NOT as AstDyn's EquinoctialElements wants
 * them: a is in AU and lambda in degrees, so both the elements and the
 * covariance must be rescaled before use. See to_si().
 */
struct AstDysOrbit : AstDysElementsAndMagnitude {
    /// Non-gravitational model of OrbFit (LSP record): 0 none, 1 area to
    /// mass ratio [m^2/t] and Yarkovsky A2 [1e-10 au/day^2] (NGR record).
    int nongrav_model = 0;
    /// The NGR values, in OrbFit's units.
    std::vector<double> nongrav_values;
    /// Which NGR values were fitted (1-based, LSP record).
    std::vector<int> nongrav_solved;
    /// With fitted NGR values: the covariance of the elements and of them,
    /// in the units above; @c covariance is its 6x6 corner.
    Eigen::MatrixXd extended_covariance;

    /// A2 [au/day^2] of model 1, absent for the other models.
    [[nodiscard]] std::optional<double> yarkovsky_a2_au_d2() const;
};

/**
 * @brief Utility for reading orbital covariance matrices.
 */
class CovarianceIO {
public:
    /// AU in km, for rescaling a and its covariance.
    static constexpr double kAuKm = 149597870.700;
    static constexpr double kDegToRad = 0.017453292519943295;

    /**
     * @brief Read an AstDyS .eq1 file: elements, covariance and epoch.
     *
     * The COV records hold the 21 independent entries of the symmetric 6x6 as
     * the UPPER triangle, read row by row:
     *
     *     C00 C01 C02 C03 C04 C05 C11 C12 C13 C14 C15 C22 ... C55
     *
     * This matters: reading them as a LOWER triangle instead scrambles four of
     * the six variances and yields a matrix that is not even positive definite.
     * The (commented) RMS record in the file is the oracle -- the square roots
     * of the diagonal must reproduce it, and check_covariance() enforces that.
     *
     * The COV records are optional: .eq1 files generated from the allnum.db
     * database carry the elements only. The covariance then stays Zero and
     * the caller makes a purely geometric prediction (no ellipse).
     */
    static AstDysOrbit read_eq1(const std::string& path);

    /**
     * @brief Rescale an AstDyS orbit to AstDyn's units: a in km, lambda in rad.
     *
     * The covariance transforms as C' = D C D with D = diag(AU_km, 1,1,1,1,
     * deg2rad).
     */
    static void to_si(AstDysOrbit& orb);

    /**
     * @brief Reject a matrix that cannot be a covariance.
     *
     * A covariance is symmetric and positive definite by construction. Checking
     * it costs nothing and catches exactly the failure mode that a wrong
     * triangle ordering produces, which is otherwise completely silent: both
     * matrices are 6x6 and every subsequent multiplication succeeds.
     */
    static void check_covariance(const Eigen::Matrix<double, 6, 6>& C);

    /**
     * @brief Read a bare 6x6 covariance: CSV (36 values) or 21 upper-triangle
     * values, optionally behind a COV or COR tag.
     */
    static Eigen::Matrix<double, 6, 6> read_file(const std::string& path);
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_COVARIANCE_IO_HPP
