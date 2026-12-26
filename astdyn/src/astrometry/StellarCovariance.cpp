#include "astdyn/astrometry/StellarCovariance.hpp"
#include <stdexcept>
#include <string>
#include <array>
#include <utility>

namespace astdyn::astrometry {
namespace {

using Matrix5d =
    Eigen::Matrix<double, ASTROMETRIC_PARAMETERS, ASTROMETRIC_PARAMETERS>;
using Vector5d = Eigen::Matrix<double, ASTROMETRIC_PARAMETERS, 1>;
using StarJacobian = Eigen::Matrix<double, 2, ASTROMETRIC_PARAMETERS>;

/// One Gaia correlation coefficient and the entry of the matrix it fills.
struct Correlation {
    int row;
    int column;
    const std::optional<double>& rho;
    const char* name;
};

/// Check and apply one correlation coefficient.
void set_corr(Matrix5d& C, const Vector5d& sig, const Correlation& entry) {
    if (!entry.rho) return;
    const double rho = *entry.rho;
    if (rho < -1.0 || rho > 1.0) {
        throw std::invalid_argument(std::string("StellarCovariance: ") +
                                    entry.name + " = " + std::to_string(rho) +
                                    " outside [-1, 1]");
    }
    const int i = entry.row;
    const int j = entry.column;
    C(i, j) = C(j, i) = rho * sig(i) * sig(j);
}

/// The ten correlations in the Gaia archive order.
std::array<Correlation, GAIA_CORRELATIONS> correlations(
    const GaiaCorrelations& corr) {
    return {
        {{IDX_RA, IDX_DEC, corr.ra_dec, "ra_dec_corr"},
         {IDX_RA, IDX_PARALLAX, corr.ra_parallax, "ra_parallax_corr"},
         {IDX_RA, IDX_PMRA, corr.ra_pmra, "ra_pmra_corr"},
         {IDX_RA, IDX_PMDEC, corr.ra_pmdec, "ra_pmdec_corr"},
         {IDX_DEC, IDX_PARALLAX, corr.dec_parallax, "dec_parallax_corr"},
         {IDX_DEC, IDX_PMRA, corr.dec_pmra, "dec_pmra_corr"},
         {IDX_DEC, IDX_PMDEC, corr.dec_pmdec, "dec_pmdec_corr"},
         {IDX_PARALLAX, IDX_PMRA, corr.parallax_pmra, "parallax_pmra_corr"},
         {IDX_PARALLAX, IDX_PMDEC, corr.parallax_pmdec, "parallax_pmdec_corr"},
         {IDX_PMRA, IDX_PMDEC, corr.pmra_pmdec, "pmra_pmdec_corr"}}};
}

}  // namespace

Matrix5d build_c5(const Vector5d& errors, const GaiaCorrelations& corr) {
    if ((errors.array() < 0.0).any()) {
        throw std::invalid_argument(
            "StellarCovariance: sigmas must be non-negative");
    }
    Matrix5d C = Matrix5d::Zero();
    C.diagonal() = errors.array().square();
    for (const Correlation& entry : correlations(corr))
        set_corr(C, errors, entry);
    return C;
}

StarJacobian jacobian_star(double dt_years, const ParallaxFactors& pf) {
    StarJacobian J = StarJacobian::Zero();
    J(0, IDX_RA) = 1.0;
    J(0, IDX_PARALLAX) = pf.p_alpha;
    J(0, IDX_PMRA) = dt_years;
    J(1, IDX_DEC) = 1.0;
    J(1, IDX_PARALLAX) = pf.p_delta;
    J(1, IDX_PMDEC) = dt_years;
    return J;
}

Eigen::Matrix2d stellar_covariance(const Matrix5d& c5, double dt_years,
                                   const ParallaxFactors& pf,
                                   CovarianceUnit unit) {
    const auto J = jacobian_star(dt_years, pf);
    Eigen::Matrix2d C = J * c5 * J.transpose();  // mas^2
    if (unit == CovarianceUnit::RAD2) C *= kMasToRad * kMasToRad;  // rad^2
    return (C + C.transpose()) / 2.0;            // symmetrise against round-off
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
Eigen::Matrix2d stellar_covariance(const Matrix5d& c5, double dt_years,
                                   const ParallaxFactors& pf, bool to_rad) {
    return stellar_covariance(
        c5, dt_years, pf, to_rad ? CovarianceUnit::RAD2 : CovarianceUnit::MAS2);
}

}  // namespace astdyn::astrometry
