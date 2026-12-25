#include "GoodingSolver.hpp"

#include <algorithm>
#include <cmath>

#include "GoodingIODConstants.hpp"
#include "UniversalKepler.hpp"
#include "astdyn/math/LambertSolver.hpp"

namespace astdyn::orbit_determination::gooding_iod {

namespace {

constexpr double METERS_PER_AU_PER_DAY =
    METERS_PER_AU / constants::SECONDS_PER_DAY;

double wrapped_ra_difference(double ra_pred, double ra_obs) {
    double f_ra = ra_pred - ra_obs;
    while (f_ra > constants::PI) f_ra -= 2.0 * constants::PI;
    while (f_ra < -constants::PI) f_ra += 2.0 * constants::PI;
    return f_ra;
}

double clamped_range(double rho_au) {
    return std::max(MIN_RANGE_AU, std::min(rho_au, MAX_RANGE_AU));
}

static iod::ObserverPosition position_from_au(const Eigen::Vector3d& r_au) {
    return iod::ObserverPosition::from_si(
        physics::Distance::from_au(r_au.x()).to_m(),
        physics::Distance::from_au(r_au.y()).to_m(),
        physics::Distance::from_au(r_au.z()).to_m());
}

}  // namespace

GoodingRays::GoodingRays(const GoodingGeometry& geometry,
                         const GoodingIOD::Settings& settings)
    : geometry_(geometry),
      settings_(settings),
      observer2_au_(geometry.observers[1].to_eigen_si() / METERS_PER_AU),
      ra2_obs_(std::atan2(geometry.los[1].y(), geometry.los[1].x())),
      dec2_obs_(std::asin(std::max(-1.0, std::min(1.0, geometry.los[1].z())))) {
}

iod::ObserverPosition GoodingRays::object_position(int index,
                                                   double rho_au) const {
    const auto rho = physics::Distance::from_au(rho_au);
    const Eigen::Vector3d& L = geometry_.los[index];
    return geometry_.observers[index] +
           iod::ObserverPosition::from_si(
               L.x() * rho.to_m(), L.y() * rho.to_m(), L.z() * rho.to_m());
}

// Lambert arc from the first to the last position, propagated to t2.
std::optional<Eigen::Vector3d> GoodingSolver::predicted_middle_au(
    RangePair rho) const {
    const auto r1v_full = object_position(0, rho.rho1_au);
    const auto r3v_full = object_position(2, rho.rho3_au);
    auto v1_res = math::LambertSolver::solve(r1v_full, r3v_full, geometry_.dt13,
                                             settings_.mu);
    const KeplerStart start{r1v_full.to_eigen_si() / METERS_PER_AU,
                            v1_res.to_eigen_si() / METERS_PER_AU_PER_DAY};
    return kepler_position(start, geometry_.dt12_days,
                           settings_.mu.to_au3_d2());
}

// (RA cos Dec, Dec) residuals of the middle observation [rad].
std::optional<Eigen::Vector2d> GoodingSolver::residual(RangePair rho) const {
    const auto r2p_au = predicted_middle_au(rho);
    if (!r2p_au) return std::nullopt;
    Eigen::Vector3d topo = *r2p_au - observer2_au_;
    double rho2 = topo.norm();
    if (rho2 < MIN_TOPOCENTRIC_RANGE_AU) return std::nullopt;
    double ra_pred = std::atan2(topo.y(), topo.x());
    double dec_pred = std::asin(std::max(-1.0, std::min(1.0, topo.z() / rho2)));
    double f_ra = wrapped_ra_difference(ra_pred, ra2_obs_);
    f_ra *= std::cos(dec2_obs_);
    return Eigen::Vector2d(f_ra, dec_pred - dec2_obs_);
}

std::optional<Eigen::Matrix2d> GoodingSolver::jacobian_at(
    RangePair rho, const Eigen::Vector2d& f) const {
    const auto f1 = residual({rho.rho1_au + PERTURBATION_AU, rho.rho3_au});
    if (!f1) return std::nullopt;
    const auto f3 = residual({rho.rho1_au, rho.rho3_au + PERTURBATION_AU});
    if (!f3) return std::nullopt;
    Eigen::Matrix2d jacobian;
    jacobian(0, 0) = ((*f1)[0] - f[0]) / PERTURBATION_AU;
    jacobian(1, 0) = ((*f1)[1] - f[1]) / PERTURBATION_AU;
    jacobian(0, 1) = ((*f3)[0] - f[0]) / PERTURBATION_AU;
    jacobian(1, 1) = ((*f3)[1] - f[1]) / PERTURBATION_AU;
    if (std::abs(jacobian.determinant()) < MIN_JACOBIAN_DETERMINANT)
        return std::nullopt;
    return jacobian;
}

// Newton step, shortened to half the larger range and clamped.
std::optional<RangePair> GoodingSolver::newton_step(
    RangePair rho, const Eigen::Vector2d& residuals) const {
    const auto jacobian = jacobian_at(rho, residuals);
    if (!jacobian) return std::nullopt;
    Eigen::Vector2d step = -(jacobian->colPivHouseholderQr().solve(residuals));
    double max_allowed = MAX_STEP_FRACTION * std::max(rho.rho1_au, rho.rho3_au);
    double step_magnitude = step.norm();
    double scale =
        (step_magnitude > max_allowed) ? (max_allowed / step_magnitude) : 1.0;
    return RangePair{clamped_range(rho.rho1_au + scale * step[0]),
                     clamped_range(rho.rho3_au + scale * step[1])};
}

std::optional<RangePair> GoodingSolver::converged(RangePair start) const {
    RangePair rho = start;
    for (int iter = 0; iter < settings_.max_iterations; ++iter) {
        const auto f = residual(rho);
        if (!f) return std::nullopt;
        if (std::sqrt((*f)[0] * (*f)[0] + (*f)[1] * (*f)[1]) <
            settings_.tolerance_rad)
            return rho;
        const auto next = newton_step(rho, *f);
        if (!next) return std::nullopt;
        rho = *next;
    }
    return std::nullopt;
}

physics::CartesianStateTyped<core::GCRF> GoodingRays::state_at_t1(
    RangePair rho) const {
    const auto& R = geometry_.observers;
    Eigen::Vector3d r1v_au =
        R[0].to_eigen_si() / METERS_PER_AU + rho.rho1_au * geometry_.los[0];
    Eigen::Vector3d r3v_au =
        R[2].to_eigen_si() / METERS_PER_AU + rho.rho3_au * geometry_.los[2];
    auto v1 = math::LambertSolver::solve(position_from_au(r1v_au),
                                         position_from_au(r3v_au),
                                         geometry_.dt13, settings_.mu);
    return physics::CartesianStateTyped<core::GCRF>::from_si(
        geometry_.t1,
        {r1v_au.x() * METERS_PER_AU, r1v_au.y() * METERS_PER_AU,
         r1v_au.z() * METERS_PER_AU, v1.x_si(), v1.y_si(), v1.z_si()},
        physics::GravitationalParameter::from_si(settings_.mu.to_m3_s2()));
}

// A failed propagation leaves the middle point at the Sun (v3.1.1 read an
// uninitialised vector there).
physics::Distance GoodingRays::middle_range(
    physics::Distance rho1,
    const physics::CartesianStateTyped<core::GCRF>& state) const {
    Eigen::Vector3d r1v =
        geometry_.observers[0].to_eigen_si() + rho1.to_m() * geometry_.los[0];
    const KeplerStart start{r1v / METERS_PER_AU, state.velocity.to_eigen_si() /
                                                     METERS_PER_AU_PER_DAY};
    const Eigen::Vector3d r2v =
        kepler_position(start, geometry_.dt12_days, settings_.mu.to_au3_d2())
            .value_or(Eigen::Vector3d::Zero());
    return physics::Distance::from_si(
        (r2v * METERS_PER_AU - geometry_.observers[1].to_eigen_si()).norm());
}

}  // namespace astdyn::orbit_determination::gooding_iod
