#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/catalog/SpkHeliocentricPosition.hpp"
#include <functional>
#include "astdyn/core/Constants.hpp"
#include "astdyn/astrometry/Astrometry.hpp"

#include <Eigen/Dense>

// Bring astdyn math constants into scope without shadowing
// astdyn::catalog::constants
namespace c = astdyn::constants;
#include <cmath>
#include <stdexcept>
#include <algorithm>

namespace astdyn::catalog {

// ============================================================================
// Constants
// ============================================================================

// Local constants removed in favor of astdyn::constants

// ============================================================================
// to_sky_coord
// ============================================================================

astrometry::SkyCoord<core::GCRF> to_sky_coord(const Star& star,
                                              time::EpochTDB epoch) {
    return star.predict_at(epoch);
}

SkyCoord<core::GCRF> heliocentric_to_skycoord(
    const physics::CartesianStateTyped<core::GCRF>& body,
    const physics::CartesianStateTyped<core::GCRF>& earth) noexcept {
    // Geocentric direction vector (SI meters)
    Eigen::Vector3d rho_vec =
        body.position.to_eigen_si() - earth.position.to_eigen_si();
    Distance rho = Distance::from_si(rho_vec.norm());

    if (rho.to_m() < 1.0) {
        return SkyCoord<core::GCRF>::from_vector(
            math::Vector3<core::GCRF, Distance>());
    }

    return SkyCoord<core::GCRF>::from_vector(
        math::Vector3<core::GCRF, Distance>::from_si(rho_vec.x(), rho_vec.y(),
                                                     rho_vec.z()));
}

// ============================================================================
// Chebyshev fitting helpers
// ============================================================================

namespace {

// Fit Chebyshev coefficients to a set of (tau_k, f_k) samples via DCT-I
std::vector<double> cheby_fit(
    const std::vector<double>& t_samples,  // normalised tau in [-1,1]
    const std::vector<double>& f_samples, int degree) {
    const int N = static_cast<int>(t_samples.size());
    const int M = std::min(degree + 1, N);

    // Vandermonde-style least-squares fit
    // Build matrix T where T[i][j] = T_j(tau_i)
    Eigen::MatrixXd A(N, M);
    Eigen::VectorXd b(N);
    for (int i = 0; i < N; ++i) {
        double tau = t_samples[i];
        b(i) = f_samples[i];
        A(i, 0) = 1.0;
        if (M > 1) A(i, 1) = tau;
        for (int j = 2; j < M; ++j) {
            A(i, j) = 2.0 * tau * A(i, j - 1) - A(i, j - 2);
        }
    }
    // Solve via normal equations (small M, this is fine)
    Eigen::VectorXd x = (A.transpose() * A).ldlt().solve(A.transpose() * b);

    std::vector<double> coeffs(M);
    for (int j = 0; j < M; ++j) coeffs[j] = x(j);
    return coeffs;
}

}  // namespace

// ============================================================================
// make_orbit_query
// ============================================================================

OrbitQuery make_orbit_query(
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& states,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& earth_states,
    time::EpochTDB t_start, time::EpochTDB t_end, Angle width,
    double max_magnitude, double segment_days, int chebyshev_degree) {
    if (states.size() != earth_states.size() || states.empty()) {
        throw std::invalid_argument(
            "make_orbit_query: states and earth_states must be non-empty and "
            "same size");
    }

    // Compute geocentric SkyCoord at each sample epoch
    const std::size_t N = states.size();
    std::vector<double> jd_samples(N), ra_samples(N), dec_samples(N);
    for (std::size_t i = 0; i < N; ++i) {
        jd_samples[i] = states[i].epoch.jd();
        auto sky = heliocentric_to_skycoord(states[i], earth_states[i]);
        ra_samples[i] = sky.ra().to_deg();
        dec_samples[i] = sky.dec().to_deg();
    }

    const double jd0 = t_start.jd();
    const double jd1 = t_end.jd();

    // Partition into segments
    std::vector<ChebyshevSegment> segments;
    double seg_start = jd0;
    while (seg_start < jd1) {
        double seg_end = std::min(seg_start + segment_days, jd1);

        // Collect sample points within this segment
        std::vector<double> tau_pts, ra_pts, dec_pts;
        for (std::size_t i = 0; i < N; ++i) {
            if (jd_samples[i] >= seg_start && jd_samples[i] <= seg_end) {
                // Normalise to [-1, 1]
                double tau =
                    2.0 * (jd_samples[i] - seg_start) / (seg_end - seg_start) -
                    1.0;
                tau_pts.push_back(tau);
                ra_pts.push_back(ra_samples[i]);
                dec_pts.push_back(dec_samples[i]);
            }
        }

        if (tau_pts.size() >= 2) {
            ChebyshevSegment seg;
            seg.t_start = seg_start;
            seg.t_end = seg_end;
            seg.ra_coeffs = cheby_fit(tau_pts, ra_pts, chebyshev_degree);
            seg.dec_coeffs = cheby_fit(tau_pts, dec_pts, chebyshev_degree);
            segments.push_back(std::move(seg));
        }

        seg_start = seg_end;
    }

    OrbitQuery q;
    q.t_start = t_start;
    q.t_end = t_end;
    q.segments = std::move(segments);
    q.width = width;
    q.max_magnitude = max_magnitude;
    q.step_days = segment_days / std::max(chebyshev_degree, 1);
    return q;
}

// ============================================================================
// find_occultation_candidates
// ============================================================================

std::vector<Star> find_occultation_candidates(
    const GaiaDR3Catalog& catalog,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& body_states,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& earth_states,
    time::EpochTDB t_start, time::EpochTDB t_end, Angle width,
    double max_magnitude) {
    OrbitQuery oq = make_orbit_query(body_states, earth_states, t_start, t_end,
                                     width, max_magnitude);

    std::vector<Star> candidates = catalog.query_orbit(oq);

    // Apply proper motion correction to the center of the window
    time::EpochTDB mid_epoch =
        time::EpochTDB::from_jd(0.5 * (t_start.jd() + t_end.jd()));

    for (auto& star : candidates) {
        auto sky = star.predict_at(mid_epoch);
        star.ra = sky.ra();
        star.dec = sky.dec();
    }

    return candidates;
}

ChebyshevSegment fit_chebyshev(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_elements,
    time::EpochTDB center_epoch, double duration_days, const AstDynConfig& cfg,
    int degree) {
    const double t_start = center_epoch.jd() - duration_days / 2.0;
    const double t_end = center_epoch.jd() + duration_days / 2.0;

    // Sample the orbit (using +2 points to ensure enough data for degree D)
    const int N = degree + 5;
    std::vector<double> jd_samples(N), ra_samples(N), dec_samples(N),
        dist_samples(N), tau_samples(N);

    astrometry::AstrometricSettings a_settings;
    a_settings.light_time_correction = true;
    // L'aberrazione DIFFERENZIALE: la parte comune ad asteroide e stella si
    // cancella nella loro differenza, ma il termine legato al moto
    // dell'asteroide no. Vale v_ast/c, circa 0.07 arcsec, che a 2.5 AU sono un
    // centinaio di km sul piano fondamentale.
    a_settings.aberrazione_differenziale = false;
    a_settings.frame_conversion_to_equatorial = true;

    for (int i = 0; i < N; ++i) {
        double tau = -1.0 + 2.0 * i / (N - 1);  // Normalized time [-1, 1]
        double jd = t_start + (tau + 1.0) * (t_end - t_start) / 2.0;
        time::EpochTDB t_obs = time::EpochTDB::from_jd(jd);

        auto obs = astrometry::AstrometryReducer::compute_observation(
            initial_elements, {initial_elements.epoch, t_obs}, cfg, a_settings);

        if (obs) {
            jd_samples[i] = jd;
            tau_samples[i] = tau;
            ra_samples[i] = obs->ra.to_deg();
            dec_samples[i] = obs->dec.to_deg();
            dist_samples[i] = obs->distance.to_au();
        } else {
            // Degenerate or failure, should not happen in nominal conditions
            throw std::runtime_error(
                "fit_chebyshev: propagation failed at JD " +
                std::to_string(jd));
        }
    }

    ChebyshevSegment seg;
    seg.t_start = t_start;
    seg.t_end = t_end;
    seg.ra_coeffs = cheby_fit(tau_samples, ra_samples, degree);
    seg.dec_coeffs = cheby_fit(tau_samples, dec_samples, degree);
    seg.dist_coeffs = cheby_fit(tau_samples, dist_samples, degree);
    return seg;
}

ChebyshevSegment fit_chebyshev_da_posizione(const FornitorePosizione& posizione,
                                            const ChebyshevFitSpan& span,
                                            const std::string& ephemeris_file) {
    const time::EpochTDB center_epoch = span.center_epoch;
    const double duration_days = span.duration_days;
    const int degree = span.degree;
    const double t_start = center_epoch.jd() - duration_days / 2.0;
    const double t_end = center_epoch.jd() + duration_days / 2.0;

    const int N = degree + 5;
    std::vector<double> jd_samples(N), ra_samples(N), dec_samples(N),
        dist_samples(N), tau_samples(N);

    // Stessa riduzione astrometrica di fit_chebyshev: una sola catena, cosi' le
    // posizioni di corpi ottenuti per vie diverse restano confrontabili.
    astrometry::AstrometricSettings a_settings;
    a_settings.light_time_correction = true;
    // L'aberrazione DIFFERENZIALE: la parte comune ad asteroide e stella si
    // cancella nella loro differenza, ma il termine legato al moto
    // dell'asteroide no. Vale v_ast/c, circa 0.07 arcsec, che a 2.5 AU sono un
    // centinaio di km sul piano fondamentale.
    a_settings.aberrazione_differenziale = false;
    a_settings.frame_conversion_to_equatorial = true;

    astdyn::AstDynConfig cfg_locale;
    cfg_locale.ephemeris_file = ephemeris_file;

    for (int i = 0; i < N; ++i) {
        const double tau = -1.0 + 2.0 * i / (N - 1);
        const double jd = t_start + (tau + 1.0) * (t_end - t_start) / 2.0;
        const time::EpochTDB t_obs = time::EpochTDB::from_jd(jd);
        const double et_obs = (jd - c::JD2000) * c::SECONDS_PER_DAY;

        // Il fornitore da' la posizione eliocentrica in km, frame eclittico.
        // Il riduttore vuole uno stato cartesiano: la velocita' non serve alla
        // riduzione posizionale, e si stima per differenze finite dove utile.
        const Eigen::Vector3d r_km = posizione(et_obs);
        const double dt = 60.0;  // s
        const Eigen::Vector3d r_dopo = posizione(et_obs + dt);
        const Eigen::Vector3d v_kms = (r_dopo - r_km) / dt;

        auto stato = physics::CartesianStateTyped<core::ECLIPJ2000>(
            t_obs,
            math::Vector3<core::ECLIPJ2000, physics::Distance>::from_si(
                r_km.x() * 1000.0, r_km.y() * 1000.0, r_km.z() * 1000.0),
            math::Vector3<core::ECLIPJ2000, physics::Velocity>::from_si(
                v_kms.x() * 1000.0, v_kms.y() * 1000.0, v_kms.z() * 1000.0),
            physics::GravitationalParameter::sun());

        // t_elements == t_obs: la posizione e' gia' all'istante voluto, non
        // c'e' nulla da propagare — solo da ridurre.
        auto obs =
            astrometry::AstrometryReducer::compute_observation_from_cartesian(
                stato.cast_frame<core::GCRF>(), {t_obs, t_obs}, cfg_locale,
                a_settings);

        if (!obs) {
            throw std::runtime_error(
                "fit_chebyshev_da_posizione: riduzione fallita a JD " +
                std::to_string(jd));
        }

        jd_samples[i] = jd;
        tau_samples[i] = tau;
        ra_samples[i] = obs->ra.to_deg();
        dec_samples[i] = obs->dec.to_deg();
        dist_samples[i] = obs->distance.to_au();
    }

    ChebyshevSegment seg;
    seg.t_start = t_start;
    seg.t_end = t_end;
    seg.ra_coeffs = cheby_fit(tau_samples, ra_samples, degree);
    seg.dec_coeffs = cheby_fit(tau_samples, dec_samples, degree);
    seg.dist_coeffs = cheby_fit(tau_samples, dist_samples, degree);
    return seg;
}

ChebyshevSegment fit_chebyshev_spk(astdyn::io::SPKReader& reader, int target_id,
                                   const ChebyshevFitSpan& span,
                                   const std::string& ephemeris_file) {
    // La logica astrometrica sta in fit_chebyshev_da_posizione: qui si fornisce
    // soltanto la sorgente delle posizioni.
    // Il kernel da' stati EQUATORIALI J2000 relativi al centro del segmento;
    // il fornitore deve dare posizioni eliocentriche ECLITTICHE.
    auto da_kernel = [&reader, target_id](double et) {
        return spk_heliocentric_ecliptic_km(reader, {target_id, et}, nullptr);
    };
    return fit_chebyshev_da_posizione(da_kernel, span, ephemeris_file);
}

std::vector<Star> find_stars_near_segment(const GaiaDR3Catalog& catalog,
                                          const ChebyshevSegment& segment,
                                          Angle width, double max_magnitude) {
    OrbitQuery oq;
    oq.t_start = time::EpochTDB::from_jd(segment.t_start);
    oq.t_end = time::EpochTDB::from_jd(segment.t_end);
    oq.segments = {segment};
    oq.width = width;
    oq.max_magnitude = max_magnitude;
    oq.step_days = 0.005;  // Force high granularity (every ~7 minutes)

    return catalog.query_orbit(oq);
}

}  // namespace astdyn::catalog
