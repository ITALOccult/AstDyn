/// Chebyshev segments of the geocentric astrometric place of an orbit or
/// of a position provider.

#include <functional>
#include <stdexcept>
#include <string>

#include "CatalogIntegrationConstants.hpp"
#include "ChebyshevLeastSquares.hpp"
#include "ContinuousRa.hpp"
#include "astdyn/astrometry/Astrometry.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/catalog/SpkHeliocentricPosition.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/star/StarOptions.hpp"
#include "astdyn/AstDynEngineTypes.hpp"

namespace astdyn::catalog {

namespace {

using namespace integration;
using Observation = astrometry::AstrometricObservation;
using SampleObserver = std::function<Observation(double jd)>;

/// Normalised times and the RA, Dec [deg] and distance [AU] samples.
struct SkySamples {
    std::vector<double> tau;
    std::vector<double> ra_deg;
    std::vector<double> dec_deg;
    std::vector<double> dist_au;
};

// L'aberrazione DIFFERENZIALE: la parte comune ad asteroide e stella si
// cancella nella loro differenza, ma il termine legato al moto
// dell'asteroide no. Vale v_ast/c, circa 0.07 arcsec, che a 2.5 AU sono un
// centinaio di km sul piano fondamentale.
// La deflessione della luce dell'asteroide, come sorgente all'infinito,
// resta come e' sempre stata salvo che nel modello `occult`, dove la stella
// porta la differenza delle due e l'asteroide non e' deflesso.
astrometry::AstrometricSettings chebyshev_settings(const AstDynConfig& cfg) {
    astrometry::AstrometricSettings a_settings;
    a_settings.light_time_correction = true;
    a_settings.aberrazione_differenziale = false;
    a_settings.deflessione_relativistica = star::is_asteroid_place_deflected(
        cfg.occultation_settings.star_options.light_deflection);
    a_settings.frame_conversion_to_equatorial = true;
    return a_settings;
}

ChebyshevSegment segment_of(double t_start, double t_end,
                            const SkySamples& samples, int degree) {
    ChebyshevSegment seg;
    seg.t_start = t_start;
    seg.t_end = t_end;
    seg.ra_coeffs = cheby_fit(samples.tau, samples.ra_deg, degree);
    seg.dec_coeffs = cheby_fit(samples.tau, samples.dec_deg, degree);
    seg.dist_coeffs = cheby_fit(samples.tau, samples.dist_au, degree);
    return seg;
}

// degree + 5 samples evenly spaced over the span, ends included.
ChebyshevSegment fit_sampled(const ChebyshevFitSpan& span,
                             const SampleObserver& observe) {
    const double t_start = span.center_epoch.jd() - span.duration_days / 2.0;
    const double t_end = span.center_epoch.jd() + span.duration_days / 2.0;
    const int N = span.degree + FIT_EXTRA_SAMPLES;
    SkySamples samples{std::vector<double>(N), std::vector<double>(N),
                       std::vector<double>(N), std::vector<double>(N)};
    for (int i = 0; i < N; ++i) {
        const double tau = -1.0 + 2.0 * i / (N - 1);
        const double jd = t_start + (tau + 1.0) * (t_end - t_start) / 2.0;
        const Observation obs = observe(jd);
        samples.tau[i] = tau;
        samples.ra_deg[i] = obs.ra.to_deg();
        samples.dec_deg[i] = obs.dec.to_deg();
        samples.dist_au[i] = obs.distance.to_au();
    }
    make_ra_continuous(samples.ra_deg);
    return segment_of(t_start, t_end, samples, span.degree);
}

// Il fornitore da' la posizione eliocentrica in km, frame eclittico. Il
// riduttore vuole uno stato cartesiano: la velocita' non serve alla
// riduzione posizionale, e si stima per differenze finite.
physics::CartesianStateTyped<core::GCRF> provider_state(
    const FornitorePosizione& posizione, double jd) {
    const double et_obs =
        (jd - astdyn::constants::JD2000) * astdyn::constants::SECONDS_PER_DAY;
    const Eigen::Vector3d r_km = posizione(et_obs);
    const Eigen::Vector3d r_dopo = posizione(et_obs + VELOCITY_STEP_S);
    const Eigen::Vector3d v_kms = (r_dopo - r_km) / VELOCITY_STEP_S;
    const Eigen::Vector3d r_m = r_km * METERS_PER_KM;
    const Eigen::Vector3d v_ms = v_kms * METERS_PER_KM;
    auto stato = physics::CartesianStateTyped<core::ECLIPJ2000>(
        time::EpochTDB::from_jd(jd),
        math::Vector3<core::ECLIPJ2000, physics::Distance>::from_si(
            r_m.x(), r_m.y(), r_m.z()),
        math::Vector3<core::ECLIPJ2000, physics::Velocity>::from_si(
            v_ms.x(), v_ms.y(), v_ms.z()),
        physics::GravitationalParameter::sun());
    return stato.cast_frame<core::GCRF>();
}

}  // namespace

ChebyshevSegment fit_chebyshev(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_elements,
    const ChebyshevFitSpan& span, const AstDynConfig& cfg) {
    const auto a_settings = chebyshev_settings(cfg);
    return fit_sampled(span, [&](double jd) {
        auto obs = astrometry::AstrometryReducer::compute_observation(
            initial_elements,
            {initial_elements.epoch, time::EpochTDB::from_jd(jd)}, cfg,
            a_settings);
        if (!obs)
            throw std::runtime_error(
                "fit_chebyshev: propagation failed at JD " +
                std::to_string(jd));
        return *obs;
    });
}

// Stessa riduzione astrometrica di fit_chebyshev: una sola catena, cosi' le
// posizioni di corpi ottenuti per vie diverse restano confrontabili.
// t_elements == t_obs: la posizione e' gia' all'istante voluto, non c'e'
// nulla da propagare, solo da ridurre.
ChebyshevSegment fit_chebyshev_da_posizione(const FornitorePosizione& posizione,
                                            const ChebyshevFitSpan& span,
                                            const AstDynConfig& cfg) {
    const auto a_settings = chebyshev_settings(cfg);
    astdyn::AstDynConfig cfg_locale;
    cfg_locale.ephemeris_file = cfg.ephemeris_file;
    return fit_sampled(span, [&](double jd) {
        const time::EpochTDB t_obs = time::EpochTDB::from_jd(jd);
        auto obs =
            astrometry::AstrometryReducer::compute_observation_from_cartesian(
                provider_state(posizione, jd), {t_obs, t_obs}, cfg_locale,
                a_settings);
        if (!obs)
            throw std::runtime_error(
                "fit_chebyshev_da_posizione: riduzione fallita a JD " +
                std::to_string(jd));
        return *obs;
    });
}

// La logica astrometrica sta in fit_chebyshev_da_posizione: qui si fornisce
// soltanto la sorgente delle posizioni. Il kernel da' stati EQUATORIALI
// J2000 relativi al centro del segmento; il fornitore deve dare posizioni
// eliocentriche ECLITTICHE.
ChebyshevSegment fit_chebyshev_spk(astdyn::io::SPKReader& reader, int target_id,
                                   const ChebyshevFitSpan& span,
                                   const AstDynConfig& cfg) {
    auto da_kernel = [&reader, target_id](double et) {
        return spk_heliocentric_ecliptic_km(reader, {target_id, et}, nullptr);
    };
    return fit_chebyshev_da_posizione(da_kernel, span, cfg);
}

}  // namespace astdyn::catalog
