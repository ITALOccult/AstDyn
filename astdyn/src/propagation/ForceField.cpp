#include "astdyn/propagation/ForceField.hpp"
#include <iostream>
#include "astdyn/propagation/PotentialDerivatives.hpp"
#include "astdyn/math/kahan_sum.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include <cmath>
#include <vector>

namespace astdyn::propagation {

ForceField::ForceField(const PropagatorSettings& settings, 
                      std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem)
    : settings_(settings), ephemeris_(std::move(ephem)) 
{
    if (settings_.include_asteroids) {
        asteroids_ = std::make_shared<ephemeris::AsteroidPerturbations>();
        const bool is_selection = !settings_.include_asteroids_list.empty() || settings_.asteroid_count > 0;
        if (is_selection) {
            asteroids_->loadSelection(settings_.asteroid_count, settings_.include_asteroids_list);
        } else if (settings_.use_default_asteroid_set) {
            asteroids_->loadAstDynDefaultSet();
        } else if (settings_.use_default_30_set) {
            asteroids_->loadDefault30Asteroids();
        }
        if (!settings_.asteroid_ephemeris_file.empty()) {
            asteroids_->loadSPK(settings_.asteroid_ephemeris_file);
        }
        asteroids_->dropBodiesWithoutPositions();
        // The body being propagated must never attract itself: propagating
        // (1) Ceres with Ceres among the perturbers is a singular force.
        for (int number : settings_.exclude_asteroids_list) {
            asteroids_->setAsteroidEnabled(number, false);
        }
        // Un modello di forze che dichiara i perturbatori e poi non ne carica
        // nessuno e' peggio di uno che non li dichiara: silenziosamente
        // produce orbite meno accurate. Su (316) Goberta, 35 giorni senza
        // perturbatori valgono 0.05 arcsec, cioe' 90 km sulla traccia d'ombra.
        const size_t n = asteroids_->getAsteroids().size();
        if (n == 0) {
            std::cerr << "[forze] perturbatori asteroidali richiesti ma NESSUNO caricato";
            if (settings_.asteroid_ephemeris_file.empty())
                std::cerr << " (nessun file indicato)";
            else
                std::cerr << " (file: " << settings_.asteroid_ephemeris_file << ")";
            std::cerr << std::endl;
        } else if (std::getenv("ASTDYN_FORCE_DEBUG")) {
            std::cerr << "[forze] " << n << " perturbatori asteroidali attivi"
                      << std::endl;
        }
    }
}

Eigen::Vector3d ForceField::total_acceleration(
    time::EpochTDB t, 
    const Eigen::Vector3d& pos_au, 
    const Eigen::Vector3d& vel_au_d) const 
{
    // 1. Central Body Gravity
    Eigen::Vector3d acc = Eigen::Vector3d::Zero();
    
    if (settings_.baricentric_integration && ephemeris_) {
        // Absolute SSB integration: attraction from Sun
        Eigen::Vector3d sun_ssb = ephemeris_->getSunBarycentricPosition(t).to_eigen_si() / (constants::AU * 1000.0);
        Eigen::Vector3d ds = sun_ssb - pos_au;
        acc = (constants::GMS / std::pow(ds.norm(), 3)) * ds;
    } else {
        // Heliocentric (default)
        double r_mag = pos_au.norm();
        acc = -settings_.central_body_gm * pos_au / (r_mag * r_mag * r_mag);
    }

    // 2. N-Body Perturbations (Planets + Moon)
    if (settings_.include_planets && ephemeris_) {
        acc += n_body_perturbation(t, pos_au);
    }

    // 3. Asteroid Perturbations
    if (settings_.include_asteroids && asteroids_ && ephemeris_) {
        Eigen::Vector3d sun_ssb = ephemeris_->getSunBarycentricPosition(t).to_eigen_si() / (constants::AU * 1000.0);
        acc += asteroids_->computePerturbationRaw(pos_au, t.mjd(), sun_ssb, settings_.integrate_in_ecliptic);
    }

    // 4. Relativistic Correction
    if (settings_.include_relativity) {
        acc += relativistic_correction(pos_au, vel_au_d);
    }

    // 5. Harmonic Corrections (J2)
    acc += j2_correction(t, pos_au);

    // 6. Non-gravitational (Yarkovsky) acceleration
    if (settings_.include_yarkovsky) {
        acc += yarkovsky_acceleration(t, pos_au, vel_au_d);
    }

    return acc;
}

// Marsden model as used by JPL (SBDB model_pars A1, A2 with R0 = 1 AU, NM = 2, NK = 0):
// a = (1 AU / r)^2 * (A1 r_hat + A2 t_hat), with r and v heliocentric and t_hat the
// in-plane direction perpendicular to r_hat, on the side of the motion.
Eigen::Vector3d ForceField::yarkovsky_acceleration(time::EpochTDB t, const Eigen::Vector3d& pos_au,
                                                   const Eigen::Vector3d& vel_au_d) const {
    Eigen::Vector3d helio_pos_au = pos_au;
    Eigen::Vector3d helio_vel_au_d = vel_au_d;
    if (settings_.baricentric_integration && ephemeris_ && ephemeris_->getProvider()) {
        const Eigen::Matrix3d R_work = settings_.integrate_in_ecliptic
            ? coordinates::ReferenceFrame::j2000_to_ecliptic(t) : Eigen::Matrix3d::Identity();
        constexpr double AU_M = constants::AU * 1000.0;
        const Eigen::Vector3d sun_pos_au = ephemeris_->getSunBarycentricPosition(t).to_eigen_si() / AU_M;
        const Eigen::Vector3d sun_vel_au_d = ephemeris_->getProvider()
            ->getVelocity(ephemeris::CelestialBody::SUN, t).to_eigen_si() * (constants::SECONDS_PER_DAY / AU_M);
        helio_pos_au -= R_work * sun_pos_au;
        helio_vel_au_d -= R_work * sun_vel_au_d;
    }
    const double dist_au = helio_pos_au.norm();
    const Eigen::Vector3d radial_dir = helio_pos_au / dist_au;
    const Eigen::Vector3d normal_dir = helio_pos_au.cross(helio_vel_au_d).normalized();
    const Eigen::Vector3d transverse_dir = normal_dir.cross(radial_dir);
    const double g_of_r = 1.0 / (dist_au * dist_au);
    return g_of_r * (settings_.yarkovsky_a1 * radial_dir + settings_.yarkovsky_a2 * transverse_dir);
}

Eigen::Vector3d ForceField::n_body_perturbation(time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    Eigen::Vector3d acc_p = Eigen::Vector3d::Zero();
    auto provider = ephemeris_->getProvider();
    if (!provider) return acc_p;

    const Eigen::Matrix3d R_work = settings_.integrate_in_ecliptic
        ? coordinates::ReferenceFrame::j2000_to_ecliptic(t)
        : Eigen::Matrix3d::Identity();
    Eigen::Vector3d sun_ssb = ephemeris_->getSunBarycentricPosition(t).to_eigen_si() / (constants::AU * 1000.0);
    sun_ssb = R_work * sun_ssb;   // frame di lavoro (eclittico se richiesto)

    using ephemeris::CelestialBody;
    static const CelestialBody bodies[] = {
        CelestialBody::MERCURY, CelestialBody::VENUS, CelestialBody::EARTH, CelestialBody::MARS,
        CelestialBody::JUPITER, CelestialBody::SATURN, CelestialBody::URANUS, CelestialBody::NEPTUNE,
        CelestialBody::MOON
    };
    
    const int count = settings_.include_moon ? 9 : 8;

    Eigen::Vector3d compensation = Eigen::Vector3d::Zero();
    for (int i = 0; i < count; ++i) {
        const double gm    = ephemeris::PlanetaryEphemeris::planet_gm(bodies[i]);
        const Eigen::Vector3d p_ssb = R_work * Eigen::Vector3d(
            provider->getPosition(bodies[i], t).to_eigen_si() / (constants::AU * 1000.0));

        Eigen::Vector3d term;
        if (settings_.baricentric_integration) {
            const Eigen::Vector3d delta = p_ssb - pos_au;
            term = gm * delta / std::pow(delta.norm(), 3);
        } else {
            const Eigen::Vector3d rp  = p_ssb - sun_ssb;
            const Eigen::Vector3d r1p = pos_au - rp;
            term = gm * (-r1p / std::pow(r1p.norm(), 3)
                         - rp  / std::pow(rp.norm(),  3));
        }
        math::kahan_add(acc_p, compensation, term);
    }
    return acc_p;
}

Eigen::Vector3d ForceField::relativistic_correction(const Eigen::Vector3d& r, const Eigen::Vector3d& v) const {
    double mu = settings_.central_body_gm;
    double r_mag = r.norm();
    double v2 = v.squaredNorm();
    double r_dot_v = r.dot(v);
    double c2 = constants::SPEED_OF_LIGHT_AU_PER_DAY * constants::SPEED_OF_LIGHT_AU_PER_DAY;
    
    double term1 = (2.0 * (settings_.ppn_beta + settings_.ppn_gamma) * mu / r_mag - settings_.ppn_gamma * v2);
    double term2 = 2.0 * (1.0 + settings_.ppn_gamma) * r_dot_v;
    
    return (mu / (c2 * r_mag * r_mag * r_mag)) * (term1 * r + term2 * v);
}

Eigen::Vector3d ForceField::j2_correction(time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    Eigen::Vector3d acc_j2 = Eigen::Vector3d::Zero();
    
    // Simplifed Sun J2 in Ecliptic
    if (settings_.include_sun_j2) {
        double r_mag = pos_au.norm();
        double factor = -1.5 * settings_.central_body_gm * constants::SUN_J2 * std::pow(constants::R_SUN_AU / r_mag, 2) / (r_mag * r_mag * r_mag);
        acc_j2.x() = factor * pos_au.x() * (1.0 - 5.0 * std::pow(pos_au.z() / r_mag, 2));
        acc_j2.y() = factor * pos_au.y() * (1.0 - 5.0 * std::pow(pos_au.z() / r_mag, 2));
        acc_j2.z() = factor * pos_au.z() * (3.0 - 5.0 * std::pow(pos_au.z() / r_mag, 2));
    }
    
    // Earth J2, zonal term about the Earth's J2000 mean pole (ICRF z; the
    // precession of the pole, ~0.36 deg over 26 years, is neglected). The
    // former placeholder was radial only, subtracted the Sun twice (getPosition
    // is already heliocentric) and compared an equatorial Earth position with an
    // ecliptic asteroid position, i.e. it evaluated the term at the wrong place.
    if (settings_.include_earth_j2 && ephemeris_ && ephemeris_->getProvider()) {
        const Eigen::Matrix3d R_work = settings_.integrate_in_ecliptic
            ? coordinates::ReferenceFrame::j2000_to_ecliptic(t)
            : Eigen::Matrix3d::Identity();
        constexpr double AU_M = constants::AU * 1000.0;
        Eigen::Vector3d earth_eq = ephemeris_->getPosition(ephemeris::CelestialBody::EARTH, t).to_eigen_si() / AU_M;
        if (settings_.baricentric_integration) {
            earth_eq += ephemeris_->getSunBarycentricPosition(t).to_eigen_si() / AU_M;
        }
        const Eigen::Vector3d rel_eq = R_work.transpose() * pos_au - earth_eq;
        const double r = rel_eq.norm();
        if (r > 1e-6) {
            const double re_au = constants::R_EARTH_EQUATORIAL / constants::AU;
            const double factor = -1.5 * constants::GM_EARTH_AU * constants::EARTH_J2 * re_au * re_au / std::pow(r, 5);
            const double z2_r2 = rel_eq.z() * rel_eq.z() / (r * r);
            const Eigen::Vector3d acc_eq(factor * rel_eq.x() * (1.0 - 5.0 * z2_r2),
                                         factor * rel_eq.y() * (1.0 - 5.0 * z2_r2),
                                         factor * rel_eq.z() * (3.0 - 5.0 * z2_r2));
            acc_j2 += R_work * acc_eq;
        }
    }
    
    return acc_j2;
}

// ============================================================================
// ForceModel interface: derivate analitiche (dA/dr = -U_ij, dA/dr2 = -U_ijk)
// ----------------------------------------------------------------------------
// Termini inclusi nel gradiente: kepleriano centrale, J2 solare, N-body DIRETTO.
// Esclusi DI PROPOSITO (fisica, non dimenticanza):
//   - termine N-body INDIRETTO: dipende da r_perturbatore, non da r -> deriv. nulla
//   - relativita' / Yarkovsky: ~1e-8 del gradiente kepleriano (vedi paper)
//   - J2 terrestre: e' un placeholder in total_acceleration, non ancora fisico
// I corpi e il frame N-body ricalcano ESATTAMENTE n_body_perturbation().
// ============================================================================
namespace {
// posizioni eliocentriche dei perturbatori a tempo t (stesse di n_body_perturbation)
struct Perturber { double gm; Eigen::Vector3d pos_helio; };
std::vector<Perturber> nbody_perturbers(
    const PropagatorSettings& st,
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& eph,
    time::EpochTDB t)
{
    std::vector<Perturber> out;
    if (!st.include_planets || !eph) return out;
    auto provider = eph->getProvider();
    if (!provider) return out;
    const Eigen::Matrix3d R_work = st.integrate_in_ecliptic
        ? coordinates::ReferenceFrame::j2000_to_ecliptic(t)
        : Eigen::Matrix3d::Identity();
    Eigen::Vector3d sun_ssb = eph->getSunBarycentricPosition(t).to_eigen_si() / (constants::AU * 1000.0);
    sun_ssb = R_work * sun_ssb;
    using ephemeris::CelestialBody;
    static const CelestialBody bodies[] = {
        CelestialBody::MERCURY, CelestialBody::VENUS, CelestialBody::EARTH, CelestialBody::MARS,
        CelestialBody::JUPITER, CelestialBody::SATURN, CelestialBody::URANUS, CelestialBody::NEPTUNE,
        CelestialBody::MOON };
    const int count = st.include_moon ? 9 : 8;
    for (int i = 0; i < count; ++i) {
        const double gm = ephemeris::PlanetaryEphemeris::planet_gm(bodies[i]);
        const Eigen::Vector3d p_ssb = R_work * Eigen::Vector3d(
            provider->getPosition(bodies[i], t).to_eigen_si() / (constants::AU * 1000.0));
        out.push_back({gm, p_ssb - sun_ssb});   // eliocentrica, frame di lavoro
    }
    return out;
}
} // namespace

Eigen::Matrix3d ForceField::acceleration_gradient(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& /*vel_au_d*/) const
{
    // U_ij totale, poi restituisco -U_ij (gradiente dell'accelerazione)
    Eigen::Matrix3d U = kepler_hessian(pos_au, settings_.central_body_gm);
    if (settings_.include_sun_j2)
        U += j2_hessian(pos_au, settings_.central_body_gm, constants::SUN_J2, constants::R_SUN_AU);
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t))
        U += kepler_hessian(pos_au - b.pos_helio, b.gm);   // solo diretto
    return -U;
}

math::Tensor3 ForceField::acceleration_second_gradient(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& /*vel_au_d*/) const
{
    math::Tensor3 U = kepler_third(pos_au, settings_.central_body_gm);
    if (settings_.include_sun_j2)
        U += j2_third(pos_au, settings_.central_body_gm, constants::SUN_J2, constants::R_SUN_AU);
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t))
        U += kepler_third(pos_au - b.pos_helio, b.gm);      // solo diretto
    U *= -1.0;   // dA/dr2 = -U_ijk
    return U;
}

double ForceField::gradient_spectral_radius(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const
{
    // Metrica di passo AAS: raggio spettrale ~ max autovalore |2 mu / r^3|,
    // sommato su tutti gli attrattori (kepler + J2 + N-body diretto).
    const double rc = pos_au.norm();
    double rho = 2.0 * settings_.central_body_gm / (rc * rc * rc);
    if (settings_.include_sun_j2) {
        // contributo J2 dominante ~ |15 C / r^5| con C = 0.5 mu J2 R^2
        const double C = 0.5 * settings_.central_body_gm * constants::SUN_J2
                         * constants::R_SUN_AU * constants::R_SUN_AU;
        rho += 15.0 * std::abs(C) / std::pow(rc, 5);
    }
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t)) {
        const double rp = (pos_au - b.pos_helio).norm();
        rho += 2.0 * b.gm / (rp * rp * rp);
    }
    return rho;
}

} // namespace astdyn::propagation
