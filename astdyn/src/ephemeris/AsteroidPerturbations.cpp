/**
 * @file AsteroidPerturbations.cpp
 * @brief Implementation of asteroid perturbation calculations
 */

#include <astdyn/ephemeris/AsteroidPerturbations.hpp>

#include <algorithm>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <astdyn/core/Dimensions.hpp>
#include <astdyn/io/SPKReader.hpp>
#include <cmath>
#include <iostream>
#include <optional>
#include <stdexcept>

#include "AsteroidPerturbationConstants.hpp"
#include "AsteroidTwoBodyPosition.hpp"

namespace astdyn {
namespace ephemeris {

namespace {

using namespace asteroid_perturbations;
using EclipticPosition = math::Vector3<core::ECLIPJ2000, physics::Distance>;

/// SPK place of the body, or nothing when the SPK cannot give it (body
/// missing or epoch outside its segments).
std::optional<EclipticPosition> spk_position(io::SPKReader& reader, int id,
                                             time::EpochTDB t) {
    try {
        const double et =
            (t.mjd() - constants::MJD2000) * constants::SECONDS_PER_DAY;
        const auto state = reader.findState(id, et);
        if (!state) return std::nullopt;
        // SPK states are EQUATORIAL (ICRF), km. Labelled ecliptic without
        // the rotation, every perturber sat 23.4 deg off its place: on
        // (3930) the backward propagation of JPL's own orbit missed JPL by
        // 2718 km in 1949 -- worse than with no perturbers at all.
        const Eigen::Vector3d pos_ecl_km =
            coordinates::ReferenceFrame::j2000_to_ecliptic() *
            Eigen::Vector3d(state->head<SPACE_DIMENSIONS>());
        return EclipticPosition::from_si(
            pos_ecl_km.x() * constants::METERS_PER_KM,
            pos_ecl_km.y() * constants::METERS_PER_KM,
            pos_ecl_km.z() * constants::METERS_PER_KM);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/// Direct pull of one perturber on the target minus its pull on the Sun.
void add_perturber_pull(Eigen::Vector3d& total_acc_au_d2,
                        const Eigen::Vector3d& perturber_au,
                        const Eigen::Vector3d& target_au, double gm_au_d2) {
    Eigen::Vector3d delta = perturber_au - target_au;
    double d_norm = delta.norm();
    if (d_norm < MIN_PERTURBER_DISTANCE_AU) return;
    total_acc_au_d2 += gm_au_d2 * delta / (d_norm * d_norm * d_norm);
    double r_ast = perturber_au.norm();
    total_acc_au_d2 -= gm_au_d2 * perturber_au / (r_ast * r_ast * r_ast);
}

/// dA/dr of the direct pull of one perturber: the target sits at -delta.
void add_perturber_gradient(Eigen::Matrix3d& gradient,
                            const Eigen::Vector3d& delta, double gm_au_d2) {
    const double d_norm = delta.norm();
    if (d_norm < MIN_PERTURBER_DISTANCE_AU) return;
    const double d3 = d_norm * d_norm * d_norm;
    const double d5 = d3 * d_norm * d_norm;
    gradient += (-gm_au_d2 / d3) * Eigen::Matrix3d::Identity() +
                (POINT_MASS_GRADIENT_FACTOR * gm_au_d2 / d5) *
                    (delta * delta.transpose());
}

}  // namespace

AsteroidPerturbations::AsteroidPerturbations() = default;

AsteroidPerturbations::~AsteroidPerturbations() = default;

void AsteroidSet::loadDefault30Asteroids() {
    asteroids_ = perturber_sets::default_30();
    enabled_flags_.assign(asteroids_.size(), true);
}

void AsteroidSet::loadAstDynDefaultSet() {
    asteroids_ = perturber_sets::astdyn_default_set();
    enabled_flags_.assign(asteroids_.size(), true);
}

void AsteroidSet::loadSelection(int most_massive_count,
                                const std::vector<int>& numbers) {
    asteroids_ = perturber_sets::de441_selection(most_massive_count, numbers);
    enabled_flags_.assign(asteroids_.size(), true);
}

int AsteroidPositions::dropBodiesWithoutPositions() {
    std::vector<int> spk_ids;
    if (spk_reader_) spk_ids = spk_reader_->getAvailableIDs();
    const auto has_spk = [&](const AsteroidData& a) {
        return std::find(spk_ids.begin(), spk_ids.end(), a.naif_id) !=
               spk_ids.end();
    };
    const auto before = asteroids_.size();
    std::erase_if(asteroids_, [&](const AsteroidData& a) {
        return !a.has_analytic_elements && !has_spk(a);
    });
    const int dropped = static_cast<int>(before - asteroids_.size());
    if (dropped > 0) {
        std::cerr << "[perturbatori] " << dropped
                  << " corpi senza segmento nell'SPK e senza elementi: scartati"
                  << std::endl;
    }
    enabled_flags_.assign(asteroids_.size(), true);
    return dropped;
}

void AsteroidPositions::loadSPK(const std::string& filename) {
    try {
        spk_reader_ = std::make_unique<io::SPKReader>(filename);
        known_positions_.clear();
    } catch (const std::exception& e) {
        throw std::runtime_error("Failed to load Asteroid SPK: " +
                                 std::string(e.what()));
    }
}

void AsteroidPositions::releaseSPKFile() {
    if (spk_reader_) spk_reader_->release_file();
}

void AsteroidPositions::reopenSPKFile() {
    if (spk_reader_) spk_reader_->reopen_file();
}

math::Vector3<core::ECLIPJ2000, physics::Distance>
AsteroidPositions::getPosition(const AsteroidData& asteroid,
                               time::EpochTDB t) const {
    // SPK by NAIF id, then by plain number for kernels that use it, then the
    // two-body elements.
    if (spk_reader_) {
        if (auto p = spk_position(*spk_reader_, asteroid.naif_id, t)) return *p;
        if (auto p = spk_position(*spk_reader_, asteroid.number, t)) return *p;
    }
    return two_body_position(asteroid, t);
}

EpochPositions::Positions AsteroidPositions::positionsAt(double mjd) const {
    const auto known = known_positions_.find(mjd);
    if (known && known->size() == asteroids_.size()) return known;
    const time::EpochTDB t = time::EpochTDB::from_mjd(mjd);
    std::vector<Eigen::Vector3d> positions_au;
    positions_au.reserve(asteroids_.size());
    for (const AsteroidData& asteroid : asteroids_)
        positions_au.push_back(getPosition(asteroid, t).to_eigen_si() /
                               (constants::AU * constants::METERS_PER_KM));
    const auto computed = std::make_shared<const std::vector<Eigen::Vector3d>>(
        std::move(positions_au));
    known_positions_.store(mjd, computed);
    return computed;
}

Eigen::Vector3d AsteroidPerturbations::computePerturbationRaw(
    const Eigen::Vector3d& pos_au, double mjd,
    const Eigen::Vector3d& /*sun_pos_bary_au*/, PerturbationFrame frame) const {
    Eigen::Vector3d total_acc_au_d2 = Eigen::Vector3d::Zero();
    const auto positions_au = positionsAt(mjd);
    for (size_t i = 0; i < asteroids_.size(); ++i) {
        if (!enabled_flags_[i]) continue;
        Eigen::Vector3d ast_pos_frame_au = (*positions_au)[i];
        if (frame == PerturbationFrame::EQUATORIAL) {
            ast_pos_frame_au =
                coordinates::ReferenceFrame::ecliptic_to_j2000() *
                ast_pos_frame_au;
        }
        add_perturber_pull(total_acc_au_d2, ast_pos_frame_au, pos_au,
                           asteroids_[i].gm.to_au3_d2());
    }
    return total_acc_au_d2;
}

Eigen::Matrix3d AsteroidPerturbations::perturbationGradientRaw(
    const Eigen::Vector3d& pos_au, double mjd, PerturbationFrame frame) const {
    Eigen::Matrix3d gradient = Eigen::Matrix3d::Zero();
    const auto positions_au = positionsAt(mjd);
    for (size_t i = 0; i < asteroids_.size(); ++i) {
        if (!enabled_flags_[i]) continue;
        Eigen::Vector3d ast_pos_frame_au = (*positions_au)[i];
        if (frame == PerturbationFrame::EQUATORIAL)
            ast_pos_frame_au =
                coordinates::ReferenceFrame::ecliptic_to_j2000() *
                ast_pos_frame_au;
        add_perturber_gradient(gradient, ast_pos_frame_au - pos_au,
                               asteroids_[i].gm.to_au3_d2());
    }
    return gradient;
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
Eigen::Vector3d AsteroidPerturbations::computePerturbationRaw(
    const Eigen::Vector3d& pos_au, double mjd,
    const Eigen::Vector3d& sun_pos_bary_au, bool in_ecliptic) const {
    return computePerturbationRaw(pos_au, mjd, sun_pos_bary_au,
                                  in_ecliptic ? PerturbationFrame::ECLIPTIC
                                              : PerturbationFrame::EQUATORIAL);
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
Eigen::Matrix3d AsteroidPerturbations::perturbationGradientRaw(
    const Eigen::Vector3d& pos_au, double mjd, bool in_ecliptic) const {
    return perturbationGradientRaw(pos_au, mjd,
                                   in_ecliptic ? PerturbationFrame::ECLIPTIC
                                               : PerturbationFrame::EQUATORIAL);
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
void AsteroidSet::setAsteroidEnabled(int number, bool enabled) {
    setAsteroidEnabled(number, core::Switch{enabled});
}

void AsteroidSet::setAsteroidEnabled(int number, core::Switch state) {
    for (size_t i = 0; i < asteroids_.size(); ++i) {
        if (asteroids_[i].number == number) {
            enabled_flags_[i] = core::is_on(state);
            return;
        }
    }
}

bool AsteroidSet::isAsteroidEnabled(int number) const {
    for (size_t i = 0; i < asteroids_.size(); ++i) {
        if (asteroids_[i].number == number) {
            return enabled_flags_[i];
        }
    }
    return false;
}

}  // namespace ephemeris
}  // namespace astdyn
