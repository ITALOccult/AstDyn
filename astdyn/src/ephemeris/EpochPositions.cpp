#include "astdyn/ephemeris/EpochPositions.hpp"

#include <utility>

#include "AsteroidPerturbationConstants.hpp"

namespace astdyn::ephemeris {

EpochPositions::Positions EpochPositions::find(double mjd) const {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto it = by_mjd_.find(mjd);
    return it == by_mjd_.end() ? nullptr : it->second;
}

void EpochPositions::store(double mjd, Positions positions) {
    std::lock_guard<std::mutex> lock(mutex_);
    if (by_mjd_.size() >= asteroid_perturbations::MAX_STORED_EPOCHS)
        by_mjd_.clear();
    by_mjd_[mjd] = std::move(positions);
}

void EpochPositions::clear() {
    std::lock_guard<std::mutex> lock(mutex_);
    by_mjd_.clear();
}

}  // namespace astdyn::ephemeris
