/**
 * @file EpochPositions.hpp
 * @brief The perturber positions already computed, by epoch.
 */
#ifndef ASTDYN_EPHEMERIS_EPOCH_POSITIONS_HPP
#define ASTDYN_EPHEMERIS_EPOCH_POSITIONS_HPP

#include <Eigen/Dense>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace astdyn::ephemeris {

/**
 * @brief Positions of a set of bodies at the epochs met so far.
 *
 * A search restarts the same propagation from the same epoch for every
 * point of the path, with the same steps: without this memory it computed
 * the same hundreds of positions each time. Safe to share among threads.
 */
class EpochPositions {
public:
    using Positions = std::shared_ptr<const std::vector<Eigen::Vector3d>>;

    /// The positions stored for exactly @p mjd; null when there are none.
    Positions find(double mjd) const;
    /// Keeps @p positions; forgets the older epochs when they are too many.
    void store(double mjd, Positions positions);
    void clear();

private:
    mutable std::mutex mutex_;
    std::unordered_map<double, Positions> by_mjd_;
};

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_EPOCH_POSITIONS_HPP
