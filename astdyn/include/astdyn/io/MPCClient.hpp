/**
 * @file MPCClient.hpp
 * @brief Observations and observatory codes from the Minor Planet Center.
 *
 * Uses the two public services documented at
 * https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/ and
 * https://docs.minorplanetcenter.net/mpc-ops-docs/apis/obscodes/
 *
 * @code
 * using namespace astdyn;
 * io::MPCClient client;
 * const auto since = time::EpochUTC::from_mjd(61144.0);  // 2026-04-14
 * if (const auto count = client.save_observations("9091", "9091.mpc", since))
 *     std::cout << *count << " observations\n";
 * else
 *     std::cerr << io::describe(count.error()) << "\n";
 * @endcode
 *
 * Every call throws OfflineModeError in off-line mode, before any file is
 * touched.
 */
#ifndef ASTDYN_IO_MPCCLIENT_HPP
#define ASTDYN_IO_MPCCLIENT_HPP

#include "astdyn/io/NetworkDefaults.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/time/epoch.hpp"

#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::io {

enum class MPCError {
    NetworkError,    ///< no answer from the service
    TargetNotFound,  ///< the MPC does not know the designation
    ParsingError,    ///< the answer is not what the service documents
    FileError        ///< the destination cannot be written
};

/// Message for the user.
[[nodiscard]] std::string describe(MPCError error);

/// Where the services are and how long to wait for them.
struct MPCServices {
    std::string observations_url = MPC_OBSERVATIONS_URL;
    std::string observatories_url = MPC_OBSERVATORIES_URL;
    long timeout_seconds = MPC_TIMEOUT_SECONDS;
};

/**
 * @brief Client of the Minor Planet Center web services.
 */
class MPCClient {
public:
    /// Only observations made at this time or later; nothing means all.
    using Since = std::optional<time::EpochUTC>;
    template <typename T>
    using Result = std::expected<T, MPCError>;

    explicit MPCClient(const MPCServices& services = MPCServices());

    /**
     * @brief Published observations of one object, as the MPC sends them
     *        (80-column records, one per line, in order of time).
     * @param target number, name or provisional designation ("9091",
     *               "Bennu", "2025 FA22").
     */
    [[nodiscard]] Result<std::string> fetch_records(
        const std::string& target, const Since& since = std::nullopt) const;

    /// The same observations, read by observations::MPCReader.
    [[nodiscard]] Result<std::vector<observations::OpticalObservation>>
    fetch_observations(const std::string& target,
                       const Since& since = std::nullopt) const;

    /**
     * @brief Saves the 80-column records of @p target in @p path.
     *
     * The folder is created when missing; a previous file is kept as
     * "<path>.bak". An object without observations since the given date gives
     * an empty file. The uncertainties that observers reported in ADES go
     * next to it, in observations::reported_uncertainties_path(@p path).
     * @return number of optical observations saved.
     */
    [[nodiscard]] Result<std::size_t> save_observations(
        const std::string& target, const std::string& path,
        const Since& since = std::nullopt) const;

    /**
     * @brief Replaces the observatory list @p path (ObsCodes.txt) with today's
     *        one, in the format ObservatoryDatabase::loadFromMPCFile() reads.
     *
     * The list is checked before it replaces the old one, kept as
     * "<path>.bak": a truncated answer never damages the file in use.
     * @return number of observatories in the new list.
     */
    [[nodiscard]] Result<std::size_t> update_observatories(
        const std::string& path) const;

private:
    /// The service's whole answer: 80-column records and ADES fields.
    [[nodiscard]] Result<std::string> fetch_answer(
        const std::string& target) const;

    MPCServices services_;
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_MPCCLIENT_HPP
