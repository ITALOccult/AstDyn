#pragma once
/// What to do after the Gaia archive failed to answer: not to ask it again,
/// star by star, for the data one query has just asked in vain.

#include <chrono>
#include <mutex>
#include <optional>

namespace astdyn::catalog::gaia_dr3 {

/// Memory of the last failure of the archive, shared by the whole process.
/// Nothing is kept on disk: a star without an answer is asked again later.
class GaiaArchiveRest {
public:
    using Clock = std::chrono::steady_clock;

    /// The archive did not answer, or not about every star.
    void begin();
    /// The archive answered, or the caller wants another try.
    void end();
    /// Whether at @p now the archive failed too recently to be asked again.
    [[nodiscard]] bool is_resting(Clock::time_point now) const;

private:
    mutable std::mutex mutex_;
    std::optional<Clock::time_point> failure_time_;
};

/// The one of this process.
[[nodiscard]] GaiaArchiveRest& archive_rest();

}  // namespace astdyn::catalog::gaia_dr3
