#pragma once
/// Star names and catalogue designations known without a catalogue query.

#include <astdyn/catalog/gaia/common_star_names.h>
#include <astdyn/catalog/gaia/types.h>

#include <cstdint>
#include <optional>
#include <string>

namespace ioc::gaia::unified {

/// Which designation a lookup uses; the text is also the SQLite key.
enum class Designation { SAO, HD, HIP, TYC, NAME };

/// SQLite catalogue key of a designation ("SAO", "HD", "HIP", "TYC", "NAME").
const char* designation_key(Designation kind);

/// The IAU JSON, a CSV file or the embedded table, whichever loads first.
class StarNameIndex {
public:
    /// Loads the names; failures are reported on stderr.
    StarNameIndex();

    bool is_loaded() const;

    /// Source id of a designated star, if the index knows it.
    std::optional<uint64_t> source_id_of(Designation kind,
                                         const std::string& text) const;

    /// Fills the empty designations of a star that has no common name.
    void complete_designations(GaiaStar& star, uint64_t source_id) const;

private:
    bool load_first_available();

    CommonStarNames names_;
    bool is_loaded_ = false;
};

}  // namespace ioc::gaia::unified
