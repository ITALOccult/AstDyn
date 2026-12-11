#pragma once
/// Local SQLite cache of Gaia error models and photometry.

#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include <cstdint>
#include <optional>

struct sqlite3;

namespace astdyn::catalog::gaia_dr3 {

/// ~/.ioccultcalc/star_errors_cache.db, created with its schema on open.
/// When it cannot be opened every read misses and every write is dropped.
class StarErrorCache {
public:
    StarErrorCache();
    ~StarErrorCache();
    StarErrorCache(const StarErrorCache&) = delete;
    StarErrorCache& operator=(const StarErrorCache&) = delete;

    std::optional<StarAstrometricErrors> errors(int64_t source_id) const;
    void store_errors(int64_t source_id, const StarAstrometricErrors& errors);

    std::optional<StarPhotometry> photometry(int64_t source_id) const;
    void store_photometry(int64_t source_id, const StarPhotometry& photometry);

private:
    sqlite3* db_ = nullptr;
};

}  // namespace astdyn::catalog::gaia_dr3
