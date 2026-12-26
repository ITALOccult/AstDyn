#pragma once

#include "astdyn/core/NonCopyable.hpp"
#include "gaia_catalog_defaults.h"
#include "types.h"
#include <string>
#include <vector>
#include <optional>
#include <memory>

struct sqlite3;

namespace ioc::gaia {

/** @brief Owner of the connection to the SQLite catalogue. */
class GaiaSqliteDatabase : private astdyn::core::NonCopyable {
public:
    /**
     * @brief Construct a new Gaia SQLite Catalog
     * @param db_path Path to the SQLite database file
     */
    explicit GaiaSqliteDatabase(const std::string& db_path);

    /**
     * @brief Destroy the Gaia SQLite Catalog
     */
    ~GaiaSqliteDatabase();

    /**
     * @brief Check if the database is opened successfully
     */
    bool isOpen() const { return db_ != nullptr; }

protected:
    sqlite3* db_ = nullptr;
    std::string db_path_;

    void openDatabase();
    void closeDatabase();
};

/**
 * @brief Catalog implementation using an SQLite database with R*Tree indexing
 */
class GaiaSqliteCatalog : public GaiaSqliteDatabase {
public:
    using GaiaSqliteDatabase::GaiaSqliteDatabase;

    /**
     * @brief Query stars in a cone
     */
    std::vector<GaiaStar> queryCone(double ra, double dec, double radius,
                                    double max_mag = SQLITE_CONE_MAX_MAG);

    /**
     * @brief Query a star by its Gaia Source ID
     */
    std::optional<GaiaStar> queryBySourceId(uint64_t source_id);

    /**
     * @brief Query a star by various catalog designations
     * @param catalog Catalog type ("SAO", "HD", "HIP", "TYC", "NAME")
     * @param designation The identifier in that catalog
     */
    std::optional<GaiaStar> queryByDesignation(const std::string& catalog,
                                               const std::string& designation);

    /**
     * @brief Get total number of stars in the database
     */
    size_t getTotalStars() const;

private:
    // Cache dell'ultima fascia di declinazione interrogata quando la ricerca
    // e' polare (l'AR copre tutto il cielo): in quel caso l'R*Tree deve
    // scorrere l'intera fascia e ripeterlo per ogni segmento del corridoio
    // costa decine di secondi. Le stelle della fascia restano in memoria e
    // vengono filtrate per distanza angolare.
    struct BandCache {
        bool valid = false;
        double dec_min = 0.0;
        double dec_max = 0.0;
        double max_mag = 0.0;
        std::vector<GaiaStar> stars;
    };
    BandCache band_cache_;

    /// The cached polar band, when it is this band at this magnitude.
    const std::vector<GaiaStar>* cachedPolarBand(double dec_min,
                                                 double dec_max,
                                                 double max_mag) const;
};

}  // namespace ioc::gaia
