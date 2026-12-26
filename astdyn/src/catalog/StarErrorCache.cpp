#include "astdyn/core/NonCopyable.hpp"
#include "StarErrorCache.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/core/MemberPointer.hpp"

#include "GaiaDR3CatalogConstants.hpp"

#include <sqlite3.h>

#include <array>
#include <cstdlib>
#include <string>

namespace astdyn::catalog::gaia_dr3 {

namespace {

using Errors = StarAstrometricErrors;

const char* const SCHEMA =
    "CREATE TABLE IF NOT EXISTS star_errors ("
    " sid INTEGER PRIMARY KEY,"
    " ra_err REAL, dec_err REAL, plx_err REAL, pmra_err REAL,"
    " pmdec_err REAL,"
    " params_solved INTEGER,"
    " c_ra_dec REAL, c_ra_plx REAL, c_ra_pmra REAL, c_ra_pmdec REAL,"
    " c_dec_plx REAL, c_dec_pmra REAL, c_dec_pmdec REAL,"
    " c_plx_pmra REAL, c_plx_pmdec REAL, c_pmra_pmdec REAL);"
    "CREATE TABLE IF NOT EXISTS star_photometry ("
    " sid INTEGER PRIMARY KEY, g_mag REAL, bp_mag REAL, rp_mag REAL);";

const char* const SELECT_ERRORS =
    "SELECT ra_err,dec_err,plx_err,pmra_err,pmdec_err,params_solved,"
    "c_ra_dec,c_ra_plx,c_ra_pmra,c_ra_pmdec,c_dec_plx,c_dec_pmra,"
    "c_dec_pmdec,c_plx_pmra,c_plx_pmdec,c_pmra_pmdec "
    "FROM star_errors WHERE sid=?;";
const char* const INSERT_ERRORS =
    "INSERT OR REPLACE INTO star_errors VALUES"
    "(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?);";
const char* const SELECT_PHOTOMETRY =
    "SELECT g_mag,bp_mag,rp_mag FROM star_photometry WHERE sid=?;";
const char* const INSERT_PHOTOMETRY =
    "INSERT OR REPLACE INTO star_photometry VALUES(?,?,?,?);";

/// Columns after sid: the five errors, params_solved, the correlations.
const auto ERROR_COLUMNS = std::to_array<MemberPointer<Errors, double>>(
    {&Errors::ra_error_mas, &Errors::dec_error_mas, &Errors::parallax_error_mas,
     &Errors::pmra_error_mas_yr, &Errors::pmdec_error_mas_yr});
const int PARAMS_SOLVED_COLUMN = static_cast<int>(ERROR_COLUMNS.size());
const auto CORRELATION_COLUMNS = std::to_array<MemberPointer<Errors, double>>(
    {&Errors::ra_dec_corr, &Errors::ra_parallax_corr, &Errors::ra_pmra_corr,
     &Errors::ra_pmdec_corr, &Errors::dec_parallax_corr, &Errors::dec_pmra_corr,
     &Errors::dec_pmdec_corr, &Errors::parallax_pmra_corr,
     &Errors::parallax_pmdec_corr, &Errors::pmra_pmdec_corr});
const auto PHOTOMETRY_COLUMNS =
    std::to_array<MemberPointer<StarPhotometry, double>>(
        {&StarPhotometry::g_mag, &StarPhotometry::bp_mag,
         &StarPhotometry::rp_mag});

/// Column of a value in a SELECT is its parameter index minus 2 in the
/// INSERT (sid is parameter 1).
int insert_parameter(int column) { return column + 2; }

std::string cache_path() {
    const std::string home = io::home_directory();
    if (home.empty()) return CACHE_FILE_NAME;
    return home + CACHE_DIRECTORY + CACHE_FILE_NAME;
}

/// A prepared statement bound to one source_id; finalized on destruction.
class Statement : private core::NonCopyable {
public:
    Statement(sqlite3* db, const char* sql, int64_t source_id) {
        if (!db) return;
        if (sqlite3_prepare_v2(db, sql, -1, &statement_, nullptr) !=
            SQLITE_OK)
            return;
        sqlite3_bind_int64(statement_, 1, source_id);
    }
    ~Statement() { sqlite3_finalize(statement_); }

    bool is_ready() const { return statement_ != nullptr; }
    bool has_row() { return sqlite3_step(statement_) == SQLITE_ROW; }
    void run() { sqlite3_step(statement_); }
    sqlite3_stmt* get() const { return statement_; }

private:
    sqlite3_stmt* statement_ = nullptr;
};

Errors errors_from_row(sqlite3_stmt* row) {
    Errors e;
    for (int i = 0; i < PARAMS_SOLVED_COLUMN; ++i)
        e.*ERROR_COLUMNS[i] = sqlite3_column_double(row, i);
    e.astrometric_params_solved =
        sqlite3_column_int(row, PARAMS_SOLVED_COLUMN);
    for (std::size_t j = 0; j < CORRELATION_COLUMNS.size(); ++j) {
        int column = PARAMS_SOLVED_COLUMN + 1 + static_cast<int>(j);
        e.*CORRELATION_COLUMNS[j] = sqlite3_column_double(row, column);
    }
    return e;
}

void bind_errors(sqlite3_stmt* insert, const Errors& e) {
    for (int i = 0; i < PARAMS_SOLVED_COLUMN; ++i)
        sqlite3_bind_double(insert, insert_parameter(i), e.*ERROR_COLUMNS[i]);
    sqlite3_bind_int(insert, insert_parameter(PARAMS_SOLVED_COLUMN),
                     e.astrometric_params_solved);
    for (std::size_t j = 0; j < CORRELATION_COLUMNS.size(); ++j) {
        int column = PARAMS_SOLVED_COLUMN + 1 + static_cast<int>(j);
        sqlite3_bind_double(insert, insert_parameter(column),
                            e.*CORRELATION_COLUMNS[j]);
    }
}

}  // namespace

StarErrorCache::StarErrorCache() {
    if (sqlite3_open_v2(cache_path().c_str(), &db_,
                        SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
                        nullptr) != SQLITE_OK) {
        if (db_) sqlite3_close(db_);
        db_ = nullptr;
        return;
    }
    sqlite3_exec(db_, SCHEMA, nullptr, nullptr, nullptr);
}

StarErrorCache::~StarErrorCache() {
    if (db_) sqlite3_close(db_);
}

std::optional<StarAstrometricErrors> StarErrorCache::errors(
    int64_t source_id) const {
    Statement select(db_, SELECT_ERRORS, source_id);
    if (!select.is_ready() || !select.has_row()) return std::nullopt;
    return errors_from_row(select.get());
}

void StarErrorCache::store_errors(int64_t source_id, const Errors& errors) {
    Statement insert(db_, INSERT_ERRORS, source_id);
    if (!insert.is_ready()) return;
    bind_errors(insert.get(), errors);
    insert.run();
}

std::optional<StarPhotometry> StarErrorCache::photometry(
    int64_t source_id) const {
    Statement select(db_, SELECT_PHOTOMETRY, source_id);
    if (!select.is_ready() || !select.has_row()) return std::nullopt;
    StarPhotometry photometry;
    for (std::size_t i = 0; i < PHOTOMETRY_COLUMNS.size(); ++i)
        photometry.*PHOTOMETRY_COLUMNS[i] =
            sqlite3_column_double(select.get(), static_cast<int>(i));
    return photometry;
}

void StarErrorCache::store_photometry(int64_t source_id,
                                      const StarPhotometry& photometry) {
    Statement insert(db_, INSERT_PHOTOMETRY, source_id);
    if (!insert.is_ready()) return;
    for (std::size_t i = 0; i < PHOTOMETRY_COLUMNS.size(); ++i)
        sqlite3_bind_double(insert.get(),
                            insert_parameter(static_cast<int>(i)),
                            photometry.*PHOTOMETRY_COLUMNS[i]);
    insert.run();
}

}  // namespace astdyn::catalog::gaia_dr3
