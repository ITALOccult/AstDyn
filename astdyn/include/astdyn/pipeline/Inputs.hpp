#pragma once
/**
 * @file Inputs.hpp
 * @brief Phase 2 of the occultation pipeline: what to compute.
 *
 * Parsing of the asteroid list and of the time window, and selection of the
 * stars: either a local CSV of Gaia stars (no catalogue, no network) or the
 * configured local Gaia DR3 catalogue.
 *
 * @code
 * using namespace astdyn::pipeline;
 * const auto ids = parse_asteroid_list("9091,420248");
 * const TimeWindow window =
 * TimeWindow::from_jd(parse_epoch_to_jd("2026-12-12"), 2.0);
 * use_star_list(load_star_csv("star.csv"));
 * @endcode
 */

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/time/epoch.hpp"

#include <optional>
#include <string>
#include <vector>

namespace astdyn::pipeline {

/**
 * @brief Asteroid identifiers from a list specification.
 *
 * Accepts a comma-separated list ("9091,420248"), ranges ("100-120", either
 * order), and "@file" with one entry (number, range or name) per line.
 * Entries that are not numbers or ranges are kept as they are.
 */
[[nodiscard]] std::vector<std::string> parse_asteroid_list(
    const std::string& specification);

/**
 * @brief Julian Date (TDB) of a flexible epoch specification.
 *
 * Accepts "YYYY-MM-DD", "YYYY-MM-DD hh:mm[:ss]" (or with "T"), "YYYY MM
 * DD.ddd", "jd:2461000.5", "mjd:61000", or a bare number (JD when >= 2400000,
 * MJD otherwise). Blank input gives 0. A malformed time of day is an error.
 * @throws std::invalid_argument when the text is not a number nor a date.
 */
[[nodiscard]] double parse_epoch_to_jd(const std::string& specification);

/// Closed interval of TDB epochs searched for events.
struct TimeWindow {
    time::EpochTDB start;
    time::EpochTDB end;

    [[nodiscard]] static TimeWindow from_jd(double start_jd,
                                            double duration_days) {
        return {time::EpochTDB::from_jd(start_jd),
                time::EpochTDB::from_jd(start_jd + duration_days)};
    }
};

/// Value of a star option: a local star file, or a Gaia source_id kept after
/// the search.
struct StarSelection {
    std::string star_file;  ///< CSV of gaia_source columns; empty: catalogue
    std::optional<std::string> source_id;  ///< keep only events on this star
    /// false: the star diameters of the file are ignored (key
    /// occultation.star_diameter), so the shadow is the asteroid's diameter.
    bool use_star_diameter = true;
};

/**
 * @brief Interprets a star option: an existing file, or a Gaia source_id.
 *
 * A leading "~" is expanded. Empty input gives an empty selection (whole
 * catalogue, every star).
 * @throws std::runtime_error when the value is neither a file nor digits.
 */
[[nodiscard]] StarSelection parse_star_selection(const std::string& value);

/**
 * @brief Reads a CSV of Gaia stars (gaia_source column names, any order).
 * @see docs/FORMATS.md section 5.
 */
[[nodiscard]] std::vector<catalog::Star> load_star_csv(const std::string& path);

/// Sets every star diameter to 0 (unknown): the shadow width is then the
/// asteroid diameter alone.
void forget_star_diameters(std::vector<catalog::Star>& stars);

/// Makes @p stars the only stars the search sees: no catalogue, no archive.
void use_star_list(std::vector<catalog::Star> stars);

/// Default catalogue: the local SQLite extract of Gaia DR3.
inline constexpr const char* kDefaultStarCatalogJson =
    R"({"catalog_type":"sqlite_dr3",)"
    R"("sqlite_file_path":)"
    R"("~/.catalog/crossreference/gaia_dr3_occult_pro.db"})";

/// Opens the Gaia DR3 catalogue described by @p catalog_json.
void use_star_catalog(
    const std::string& catalog_json = kDefaultStarCatalogJson);

/**
 * @brief Stars from the selection's file when given, else from the catalogue.
 * @param catalog_json used only when @p selection has no star file.
 */
void initialize_stars(
    const StarSelection& selection,
    const std::string& catalog_json = kDefaultStarCatalogJson);

/// Releases the star catalogue; call once at the end of the run.
void shutdown_stars();

}  // namespace astdyn::pipeline
