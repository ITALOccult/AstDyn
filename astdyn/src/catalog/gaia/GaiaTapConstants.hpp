#pragma once
/// Fixed choices of the Gaia archive TAP client.

namespace ioc::gaia::tap {

inline constexpr const char* SYNC_URL =
    "https://gea.esac.esa.int/tap-server/tap/sync";
/// The archive in the messages to the user.
inline constexpr const char* SERVICE_NAME = "Gaia archive";
inline constexpr const char* FORM_CONTENT_TYPE =
    "Content-Type: application/x-www-form-urlencoded";
inline constexpr const char* QUERY_FORM_PREFIX =
    "REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=";

/// The Gaia archive allows about ten queries per minute.
inline constexpr int DEFAULT_QUERIES_PER_MINUTE = 10;
inline constexpr int DEFAULT_TIMEOUT_SECONDS = 60;
inline constexpr int DEFAULT_MAX_RETRIES = 3;
inline constexpr long MILLISECONDS_PER_MINUTE = 60000;
/// The n-th retry waits n times this many seconds.
inline constexpr int RETRY_BACKOFF_SECONDS = 2;
inline constexpr long HTTP_OK = 200;

inline constexpr const char* TABLE_DR2 = "gaiadr2.gaia_source";
inline constexpr const char* TABLE_EDR3 = "gaiaedr3.gaia_source";
inline constexpr const char* TABLE_DR3 = "gaiadr3.gaia_source";

/// Region queries return at most this many rows.
inline constexpr const char* REGION_SELECT = "SELECT TOP 100000 ";
inline constexpr int REGION_DECIMALS = 6;

inline constexpr const char* BASIC_COLUMNS =
    "source_id, ra, dec, parallax, parallax_error, "
    "pmra, pmdec, pmra_error, pmdec_error, "
    "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, "
    "astrometric_excess_noise, astrometric_chi2_al, "
    "visibility_periods_used";

/// Full astrometric error model for C_star: 5 errors, 10 correlations and
/// params_solved. ra_error is alpha* (Gaia's native convention).
inline constexpr const char* ERROR_MODEL_COLUMNS =
    "ra_error, dec_error, astrometric_params_solved, "
    "ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, "
    "dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, "
    "parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr";

/// Percentages reported by GaiaClient::queryAsync.
inline constexpr int PROGRESS_START = 0;
inline constexpr int PROGRESS_DONE = 100;

inline constexpr char URL_ESCAPE_FILL = '0';
inline constexpr int URL_ESCAPE_WIDTH = 2;

}  // namespace ioc::gaia::tap
