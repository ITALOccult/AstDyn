/**
 * @file GaiaFprArchive.cpp
 * @brief Download and cache of the Gaia FPR astrometry of an asteroid.
 */
#include "astdyn/io/GaiaFprArchive.hpp"

#include <curl/curl.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "GaiaFprArchiveConstants.hpp"
#include "HttpTransfer.hpp"
#include "astdyn/io/FailedDownloads.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/PathUtils.hpp"

namespace astdyn::io::gaia_fpr {
namespace {

size_t append_text(char* data, size_t size, size_t count, void* text) {
    static_cast<std::string*>(text)->append(data, size * count);
    return size * count;
}

std::string query_form(CURL* curl, int asteroid_number) {
    const std::string adql =
        "SELECT * FROM gaiafpr.sso_observation WHERE number_mp=" +
        std::to_string(asteroid_number) + " ORDER BY epoch_utc";
    char* escaped = curl_easy_escape(curl, adql.c_str(),
                                     static_cast<int>(adql.size()));
    const std::string form =
        "REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=" + std::string(escaped);
    curl_free(escaped);
    return form;
}

/// The CSV the archive returns, empty when the request failed.
std::string downloaded_csv(int asteroid_number) {
    CURL* curl = curl_easy_init();
    if (!curl) return {};
    const std::string form = query_form(curl, asteroid_number);
    std::string csv;
    curl_easy_setopt(curl, CURLOPT_URL, TAP_SYNC_URL);
    curl_easy_setopt(curl, CURLOPT_POSTFIELDS, form.c_str());
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, append_text);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &csv);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, DOWNLOAD_TIMEOUT_S);
    curl_easy_setopt(curl, CURLOPT_FAILONERROR, 1L);
    const bool is_ok = is_transferred(curl, SERVICE_NAME);
    curl_easy_cleanup(curl);
    return is_ok ? csv : std::string{};
}

/// A CSV of the archive starts with its header, never with an error page.
bool is_archive_csv(const std::string& csv) {
    return csv.rfind("solution_id,", 0) == 0;
}

/// Written beside and then renamed, so that an interrupted download never
/// leaves a truncated file in the cache.
void store(const std::string& csv, const std::string& path) {
    std::filesystem::create_directories(
        std::filesystem::path(path).parent_path());
    const std::string partial = path + ".partial";
    std::ofstream(partial, std::ios::binary) << csv;
    std::filesystem::rename(partial, path);
}

}  // namespace

std::string cache_file(int asteroid_number, const std::string& cache_dir) {
    return (std::filesystem::path(expand_home(cache_dir)) /
            (std::to_string(asteroid_number) + "_gaia_fpr.csv"))
        .string();
}

std::optional<std::string> cached_csv(int asteroid_number,
                                      const std::string& cache_dir) {
    const std::string path = cache_file(asteroid_number, cache_dir);
    if (std::filesystem::exists(path)) return path;
    if (is_offline_mode()) return std::nullopt;
    const std::string csv = downloaded_csv(asteroid_number);
    if (!is_archive_csv(csv)) {
        // An empty answer is a failed request, already noted.
        if (!csv.empty())
            note_failed_download(SERVICE_NAME, "risposta non valida");
        return std::nullopt;
    }
    store(csv, path);
    return path;
}

}  // namespace astdyn::io::gaia_fpr
