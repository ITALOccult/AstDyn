#include "astdyn/io/MPCClient.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include <curl/curl.h>
#include <optional>
#include <sstream>
#include <iostream>
#include <regex>
#include <mutex>

namespace astdyn::io {

static std::once_flag mpc_curl_init_flag;
static void global_mpc_curl_init() { curl_global_init(CURL_GLOBAL_DEFAULT); }

// --- CURL Helpers ---
static size_t mpc_write_callback(void* contents, size_t size, size_t nmemb,
                                 void* userp) {
    ((std::string*)userp)->append((char*)contents, size * nmemb);
    return size * nmemb;
}

/// Body of @p url, or nothing on a network error.
static std::optional<std::string> download(CURL* curl, const std::string& url,
                                           long timeout_seconds) {
    std::string readBuffer;
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, mpc_write_callback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &readBuffer);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeout_seconds);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    if (curl_easy_perform(curl) != CURLE_OK) return std::nullopt;
    return readBuffer;
}

MPCClient::MPCClient(const Config& config) : config_(config) {
    std::call_once(mpc_curl_init_flag, global_mpc_curl_init);
    curl_handle_ = curl_easy_init();
}

MPCClient::~MPCClient() {
    if (curl_handle_) curl_easy_cleanup(curl_handle_);
}

std::expected<std::vector<observations::OpticalObservation>, MPCError>
MPCClient::fetch_observations(const std::string& target) {
    require_network_access("Minor Planet Center");
    if (!curl_handle_) return std::unexpected(MPCError::NetworkError);

    const std::string url =
        "https://www.minorplanetcenter.net/db_search/show_object?object_id=" +
        target + "&format=mpc";
    const auto body = download(curl_handle_, url, config_.timeout_seconds);
    if (!body) return std::unexpected(MPCError::NetworkError);

    // The reply is expected to hold the observations in the MPC 80-column
    // format.
    try {
        return observations::MPCReader::parseString(*body);
    } catch (...) {
        return std::unexpected(MPCError::ParsingError);
    }
}

}  // namespace astdyn::io
