#include "astdyn/io/MPCClient.hpp"

#include <curl/curl.h>

#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>

#include "HttpTransfer.hpp"
#include "MPCResponse.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/observations/ReportedUncertainties.hpp"

namespace astdyn::io {

namespace {

/// Initializes libcurl, once per process: see its only (static) object.
struct CurlLibrary {
    CurlLibrary() { curl_global_init(CURL_GLOBAL_DEFAULT); }
};

size_t append_to_string(void* contents, size_t size, size_t count,
                        void* text) {
    static_cast<std::string*>(text)->append(static_cast<char*>(contents),
                                            size * count);
    return size * count;
}

/// What to ask, and where.
struct Request {
    const std::string& url;
    const std::string& json;
    long timeout_seconds;
};

/// Both services are GET requests with a JSON body. An HTTP error is not a
/// network error: the body says what went wrong.
std::expected<std::string, MPCError> answer_to(const Request& request) {
    require_network_access("Minor Planet Center (" + request.url + ")");
    const std::unique_ptr<CURL, decltype(&curl_easy_cleanup)> curl(
        curl_easy_init(), &curl_easy_cleanup);
    if (!curl) return std::unexpected(MPCError::NetworkError);
    const std::unique_ptr<curl_slist, decltype(&curl_slist_free_all)> headers(
        curl_slist_append(nullptr, "Content-Type: application/json"),
        &curl_slist_free_all);
    std::string answer;
    curl_easy_setopt(curl.get(), CURLOPT_URL, request.url.c_str());
    curl_easy_setopt(curl.get(), CURLOPT_HTTPHEADER, headers.get());
    curl_easy_setopt(curl.get(), CURLOPT_POSTFIELDS, request.json.c_str());
    curl_easy_setopt(curl.get(), CURLOPT_CUSTOMREQUEST, "GET");
    curl_easy_setopt(curl.get(), CURLOPT_WRITEFUNCTION, append_to_string);
    curl_easy_setopt(curl.get(), CURLOPT_WRITEDATA, &answer);
    curl_easy_setopt(curl.get(), CURLOPT_TIMEOUT, request.timeout_seconds);
    if (!is_transferred(curl.get(), "Minor Planet Center"))
        return std::unexpected(MPCError::NetworkError);
    return answer;
}

bool write_text(const std::filesystem::path& path, const std::string& text) {
    std::ofstream file(path, std::ios::binary);
    file << text;
    file.close();
    return !file.fail();
}

/// Writes next to @p path, then renames: a failed write leaves the file in
/// use as it was. The previous content is kept as "<path>.bak".
bool replace_file(const std::filesystem::path& path, const std::string& text) {
    namespace fs = std::filesystem;
    std::error_code error;
    if (path.has_parent_path())
        fs::create_directories(path.parent_path(), error);
    const fs::path temporary = path.string() + ".tmp";
    if (!write_text(temporary, text)) return false;
    if (fs::exists(path, error))
        fs::copy_file(path, path.string() + ".bak",
                      fs::copy_options::overwrite_existing, error);
    if (error) return false;
    fs::rename(temporary, path, error);
    return !error;
}

}  // namespace

std::string describe(MPCError error) {
    switch (error) {
        case MPCError::NetworkError:
            return "no answer from the Minor Planet Center";
        case MPCError::TargetNotFound:
            return "object unknown to the Minor Planet Center";
        case MPCError::ParsingError:
            return "unexpected answer from the Minor Planet Center";
        case MPCError::FileError:
            return "the destination file cannot be written";
    }
    return "unknown error";
}

MPCClient::MPCClient(const MPCServices& services) : services_(services) {
    static const CurlLibrary initialized;
}

MPCClient::Result<std::string> MPCClient::fetch_answer(
    const std::string& target) const {
    const std::string request = mpc_response::observations_request(target);
    return answer_to(
        {services_.observations_url, request, services_.timeout_seconds});
}

MPCClient::Result<std::string> MPCClient::fetch_records(
    const std::string& target, const Since& since) const {
    const auto answer = fetch_answer(target);
    if (!answer) return std::unexpected(answer.error());
    const auto records = mpc_response::records_in(*answer);
    if (!records || !since) return records;
    return mpc_response::records_since(*records, *since);
}

MPCClient::Result<std::vector<observations::OpticalObservation>>
MPCClient::fetch_observations(const std::string& target,
                              const Since& since) const {
    const auto records = fetch_records(target, since);
    if (!records) return std::unexpected(records.error());
    return observations::MPCReader::parseString(*records);
}

MPCClient::Result<std::size_t> MPCClient::save_observations(
    const std::string& target, const std::string& path,
    const Since& since) const {
    const auto answer = fetch_answer(target);
    if (!answer) return std::unexpected(answer.error());
    auto records = mpc_response::records_in(*answer);
    if (!records) return std::unexpected(records.error());
    if (since) records = mpc_response::records_since(*records, *since);
    const auto uncertainties = mpc_response::uncertainties_in(*answer);
    const bool is_saved =
        replace_file(path, *records) &&
        (uncertainties.empty() ||
         replace_file(observations::reported_uncertainties_path(path),
                      observations::format_reported_uncertainties(
                          uncertainties)));
    if (!is_saved) return std::unexpected(MPCError::FileError);
    return observations::MPCReader::parseString(*records).size();
}

MPCClient::Result<std::size_t> MPCClient::update_observatories(
    const std::string& path) const {
    const std::string request = mpc_response::observatories_request();
    const auto list = answer_to(
        {services_.observatories_url, request, services_.timeout_seconds});
    if (!list) return std::unexpected(list.error());
    const auto count = mpc_response::observatory_count(*list);
    if (count && !replace_file(path, *list))
        return std::unexpected(MPCError::FileError);
    return count;
}

}  // namespace astdyn::io
