/**
 * @file HttpTransfer.cpp
 * @brief Execution of the HTTPS requests, with the certificates of Windows.
 */
#include "HttpTransfer.hpp"

#include "HttpTransferConstants.hpp"
#include "astdyn/io/FailedDownloads.hpp"

namespace astdyn::io {
namespace {

constexpr const char* CERTIFICATE_HINT =
    " (certificati HTTPS: vedi docs/INSTALL.md, \"HTTPS certificates\")";

void trust_system_certificates([[maybe_unused]] CURL* curl) {
#ifdef _WIN32
    curl_easy_setopt(curl, CURLOPT_SSL_OPTIONS,
                     static_cast<long>(CURLSSLOPT_NATIVE_CA));
#endif
}

bool is_certificate_error(CURLcode code) {
    return code == CURLE_PEER_FAILED_VERIFICATION ||
           code == CURLE_SSL_CACERT_BADFILE;
}

long http_status(CURL* curl) {
    long status = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &status);
    return status;
}

bool is_unavailable(long status) {
    return status >= FIRST_UNAVAILABLE_STATUS &&
           status <= LAST_UNAVAILABLE_STATUS;
}

std::string failure_text(CURL* curl, CURLcode code) {
    if (code == CURLE_OK || code == CURLE_HTTP_RETURNED_ERROR)
        return "HTTP " + std::to_string(http_status(curl));
    const std::string text = curl_easy_strerror(code);
    return is_certificate_error(code) ? text + CERTIFICATE_HINT : text;
}

}  // namespace

std::optional<std::string> transfer_failure(CURL* curl) {
    trust_system_certificates(curl);
    const CURLcode code = curl_easy_perform(curl);
    if (code == CURLE_OK && !is_unavailable(http_status(curl)))
        return std::nullopt;
    return failure_text(curl, code);
}

bool is_transferred(CURL* curl, const std::string& service) {
    const auto failure = transfer_failure(curl);
    if (failure) note_failed_download(service, *failure);
    return !failure;
}

}  // namespace astdyn::io
