#include "GaiaTapHttp.hpp"

#include "GaiaTapConstants.hpp"

#include <astdyn/catalog/gaia/types.h>
#include <astdyn/io/NetworkPolicy.hpp>

#include <curl/curl.h>

#include <cctype>
#include <iomanip>
#include <memory>
#include <sstream>

namespace ioc::gaia::tap {

namespace {

size_t append_body(void* contents, size_t size, size_t count, void* body) {
    static_cast<std::string*>(body)->append(static_cast<char*>(contents),
                                            size * count);
    return size * count;
}

struct CurlDeleter {
    void operator()(CURL* curl) const { curl_easy_cleanup(curl); }
    void operator()(curl_slist* list) const { curl_slist_free_all(list); }
};
using CurlHandle = std::unique_ptr<CURL, CurlDeleter>;
using HeaderList = std::unique_ptr<curl_slist, CurlDeleter>;

[[noreturn]] void throw_network_error(const std::string& message) {
    throw GaiaException(ErrorCode::NETWORK_ERROR, message);
}

/// The request as libcurl needs it; owns the header list.
struct PreparedPost {
    CurlHandle curl;
    HeaderList headers;
};

PreparedPost prepared_post(const HttpEndpoint& endpoint,
                           const std::string& form, std::string& body) {
    CurlHandle curl(curl_easy_init());
    if (!curl) throw_network_error("Failed to initialize CURL");
    HeaderList headers(curl_slist_append(nullptr, FORM_CONTENT_TYPE));
    CURL* handle = curl.get();
    curl_easy_setopt(handle, CURLOPT_URL, endpoint.url.c_str());
    curl_easy_setopt(handle, CURLOPT_POSTFIELDS, form.c_str());
    curl_easy_setopt(handle, CURLOPT_HTTPHEADER, headers.get());
    curl_easy_setopt(handle, CURLOPT_WRITEFUNCTION, append_body);
    curl_easy_setopt(handle, CURLOPT_WRITEDATA, &body);
    curl_easy_setopt(handle, CURLOPT_TIMEOUT,
                     static_cast<long>(endpoint.timeout_seconds));
    curl_easy_setopt(handle, CURLOPT_FOLLOWLOCATION, 1L);
    return {std::move(curl), std::move(headers)};
}

bool is_unreserved(char c) {
    return std::isalnum(static_cast<unsigned char>(c)) || c == '-' ||
           c == '_' || c == '.' || c == '~';
}

}  // namespace

std::string post_form(const HttpEndpoint& endpoint, const std::string& form) {
    astdyn::io::require_network_access("Gaia archive (" + endpoint.url + ")");
    std::string body;
    PreparedPost post = prepared_post(endpoint, form, body);
    CURLcode result = curl_easy_perform(post.curl.get());
    if (result != CURLE_OK) {
        throw_network_error(std::string("CURL error: ") +
                            curl_easy_strerror(result));
    }
    long http_code = 0;
    curl_easy_getinfo(post.curl.get(), CURLINFO_RESPONSE_CODE, &http_code);
    if (http_code != HTTP_OK) {
        throw_network_error("HTTP error " + std::to_string(http_code));
    }
    return body;
}

std::string url_encoded(const std::string& text) {
    std::ostringstream escaped;
    escaped.fill(URL_ESCAPE_FILL);
    escaped << std::hex;
    for (char c : text) {
        if (is_unreserved(c)) {
            escaped << c;
        } else if (c == ' ') {
            escaped << '+';
        } else {
            escaped << '%' << std::setw(URL_ESCAPE_WIDTH)
                    << int(static_cast<unsigned char>(c));
        }
    }
    return escaped.str();
}

}  // namespace ioc::gaia::tap
