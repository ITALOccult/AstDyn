#pragma once
/// HTTP form POST to the Gaia archive.

#include <string>

namespace ioc::gaia::tap {

/// Where and how long to wait.
struct HttpEndpoint {
    std::string url;
    int timeout_seconds;
};

/// Body of a 200 answer to a form POST; GaiaException NETWORK_ERROR on a
/// transport failure or any other HTTP status. Refused in off-line mode.
std::string post_form(const HttpEndpoint& endpoint, const std::string& form);

/// application/x-www-form-urlencoded text: blanks become '+', characters
/// other than letters, digits and "-_.~" become %xx (lower-case hex).
std::string url_encoded(const std::string& text);

}  // namespace ioc::gaia::tap
