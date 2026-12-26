#pragma once
/**
 * @file HttpTransfer.hpp
 * @brief The last step of every HTTPS request of the library: the
 *        certificates it trusts, and what is said when it fails.
 */

#include <curl/curl.h>

#include <optional>
#include <string>

namespace astdyn::io {

/**
 * @brief Runs the request prepared in @p curl.
 *
 * On Windows the certificates of the system are trusted besides those of
 * libcurl: its ca-bundle.crt exists only where MSYS2 is installed.
 * @return why it failed, a server not available included; nullopt when the
 *         answer arrived.
 */
[[nodiscard]] std::optional<std::string> transfer_failure(CURL* curl);

/// As transfer_failure(), with the failure noted as one of @p service
/// (note_failed_download()). @return whether the answer arrived.
[[nodiscard]] bool is_transferred(CURL* curl, const std::string& service);

}  // namespace astdyn::io
