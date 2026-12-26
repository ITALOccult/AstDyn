#pragma once
/// Requests to the DAMIT site.

#include <optional>
#include <string>

namespace astdyn::shape {

/// The text at @p url, after a pause and with a few attempts; nullopt when
/// the site does not give it.
/// @throws std::runtime_error off line.
[[nodiscard]] std::optional<std::string> text_if_served(const std::string& url);

/// As text_if_served(), for a text that must be there: its absence is noted
/// as a failed download.
/// @throws std::runtime_error when it cannot be had, also off line.
[[nodiscard]] std::string downloaded_text(const std::string& url);

/// Writes @p text to @p path through a temporary file, so that an
/// interrupted run never leaves half a file in the local copy.
void store_text(const std::string& path, const std::string& text);

}  // namespace astdyn::shape
