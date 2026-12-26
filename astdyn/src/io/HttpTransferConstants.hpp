#pragma once
/// Fixed values of the HTTPS requests.

namespace astdyn::io {

/// The answers of a server that is down or overloaded (502, 503, 504): their
/// body is never the data, whatever the service.
inline constexpr long FIRST_UNAVAILABLE_STATUS = 502;
inline constexpr long LAST_UNAVAILABLE_STATUS = 504;

}  // namespace astdyn::io
