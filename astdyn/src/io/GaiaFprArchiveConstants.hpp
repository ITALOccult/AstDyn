#pragma once
/// Fixed values of the Gaia FPR archive client.

namespace astdyn::io::gaia_fpr {

/// Synchronous TAP service of the Gaia archive (ESA).
inline constexpr const char* TAP_SYNC_URL =
    "https://gea.esac.esa.int/tap-server/tap/sync";

/// The archive can take minutes for an asteroid with a thousand records.
inline constexpr long DOWNLOAD_TIMEOUT_S = 300;

}  // namespace astdyn::io::gaia_fpr
