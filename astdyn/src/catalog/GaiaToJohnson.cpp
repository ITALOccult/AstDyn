#include "astdyn/catalog/GaiaToJohnson.hpp"

#include <array>
#include <cstddef>
#include "GaiaToJohnsonCoefficients.hpp"

namespace astdyn::catalog {
namespace {

using namespace gaia_to_johnson;

template <std::size_t N>
double polynomial(const std::array<double, N>& coeffs, double x) {
    double value = 0.0;
    for (std::size_t i = N; i-- > 0;) value = value * x + coeffs[i];
    return value;
}

}  // namespace

std::optional<double> johnson_v_from_gaia(double g_mag, double bp_rp_mag) {
    if (bp_rp_mag <= BP_RP_MIN_MAG || bp_rp_mag >= BP_RP_MAX_V_MAG)
        return std::nullopt;
    return g_mag - polynomial(G_MINUS_V_COEFFS, bp_rp_mag);
}

std::optional<double> cousins_r_from_gaia(double g_mag, double bp_rp_mag) {
    if (bp_rp_mag <= BP_RP_MIN_MAG || bp_rp_mag >= BP_RP_MAX_R_MAG)
        return std::nullopt;
    return g_mag - polynomial(G_MINUS_R_COEFFS, bp_rp_mag);
}

}  // namespace astdyn::catalog
