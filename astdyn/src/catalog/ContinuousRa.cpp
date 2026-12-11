#include "ContinuousRa.hpp"

#include "CatalogIntegrationConstants.hpp"

namespace astdyn::catalog::integration {

void make_ra_continuous(std::vector<double>& ra_deg) {
    for (std::size_t i = 1; i < ra_deg.size(); ++i) {
        while (ra_deg[i] - ra_deg[i - 1] > HALF_TURN_DEG)
            ra_deg[i] -= FULL_TURN_DEG;
        while (ra_deg[i] - ra_deg[i - 1] < -HALF_TURN_DEG)
            ra_deg[i] += FULL_TURN_DEG;
    }
}

}  // namespace astdyn::catalog::integration
