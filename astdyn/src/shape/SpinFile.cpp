#include "astdyn/shape/DamitFiles.hpp"

#include "MeshChecks.hpp"
#include "ShapeConstants.hpp"

#include <cmath>
#include <locale>

namespace astdyn::shape {

SpinState read_spin(std::istream& input, const std::string& source_name) {
    input.imbue(std::locale::classic());
    SpinState spin;
    input >> spin.pole_longitude_deg >> spin.pole_latitude_deg >>
        spin.period_h >> spin.reference_jd >> spin.phase_deg;
    if (input.fail()) throw malformed(source_name, "not a spin state");
    const bool is_possible = spin.period_h > 0.0 && spin.reference_jd > 0.0 &&
                             std::abs(spin.pole_latitude_deg) <=
                                 QUARTER_TURN_DEG;
    if (!is_possible) throw malformed(source_name, "impossible spin state");
    return spin;
}

}  // namespace astdyn::shape
