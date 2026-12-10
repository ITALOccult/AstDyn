#ifndef ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP
#define ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP

// Most common observatories (from MPC ObsCodes.txt), loaded by
// ObservatoryDatabase::loadDefaultObservatories. Table only, no functions.

namespace astdyn::observations {

/// One row of the built-in observatory table.
struct DefaultObservatory {
    const char* code;
    const char* name;
    double lon_deg;  // East longitude
    double rho_cos;
    double rho_sin;
};

inline const DefaultObservatory DEFAULT_OBSERVATORIES[] = {
    {"500", "Geocentric", 0.0, 0.0, 0.0},
    {"568", "Mauna Kea", 204.52833, 0.56497, 0.82400},
    {"G96", "Mt. Lemmon Survey", 249.20892, 0.77071, 0.63098},
    {"F51", "Pan-STARRS 1, Haleakala", 203.74417, 0.56916, 0.81996},
    {"F52", "Pan-STARRS 2, Haleakala", 203.74500, 0.56916, 0.81996},
    {"691", "Steward Observatory, Kitt Peak-Spacewatch", 248.39750, 0.76377,
     0.63852},
    {"704", "Lincoln Lab's ETS, New Mexico", 253.39583, 0.73907, 0.66984},
    {"703", "Catalina Sky Survey", 249.20611, 0.77071, 0.63098},
    {"C51", "WISE", 0.0, 0.0, 0.0},  // Space-based
    {"Y28", "Atlas-MLO, Mauna Loa", 204.41600, 0.56630, 0.82236},
    {"T09", "Atlas-HKO, Haleakala", 203.74583, 0.56916, 0.81996},
    {"W84", "Tenerife-ATLAS", 343.44167, 0.86090, 0.49633},
    {"J04", "Cape Town", 18.47750, 0.84537, -0.52923},
    {"474", "Siding Spring Observatory", 149.06611, 0.77014, -0.62868},
    {"A77", "Siding Spring-SSO", 149.07083, 0.77014, -0.62868},
    {"413", "Siding Spring Observatory-DSS", 149.10000, 0.77014, -0.62868}};

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP
