#ifndef ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP
#define ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP

// A few observatories of the MPC list, loaded by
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

/// Values of the MPC list (data.minorplanetcenter.net/api/obscodes) on
/// 2026-12-13. Spacecraft are not here: they have no coordinates.
inline const DefaultObservatory DEFAULT_OBSERVATORIES[] = {
    {"500", "Geocentric", 0.0, 0.0, 0.0},
    {"568", "Maunakea", 204.5278, 0.94171, 0.33725},
    {"G96", "University of Arizona Mt. Lemmon Survey",
     249.21128, 0.845107, 0.533611},
    {"F51", "Pan-STARRS 1, Haleakala", 203.74409, 0.936241, 0.351543},
    {"F52", "Pan-STARRS 2, Haleakala", 203.74409, 0.936239, 0.351545},
    {"691", "Steward Observatory, Kitt Peak-Spacewatch",
     248.39962, 0.849471, 0.526482},
    {"704", "Lincoln Laboratory ETS, New Mexico",
     253.34093, 0.831869, 0.553542},
    {"703", "University of Arizona Catalina Sky Survey",
     249.26736, 0.845311, 0.533211},
    {"T05", "ATLAS-HKO, Haleakala", 203.74299, 0.936236, 0.351547},
    {"T08", "ATLAS-MLO, Mauna Loa", 204.42395, 0.94329, 0.332467},
    {"T09", "Subaru Telescope, Maunakea", 204.52396, 0.941711, 0.337239},
    {"Y28", "OASI, Nova Itacuruba", 321.3126, 0.9884, -0.15179},
    {"W84", "Cerro Tololo-DECam", 289.19358, 0.865572, -0.499793},
    {"J04", "ESA Optical Ground Station, Tenerife",
     343.48818, 0.881471, 0.471466},
    {"474", "Mount John Observatory, Lake Tekapo",
     170.46496, 0.720773, -0.691079},
    {"A77", "Observatoire Chante-Perdrix, Dauban", 5.64693, 0.720583, 0.691196},
    {"413", "Siding Spring Observatory", 149.06608, 0.855595, -0.516262}};

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_DEFAULT_OBSERVATORIES_HPP
