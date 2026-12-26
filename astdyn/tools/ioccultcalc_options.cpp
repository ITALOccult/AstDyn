#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

void add_search_options(po::options_description& desc) {
    desc.add_options()("help,h", "produce help message")(
        "version", "print the version and exit")(
        "conf", po::value<std::string>(),
        "JSON configuration file for AstDynEngine")(
        "asteroid", po::value<std::string>(),
        "asteroid designations (comma-separated, ranges like '1-100', or "
        "'@file')")("jd-start", po::value<double>(),
                    "start Julian Date for searching (TDB)")(
        "duration", po::value<double>()->default_value(DEFAULT_DURATION_DAYS),
        "search duration in days")(
        "mag", po::value<double>()->default_value(DEFAULT_MAG_LIMIT),
        "magnitude limit for stars");
}

void add_output_options(po::options_description& desc) {
    desc.add_options()("xml-output", po::value<std::string>(),
                       "save found occultations to XML")(
        "json-output", po::value<std::string>(),
        "save found occultations to native JSON")(
        "svg-output", po::value<std::string>(),
        "save world map with paths to SVG")(
        "only-observable", po::bool_switch()->default_value(false),
        "keep only events with a point of the central line where the Sun is "
        "below -12 deg and the star above 10 deg")(
        "kml", po::value<std::string>(),
        "save the shadow paths of all matches to KML (Google Earth)")(
        "out-dir", po::value<std::string>(),
        "base directory for all output files")(
        "prefix", po::value<std::string>()->default_value("occ"),
        "prefix for individual output files");
}

void add_site_options(po::options_description& desc) {
    desc.add_options()("lat", po::value<double>(),
                       "observer latitude (degrees) for regional search")(
        "lon", po::value<double>(),
        "observer longitude (degrees) for regional search")(
        "alt", po::value<double>()->default_value(0.0),
        "observer altitude (meters)")(
        "max-dist-km", po::value<double>(),
        "maximum distance from observer to shadow centerline [km]")(
        "min-duration", po::value<double>(),
        "minimum event duration [seconds]")("min-diameter", po::value<double>(),
                                            "minimum asteroid diameter [km]")(
        "bsp", po::value<std::string>(),
        "path to satellite ephemeris file (BSP)")(
        "system-ids", po::value<std::string>(),
        "comma-separated NAIF IDs for system bodies (e.g. 100,201)");
}

void add_uncertainty_and_map_options(po::options_description& desc) {
    desc.add_options()("covariance,c", po::value<std::string>(),
                       "path to orbital covariance file (.cor or .csv)")(
        "clones,n", po::value<int>()->default_value(0),
        "number of Monte Carlo clones to generate")(
        "zoom", po::value<double>()->default_value(1.0),
        "zoom level for SVG map")("map-lat", po::value<double>(),
                                  "center latitude for SVG map")(
        "map-lon", po::value<double>(), "center longitude for SVG map")(
        "max-ruwe", po::value<double>(), "maximum Gaia DR3 RUWE for stars")(
        "max-moon-phase", po::value<double>(),
        "maximum Moon phase [0.0 - 1.0]")(
        "min-moon-dist", po::value<double>(),
        "minimum angular distance from Moon [degrees]")(
        "max-shadow-dist", po::value<double>(),
        "maximum shadow search distance [km]");
}

void add_catalog_options(po::options_description& desc) {
    desc.add_options()("catalog",
                       po::value<std::string>()->default_value("gaia_dr3"),
                       "stellar catalog to use (gaia_dr3, legacy)")(
        "multibody", po::bool_switch()->default_value(false),
        "use high-precision multibody propagator for refinement")(
        "star-offset-mas", po::value<double>()->default_value(0.0),
        "apply RA offset to star in mas (e.g. for duplicity correction)")(
        "star", po::value<std::string>(),
        "Gaia source_id to keep, or a local CSV file of stars "
        "(gaia_source column names, optional diameter_mas, radius_flame or "
        "radius_gspphot "
        "for the star diameter) searched instead of the catalogue")(
        "asteroid-info", po::value<std::string>(),
        "local CSV with name, diameter and diameter_error "
        "per asteroid number (km)");
}

void add_offline_data_options(po::options_description& desc) {
    desc.add_options()("eq1", po::value<std::string>(),
                       "local AstDyS .eq1 orbit for the single --asteroid")(
        "elements-dir", po::value<std::string>(),
        "directory of <number>.eq1 orbits (same as objects.elements_dir)")(
        "ephemeris", po::value<std::string>(),
        "planetary ephemeris (JPL DE .bsp)")(
        "asteroid-ephemeris", po::value<std::string>(),
        "SPK of the perturbing asteroids (e.g. sb441-n16.bsp)")(
        "off-line-mode", po::bool_switch()->default_value(false),
        "never go online: any access to Horizons, the Gaia archive, AstDyS or "
        "MPC is an error, and so is a missing or unreadable .eq1 or Earth "
        "orientation file (ASTDYN_EOP_FILE)");
}

void add_mpc_options(po::options_description& desc) {
    desc.add_options()(
        "download-observations", po::value<std::string>(),
        "download the MPC observations of every --asteroid to "
        "<directory>/<id>.mpc (80 columns) and stop")(
        "observations-since", po::value<std::string>(),
        "with --download-observations: only those made since this date "
        "(YYYY-MM-DD)")(
        "update-observatories",
        po::value<std::string>()->implicit_value(OBSERVATORIES_FILE),
        "download the MPC observatory codes to this file (default "
        "~/.ioccultcalc/observatories/ObsCodes.txt) and stop")(
        "publish-orbits", po::value<std::string>(),
        "fit every --asteroid to its observations (diffcorr.*, "
        "objects.observations_dir) and write <directory>/<id>.eq1 with "
        "covariance, and a line in <id>.changelog; no search");
}

void add_star_analysis_options(po::options_description& desc) {
    desc.add_options()(
        "analyze-star", po::value<std::string>(),
        "analyse a star instead of searching: Gaia DR3 source_id or CSV of "
        "gaia_source columns; prints its place with every correction, "
        "diameter and quality; --json-output and --xml-output save it")(
        "epoch", po::value<double>(),
        "with --analyze-star: Julian Date (TDB) of the place")(
        "asteroid-distance", po::value<double>()->default_value(0.0),
        "with --analyze-star: geocentric distance of the asteroid (AU), for "
        "the star in km and the differential or occult deflection");
}

}  // namespace

po::options_description cli_options() {
    po::options_description desc(
        "ioccultcalc: AstDyn Occultation Tool CLI\nUsage: ioccultcalc "
        "--asteroid <num1,num2,start-end...> --jd-start <jd> --duration "
        "<days>");
    add_search_options(desc);
    add_output_options(desc);
    add_site_options(desc);
    add_uncertainty_and_map_options(desc);
    add_catalog_options(desc);
    add_offline_data_options(desc);
    add_mpc_options(desc);
    add_star_analysis_options(desc);
    add_fit_options(desc);
    add_shape_options(desc);
    return desc;
}

}  // namespace ioccultcalc
