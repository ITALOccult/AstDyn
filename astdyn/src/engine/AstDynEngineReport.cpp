/**
 * @file AstDynEngineReport.cpp
 * @brief AstDynEngine: orbit and residual summaries, orbit export.
 */
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/AstDynEngineDefaults.hpp"

#include <nlohmann/json.hpp>

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace astdyn {

namespace {

using EclipticElements = physics::KeplerianStateTyped<core::ECLIPJ2000>;

void write_json_orbit(std::ostream& out, const EclipticElements& o) {
    nlohmann::json j;
    j["frame"] = "ECLIPJ2000";
    j["epoch_mjd_tdb"] = o.epoch.mjd();
    j["elements"] = {
        {"a_au", o.a.to_au()},           {"e", o.e},
        {"i_deg", o.i.to_deg()},         {"node_deg", o.node.to_deg()},
        {"omega_deg", o.omega.to_deg()}, {"M_deg", o.M.to_deg()}};
    j["gm_au3_d2"] = o.gm.to_au3_d2();
    out << j.dump(engine_defaults::JSON_INDENT) << "\n";
}

void write_text_orbit(std::ostream& out, const EclipticElements& o) {
    out << std::fixed << std::setprecision(engine_defaults::EXPORT_DIGITS);
    out << "# AstDyn Orbit Export\n";
    out << "# Frame: ECLIPJ2000\n";
    out << "# Epoch [MJD TDB]  = " << o.epoch.mjd() << "\n";
    out << "a [AU]             = " << o.a.to_au() << "\n";
    out << "e                  = " << o.e << "\n";
    out << "i [deg]            = " << o.i.to_deg() << "\n";
    out << "node [deg]         = " << o.node.to_deg() << "\n";
    out << "omega [deg]        = " << o.omega.to_deg() << "\n";
    out << "M [deg]            = " << o.M.to_deg() << "\n";
    out << "GM [AU^3/day^2]    = " << o.gm.to_au3_d2() << "\n";
}

}  // namespace

void AstDynEngine::print_orbit_summary(std::ostream& os) const {
    os << "Orbit Summary (Ecliptic J2000):\n";
    os << "  Epoch: " << current_orbit_.epoch.mjd() << " MJD TDB\n";
    os << "  a: " << current_orbit_.a.to_au() << " AU\n";
    os << "  e: " << current_orbit_.e << "\n";
    os << "  i: " << current_orbit_.i.to_deg() << " deg\n";
}

void AstDynEngine::print_residuals_summary(std::ostream& os) const {
    os << "Residuals Summary:\n";
    os << "  RMS RA: " << last_result_.rms_ra << " arcsec\n";
    os << "  RMS Dec: " << last_result_.rms_dec << " arcsec\n";
}

void AstDynEngine::export_orbit(const std::string& filename,
                                const std::string& format) {
    if (!has_orbit_) throw std::runtime_error("No orbit available to export");
    if (filename.empty())
        throw std::runtime_error("export_orbit: filename cannot be empty");
    std::ofstream out(filename);
    if (!out.is_open())
        throw std::runtime_error(
            "export_orbit: cannot open file for writing: " + filename);
    if (format == "json")
        write_json_orbit(out, current_orbit_);
    else
        write_text_orbit(out, current_orbit_);
}

}  // namespace astdyn
