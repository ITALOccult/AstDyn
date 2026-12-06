/**
 * @file gaia_query.cpp
 * @brief CLI to query a local Gaia DR3 catalog built by build_gaia_catalog.py
 *
 * Usage:
 *   gaia_query <catalog_dir> cone <ra_deg> <dec_deg> <radius_deg> [max_mag]
 *   gaia_query <catalog_dir> star <source_id>
 */

#include "gaia_local_catalog.h"
#include <cstdio>
#include <cstdlib>
#include <iostream>

using namespace gaia_local_catalog;

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage:\n"
                  << "  " << argv[0] << " <catalog_dir> cone <ra_deg> <dec_deg> <radius_deg> [max_mag]\n"
                  << "  " << argv[0] << " <catalog_dir> star <source_id>\n";
        return 1;
    }
    GaiaLocalCatalog cat;
    if (!cat.open(argv[1])) {
        std::cerr << "Cannot open catalog at " << argv[1] << "\n";
        return 1;
    }
    std::string mode = argv[2];
    if (mode == "cone") {
        if (argc < 6) { std::cerr << "missing args\n"; return 1; }
        double ra = std::atof(argv[3]);
        double dec = std::atof(argv[4]);
        double radius = std::atof(argv[5]);
        double max_mag = (argc >= 7) ? std::atof(argv[6]) : 99.0;
        auto res = cat.queryCone(ra, dec, radius, max_mag);
        std::printf("tiles=%zu results=%zu\n", cat.tiles().size(), res.size());
        for (const auto& r : res) {
            const auto& s = r.record;
            std::printf("%lld ra=%.7f dec=%.7f G=%.3f BP=%.3f RP=%.3f "
                        "plx=%.3f pmra=%.3f pmdec=%.3f rv=%.2f ruwe=%.3f sep=%.3f\"\n",
                        (long long)s.source_id, s.ra_deg, s.dec_deg,
                        s.phot_g_mean_mag, s.phot_bp_mean_mag, s.phot_rp_mean_mag,
                        s.parallax_mas, s.pmra_mas_yr, s.pmdec_mas_yr,
                        s.radial_velocity_kms, s.ruwe, r.separation_arcsec);
        }
    } else if (mode == "star") {
        int64_t sid = std::atoll(argv[3]);
        GaiaLocalRecord rec;
        if (cat.querySource(sid, rec)) {
            std::printf("%lld ra=%.7f dec=%.7f G=%.3f plx=%.3f pmra=%.3f pmdec=%.3f\n",
                        (long long)rec.source_id, rec.ra_deg, rec.dec_deg,
                        rec.phot_g_mean_mag, rec.parallax_mas, rec.pmra_mas_yr, rec.pmdec_mas_yr);
        } else {
            std::cerr << "source not found\n";
            return 1;
        }
    } else {
        std::cerr << "unknown mode\n";
        return 1;
    }
    return 0;
}
