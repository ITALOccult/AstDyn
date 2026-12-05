#include "ioccultcalc_bridge.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
int main(int argc, char** argv) {
    const char* bsp = argv[2]; ioc_configure_ephemeris(bsp);
    IOC_Elements el; ioc_parse_eq1(argv[1], &el);
    IOC_OccultationConfig cfg; ioc_default_occultation_config(&cfg);
    for (int k = 3; k < argc; ++k) {
        const double t = std::atof(argv[k]);
        IOC_State fixed; ioc_propagate(&el, t, &fixed);
        IOC_Elements prop; ioc_propagate_elements(&el, t, &cfg, bsp, &prop);
        IOC_State full; ioc_propagate(&prop, t, &full);   // a t: solo conversione elementi->stato
        const double km = 149597870.7 * std::sqrt(std::pow(fixed.x_au - full.x_au, 2) + std::pow(fixed.y_au - full.y_au, 2) + std::pow(fixed.z_au - full.z_au, 2));
        std::printf("MJD %.1f  ioc_propagate - ioc_propagate_elements = %.3f km\n", t, km);
    }
}
