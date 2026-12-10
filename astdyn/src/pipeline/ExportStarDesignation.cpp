#include <cmath>
#include <cstdio>

#include "ExportConstants.hpp"
#include "astdyn/pipeline/Export.hpp"

namespace astdyn::pipeline {
namespace {

using namespace occelmnt;

/// Sexagesimal value as printed: whole units, minutes, seconds.
struct Sexagesimal {
    int units;
    int minutes;
    double seconds;
};

Sexagesimal split_sexagesimal(double value) {
    const int units = static_cast<int>(value);
    const double minutes_f = (value - units) * SIXTY;
    const int minutes = static_cast<int>(minutes_f);
    return {units, minutes, (minutes_f - minutes) * SIXTY};
}

/// RA in hours: the hundredth of a second can round to 60, carried over.
Sexagesimal right_ascension_hms(double ra_hours) {
    double r = ra_hours;
    if (r < 0.0) r += HOURS_PER_DAY;
    Sexagesimal ra = split_sexagesimal(r);
    if (ra.seconds >= RA_SECONDS_ROUND_UP) {
        ra.seconds = 0.0;
        if (++ra.minutes == MINUTES_PER_HOUR) {
            ra.minutes = 0;
            if (++ra.units == HOURS_PER_TURN) ra.units = 0;
        }
    }
    return ra;
}

/// |Dec| in degrees; the tenth of an arcsecond is TRUNCATED toward zero.
Sexagesimal declination_dms(double abs_dec_deg) {
    Sexagesimal dec = split_sexagesimal(abs_dec_deg);
    if (dec.seconds >= DEC_SECONDS_ROUND_UP) {
        dec.seconds = 0.0;
        if (++dec.minutes == MINUTES_PER_HOUR) {
            dec.minutes = 0;
            ++dec.units;
        }
    }
    dec.seconds =
        std::floor(dec.seconds * DEC_SECONDS_DECIMALS) / DEC_SECONDS_DECIMALS;
    return dec;
}

}  // namespace

/// Denominazione posizionale Jhhmmss.ss+ddmmss.s a partire dalle coordinate.
///
/// Occult4 non memorizza il source_id di Gaia — il suo record e' di 42 byte e
/// contiene solo posizione, moti propri, magnitudini e incertezze — quindi
/// identifica le stelle per posizione. Un identificativo "Gaia DR3 <numero>"
/// non viene riconosciuto, e i suoi spazi rompono gli indirizzi che
/// OccultWatcher costruisce concatenandolo.
///
/// Convenzione verificata sul riferimento J175336.90-214720.9, ottenuto da
/// RA 17.89358196 h (36.895056 s) e Dec -21.78915475 deg (20.957100 arcsec):
/// l'ascensione retta ARROTONDA, la declinazione TRONCA verso lo zero.
/// Troncare la declinazione evita che un raffinamento di un centesimo di
/// arcsec faccia slittare il primo e cambi il nome della stella.
std::string positional_star_designation(double ra_ore, double dec_gradi) {
    const Sexagesimal ra = right_ascension_hms(ra_ore);
    const char segno = (dec_gradi < 0.0) ? '-' : '+';
    const Sexagesimal dec = declination_dms(std::abs(dec_gradi));
    char buf[TEXT_BUFFER_SIZE];
    std::snprintf(buf, sizeof(buf), "J%02d%02d%05.2f%c%02d%02d%04.1f", ra.units,
                  ra.minutes, ra.seconds, segno, dec.units, dec.minutes,
                  dec.seconds);
    return buf;
}

}  // namespace astdyn::pipeline
