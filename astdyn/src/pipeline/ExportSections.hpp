#pragma once
/// Pieces of an occelmnt event, filled one block of the format at a time.

#include <string>

#include "astdyn/pipeline/Export.hpp"

namespace astdyn::pipeline::export_sections {

/// What every block of one event needs: the candidate and its date.
struct EventContext {
    const Candidate& candidate;
    time::EpochTT t_tt;
    int year;
    int month;
    int day;
    double day_fraction;
};

/// Usable magnitude? Zero is what never-filled catalogue fields hold.
[[nodiscard]] bool is_usable_magnitude(double magnitude);

/// Star V and R (Johnson-Cousins) from Gaia G, BP, RP; B left absent.
void assign_star_magnitudes(const catalog::Star& star, OccultationEvent& ev);

/// Magnitude drops in V and R, when the magnitudes are known.
void assign_magnitude_drops(OccultationEvent& ev);

/// <Elements>: date and shadow-axis polynomial on the equator of date.
void fill_elements(OccultationEvent& ev, const EventContext& context);

/// <Earth> and <Star>.
void fill_earth_and_star(OccultationEvent& ev, const EventContext& context);

/// <Object> and <Orbit>.
void fill_object(OccultationEvent& ev, const EventContext& context,
                 const KeplerianElements& elements,
                 const AsteroidPhysics& body);

/// <Errors> and the reliability flags; the path error is measured in
/// @p shadow_width_km, as Occult4 does.
void fill_errors(OccultationEvent& ev, const EventContext& context,
                 double shadow_width_km);

/// <ID>: event id and the date the prediction was computed.
void fill_identity(OccultationEvent& ev, const EventContext& context);

}  // namespace astdyn::pipeline::export_sections
