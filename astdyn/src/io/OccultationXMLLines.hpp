/**
 * @file OccultationXMLLines.hpp
 * @brief The lines of an occelmnt <Event>, as Occult4 writes them.
 *
 * Field by field the layout and the decimals of Occult4's
 * OccultationElements.XML_Elements(): its reader parses most fields with
 * double.Parse, so an empty field is not "missing" but an exception.
 */
#ifndef ASTDYN_IO_OCCULTATION_XML_LINES_HPP
#define ASTDYN_IO_OCCULTATION_XML_LINES_HPP

#include "astdyn/astrometry/OccultationEvent.hpp"

#include <string>

namespace astdyn::io::occelmnt {

using astdyn::astrometry::OccultationEvent;

/// <Elements> line: source, duration, date and Besselian elements.
std::string elements_line(const OccultationEvent& event);
/// <Earth> line: sub-stellar and sub-solar points, JWST flag.
std::string earth_line(const OccultationEvent& event);
/// <Star> line, with Occult4's B/V/R magnitudes.
std::string star_line(const OccultationEvent& event);
/// <Object> line: the occulting body.
std::string object_line(const OccultationEvent& event);
/// <Orbit> line: low-precision elements for plotting.
std::string orbit_line(const OccultationEvent& event);
/// <Errors> line: path and ellipse uncertainties.
std::string errors_line(const OccultationEvent& event);
/// <StarQuality> line: AstDyn's verdict on the star and its reasons.
std::string star_quality_line(const OccultationEvent& event);
/// <ID> line: event id and prediction MJD.
std::string id_line(const OccultationEvent& event);

}  // namespace astdyn::io::occelmnt

#endif  // ASTDYN_IO_OCCULTATION_XML_LINES_HPP
