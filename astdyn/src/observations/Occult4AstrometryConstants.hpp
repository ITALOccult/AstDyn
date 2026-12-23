#pragma once
/// Fields of the Asteroid~Observations.xml of Occult4 (format 2.15).

#include <cstddef>

namespace astdyn::observations::occult4 {

// <Star>
inline constexpr std::size_t STAR_RA_HOURS = 4;
inline constexpr std::size_t STAR_DEC_DEG = 5;
inline constexpr std::size_t STAR_RA_SIGMA_MAS = 6;
inline constexpr std::size_t STAR_DEC_SIGMA_MAS = 7;
// <ReferenceTime>
inline constexpr std::size_t REFERENCE_YEAR = 0;
inline constexpr std::size_t REFERENCE_MONTH = 1;
inline constexpr std::size_t REFERENCE_DAY = 2;
inline constexpr std::size_t REFERENCE_HOUR = 3;
// <MainBody>
inline constexpr std::size_t BODY_DRA_COSDEC_ARCSEC = 3;
inline constexpr std::size_t BODY_DDEC_ARCSEC = 4;
inline constexpr std::size_t BODY_RA_SIGMA_ARCSEC = 5;
inline constexpr std::size_t BODY_DEC_SIGMA_ARCSEC = 6;
inline constexpr std::size_t BODY_CHORDS = 8;
inline constexpr std::size_t BODY_UNSEEN_PRIMARY = 9;
// <MainAtConjunction>: 1-sigma ellipse; the position angle is that of the
// asteroid from the star, across the path
inline constexpr std::size_t CONJUNCTION_ALONG_SIGMA_MAS = 7;
inline constexpr std::size_t CONJUNCTION_ACROSS_SIGMA_MAS = 9;
inline constexpr std::size_t CONJUNCTION_ANGLE_DEG = 10;
// <EllipticFit>: quality 5 (short event) and 6 (one star of a double)
inline constexpr std::size_t FIT_QUALITY = 5;
inline constexpr int QUALITY_SHORT_EVENT = 5;
inline constexpr int QUALITY_ONE_STAR_OF_DOUBLE = 6;

/// MPC catalogue letter of Gaia DR3, which no debiasing corrects.
inline constexpr char GAIA_DR3_CATALOG = 'V';

/// A site's record of an event and its geocentric one are this close.
inline constexpr double SAME_EVENT_DAYS = 10.0 / 1440.0;

inline constexpr double DEG_PER_HOUR = 15.0;
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double MAS_PER_ARCSEC = 1000.0;
inline constexpr double ARCSEC_PER_DEG = 3600.0;

}  // namespace astdyn::observations::occult4
