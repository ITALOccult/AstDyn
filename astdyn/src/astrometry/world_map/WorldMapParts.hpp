// Index of the world map data parts, in drawing order.
#pragma once

#include <array>
#include <span>
#include <string_view>

#include "Coastlines01.hpp"
#include "Coastlines02.hpp"
#include "Coastlines03.hpp"
#include "Coastlines04.hpp"
#include "Coastlines05.hpp"
#include "Coastlines06.hpp"
#include "Coastlines07.hpp"
#include "Coastlines08.hpp"
#include "Coastlines09.hpp"
#include "Coastlines10.hpp"
#include "Coastlines11.hpp"
#include "Coastlines12.hpp"
#include "Coastlines13.hpp"
#include "Coastlines14.hpp"
#include "Coastlines15.hpp"
#include "Coastlines16.hpp"
#include "Coastlines17.hpp"
#include "Coastlines18.hpp"
#include "Coastlines19.hpp"
#include "Coastlines20.hpp"
#include "Coastlines21.hpp"
#include "Coastlines22.hpp"
#include "Coastlines23.hpp"
#include "Coastlines24.hpp"
#include "Coastlines25.hpp"
#include "Coastlines26.hpp"
#include "Borders01.hpp"
#include "Borders02.hpp"
#include "Borders03.hpp"
#include "Borders04.hpp"
#include "Borders05.hpp"
#include "Borders06.hpp"

namespace astdyn::astrometry::world_map {

using PathPart = std::span<const std::string_view>;

// Every path starts with a move-to command; other pieces continue it.
inline constexpr std::string_view PATH_START = "M ";

inline constexpr std::array COASTLINE_PARTS{
    PathPart{COASTLINES_01},
    PathPart{COASTLINES_02},
    PathPart{COASTLINES_03},
    PathPart{COASTLINES_04},
    PathPart{COASTLINES_05},
    PathPart{COASTLINES_06},
    PathPart{COASTLINES_07},
    PathPart{COASTLINES_08},
    PathPart{COASTLINES_09},
    PathPart{COASTLINES_10},
    PathPart{COASTLINES_11},
    PathPart{COASTLINES_12},
    PathPart{COASTLINES_13},
    PathPart{COASTLINES_14},
    PathPart{COASTLINES_15},
    PathPart{COASTLINES_16},
    PathPart{COASTLINES_17},
    PathPart{COASTLINES_18},
    PathPart{COASTLINES_19},
    PathPart{COASTLINES_20},
    PathPart{COASTLINES_21},
    PathPart{COASTLINES_22},
    PathPart{COASTLINES_23},
    PathPart{COASTLINES_24},
    PathPart{COASTLINES_25},
    PathPart{COASTLINES_26}};

inline constexpr std::array BORDER_PARTS{
    PathPart{BORDERS_01},
    PathPart{BORDERS_02},
    PathPart{BORDERS_03},
    PathPart{BORDERS_04},
    PathPart{BORDERS_05},
    PathPart{BORDERS_06}};

} // namespace astdyn::astrometry::world_map
