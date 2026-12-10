#pragma once
/**
 * @file Pipeline.hpp
 * @brief The occultation prediction pipeline of ioccultcalc, one call per phase.
 *
 * | Phase | Header              | Main calls                                           |
 * |-------|---------------------|------------------------------------------------------|
 * | 1     | Session.hpp         | Session, load_observatory_codes()                    |
 * | 2     | Inputs.hpp          | parse_asteroid_list(), parse_epoch_to_jd(), initialize_stars() |
 * | 3     | Orbit.hpp           | load_orbit_eq1(), load_orbit(), refine_orbit()       |
 * | 4     | AsteroidPhysics.hpp | read_asteroid_info(), resolve_asteroid_physics()     |
 * | 5     | BodySet.hpp         | BodySet::add_asteroid(), add_spk_body(), add_satellite() |
 * | 6     | Search.hpp          | find_occultations(), find_spk_system_occultations()  |
 * | 7     | Search.hpp          | apply_uncertainty(), read_covariance_file()          |
 * | 8     | Search.hpp          | filter_near_observer(), keep_star()                  |
 * | 9     | Search.hpp          | compute_shadow_path()                                |
 * | 10    | Export.hpp          | to_occult_event(), write_occelmnt_xml(), write_events_json(), write_map_svg() |
 *
 * tools/ioccultcalc.cpp is built on these calls only; docs/API_PIPELINE.md
 * walks through a complete off-line prediction.
 */

#include "astdyn/pipeline/Session.hpp"
#include "astdyn/pipeline/Inputs.hpp"
#include "astdyn/pipeline/Orbit.hpp"
#include "astdyn/pipeline/AsteroidPhysics.hpp"
#include "astdyn/pipeline/BodySet.hpp"
#include "astdyn/pipeline/Search.hpp"
#include "astdyn/pipeline/Export.hpp"
