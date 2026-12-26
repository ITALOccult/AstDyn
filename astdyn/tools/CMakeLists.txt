# ============================================================================
# AstDyn Tools
#
# Always built: ioccultcalc (occultation search) and bsp_info (SPK inspection);
# ioccultcalc_setup.py installs the external data they read.
# The research and development tools are built only with
# ASTDYN_BUILD_DEVELOPMENT_TOOLS=ON and only where their sources are present
# (the public distribution does not ship them).
# ============================================================================

if(POLICY CMP0167)
    cmake_policy(SET CMP0167 OLD)
endif()

find_package(Boost REQUIRED COMPONENTS program_options)

set(OCCULT_LIBS astdyn)
if(ASTDYN_BUILD_CATALOG)
    list(APPEND OCCULT_LIBS astdyn_catalog)
endif()

function(astdyn_add_tool tool_name)
    add_executable(${tool_name} ${tool_name}.cpp)
    target_link_libraries(${tool_name} PRIVATE ${OCCULT_LIBS} Boost::program_options)
    set_target_properties(${tool_name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin")
endfunction()

foreach(tool_name IN ITEMS ioccultcalc bsp_info satellite_band
        station_planner astdyn_weight_table)
    astdyn_add_tool(${tool_name})
endforeach()

target_sources(ioccultcalc PRIVATE ioccultcalc_options.cpp
    ioccultcalc_requests.cpp ioccultcalc_mpc.cpp ioccultcalc_bodies.cpp
    ioccultcalc_system.cpp ioccultcalc_fit.cpp
    ioccultcalc_outputs.cpp ioccultcalc_uncertainty.cpp ioccultcalc_star.cpp
    ioccultcalc_publish.cpp ioccultcalc_shapes.cpp)
target_sources(satellite_band PRIVATE satellite_band_event.cpp
    satellite_band_bands.cpp)
target_sources(station_planner PRIVATE station_planner_event.cpp
    station_planner_problem.cpp station_planner_solve.cpp
    station_planner_report.cpp station_planner_kml.cpp)

install(TARGETS ioccultcalc bsp_info satellite_band station_planner astdyn_weight_table RUNTIME DESTINATION bin)
install(PROGRAMS ioccultcalc_setup.py scarica_gaia_satelliti.py DESTINATION bin)
install(FILES gaia_satelliti_costanti.py ioccultcalc_setup_costanti.py
    ioccultcalc_setup_rete.py ioccultcalc_setup_dati.py
    ioccultcalc_setup_pacchetti.py DESTINATION bin)

if(ASTDYN_BUILD_DEVELOPMENT_TOOLS)
    set(DEVELOPMENT_TOOLS
        astdyn_trajectory_export astdyn_chebyshev_demo astdyn_multi_chebyshev_demo
        haumea_star_search haumea_prediction_test haumea_mapper haumea_system_integrator
        haumea_system_final haumea_baseline haumea_occult_finder namaka_mapper
        test_integrators_comparison)
    foreach(tool_name IN LISTS DEVELOPMENT_TOOLS)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${tool_name}.cpp")
            astdyn_add_tool(${tool_name})
        endif()
    endforeach()
endif()

# CLI test with real data: needs the ephemerides installed by ioccultcalc_setup.py,
# skipped (return code 77) where they are missing. Run through sh: Windows cannot
# start a .sh file itself (MSYS2 provides sh).
if(ASTDYN_BUILD_TESTS)
    add_test(NAME ioccultcalc_json_output_alone
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/json_output_alone.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/json_output_alone)
    add_test(NAME ioccultcalc_offline_star_without_colour
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/offline_star_without_colour.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/offline_star_without_colour)
    add_test(NAME ioccultcalc_offline_mpc_downloads
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/offline_mpc_downloads.sh
                     $<TARGET_FILE:ioccultcalc>
                     ${CMAKE_CURRENT_BINARY_DIR}/offline_mpc_downloads)
    add_test(NAME ioccultcalc_offline_eop_file
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/offline_eop_file.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/offline_eop_file)
    add_test(NAME ioccultcalc_fit_failed_exit_code
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/fit_failed_exit_code.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/fit_failed_exit_code)
    add_test(NAME ioccultcalc_failed_downloads_exit_code
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/failed_downloads_exit_code.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/failed_downloads_exit_code)
    add_test(NAME ioccultcalc_version
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/version.sh
                     $<TARGET_FILE:ioccultcalc> ${PROJECT_VERSION})
    add_test(NAME ioccultcalc_gaia_target_diameter
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/../tests/cli/gaia_target_diameter.sh
                     $<TARGET_FILE:ioccultcalc> ${CMAKE_CURRENT_SOURCE_DIR}/..
                     ${CMAKE_CURRENT_BINARY_DIR}/gaia_target_diameter)
    set_tests_properties(ioccultcalc_json_output_alone ioccultcalc_offline_star_without_colour
                         ioccultcalc_fit_failed_exit_code
                         ioccultcalc_failed_downloads_exit_code
                         ioccultcalc_gaia_target_diameter
                         PROPERTIES SKIP_RETURN_CODE 77)
endif()
