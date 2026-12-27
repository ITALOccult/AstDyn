cmake_minimum_required(VERSION 3.15)

# Unified AstDyn Unit Tests
add_executable(astdyn_unit_tests
    test_constants.cpp
    test_types.cpp
    test_time.cpp
    test_utils.cpp
    test_coordinates.cpp
    test_reference_frames.cpp
    test_jacobians.cpp
    test_propagation.cpp
    test_astdyn_engine.cpp
    test_rigorous_validation.cpp
    test_integrator_comparative.cpp
    test_occultation.cpp
    test_occelmnt_occult4.cpp
    test_gaia_to_johnson.cpp
    test_riduzione_osservazioni.cpp
    test_asteroid_perturbations.cpp
    test_kepler_solver.cpp
    test_stt.cpp
    test_nbody_frame.cpp
    test_force_field_gradient.cpp
    test_force_field_jacobian.cpp
    test_stm_integrators.cpp
    test_frame_types.cpp
    test_external_validation.cpp
    test_light_deflection.cpp
    test_deflection_model.cpp
    test_horizons_client.cpp
    test_eq1_parser.cpp
    test_perturber_selection.cpp
    test_planet_switches.cpp
    test_saba4_default.cpp
    test_residual_analysis.cpp
    test_occultation_filters.cpp
    test_path_visibility.cpp
    test_dut1.cpp
    test_eop_file.cpp
    test_rwo_parser.cpp
    test_mpc_reader.cpp
    test_mpc_records.cpp
    test_mpc_client.cpp
    test_reported_uncertainties.cpp
    test_station_weight_table.cpp
    test_night_weighting.cpp
    test_group_weighting.cpp
    test_jackknife_covariance.cpp
    test_tess_sector_bias.cpp
    test_catalog_debiasing.cpp
    test_veres_weights.cpp
    test_fit_profile.cpp
    test_astdys_orbit_fitter.cpp
    test_nongravitational.cpp
    test_celestial_to_terrestrial_erfa.cpp
    test_offline_inputs.cpp
    test_star_diameter.cpp
    test_star_analysis.cpp
    test_gaia_fpr_missing.cpp
    test_failed_downloads.cpp
    test_orbit_publication.cpp
    test_rwo_version3.cpp
    test_occult4_astrometry.cpp
    test_pipeline.cpp
    test_shape_models.cpp
    test_satellite_search_region.cpp
    test_station_plan.cpp
    test_shadow_track.cpp
    test_multibody_propagator.cpp
    test_spk_chebyshev.cpp
    test_occultation_naming.cpp
    test_configurator_integrator.cpp
    test_orbfit_api.cpp
    test_gaia_sqlite_catalog.cpp
    test_mag18_catalog_v2.cpp
    test_multifile_catalog_v2.cpp
    test_gaia_tap_timeout.cpp
    test_gaia_archive_failures.cpp
    test_chebyshev_ra_seam.cpp
    test_unified_corridor_seam.cpp
    test_unified_compressed_v1.cpp
    test_unified_statistics.cpp
    test_unified_online_settings.cpp
    test_spk_types_13_21.cpp
    test_spk_record_blocks.cpp
    test_gaia_rate_limiter.cpp
    test_residual_deflection.cpp
    test_gaia_light_deflection.cpp
    test_gaia_photocentre.cpp
    test_gaia_target_diameter.cpp
    test_moid.cpp
    test_close_approach.cpp
    test_gauss_iod.cpp
    test_gooding_iod.cpp
    test_deprecated_api.cpp
)

target_link_libraries(astdyn_unit_tests
    PRIVATE
        astdyn
        GTest::gtest
        GTest::gtest_main
        SQLite::SQLite3
)
target_compile_definitions(astdyn_unit_tests PRIVATE ASTDYN_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")
if(ASTDYN_BUILD_CATALOG)
    target_link_libraries(astdyn_unit_tests PRIVATE astdyn_catalog)
endif()

# Il listing dei test supera i 5 s predefiniti su macchine cariche o lente:
# senza margine CMake cancella l'eseguibile appena compilato.
gtest_discover_tests(astdyn_unit_tests DISCOVERY_TIMEOUT 120)

# Development tool, built only with the development tools and where its source is present.
if(ASTDYN_BUILD_DEVELOPMENT_TOOLS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../tools/fetch_horizons_vectors.cpp")
    add_executable(fetch_horizons_vectors ../tools/fetch_horizons_vectors.cpp)
    target_link_libraries(fetch_horizons_vectors PRIVATE astdyn CURL::libcurl)
endif()
