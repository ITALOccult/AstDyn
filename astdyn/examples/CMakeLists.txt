cmake_minimum_required(VERSION 3.15)

# Example: Basic usage of AstDyn constants and types
add_executable(example_basic basic_usage.cpp)
target_link_libraries(example_basic PRIVATE astdyn)

# Example: Coordinate systems and reference frame transformations
# add_executable(example_coordinates coordinates_example.cpp)
# target_link_libraries(example_coordinates PRIVATE astdyn)

# Example: Planetary ephemeris calculations
# add_executable(example_ephemeris ephemeris_example.cpp)
# target_link_libraries(example_ephemeris PRIVATE astdyn)

# Example: Propagation methods benchmark
# add_executable(propagation_benchmark propagation_benchmark.cpp)
# target_link_libraries(propagation_benchmark PRIVATE astdyn)

# Example: Propagation diagnostic tool
# add_executable(propagation_diagnostic propagation_diagnostic.cpp)
# target_link_libraries(propagation_diagnostic PRIVATE astdyn)

# Example: AstDyS orbit fitter - simple workflow
# add_executable(example_astdys_fitter example_astdys_fitter.cpp)
# target_link_libraries(example_astdys_fitter PRIVATE astdyn)

# Example: Simple Pompeja orbit fitting
# add_executable(simple_pompeja_fit simple_pompeja_fit.cpp)
# target_link_libraries(simple_pompeja_fit PRIVATE astdyn)

# Fitorb API Demo
add_executable(fitorb_api_demo fitorb_api_demo.cpp)
target_link_libraries(fitorb_api_demo PRIVATE astdyn)

# Covariance propagation minimal test (no external ephemeris required)
add_executable(test_covariance test_covariance.cpp)
target_link_libraries(test_covariance PRIVATE astdyn)

# ClosestApproachFinder minimal test (synthetic segment, no external data)
add_executable(test_closest_approach test_closest_approach.cpp)
target_link_libraries(test_closest_approach PRIVATE astdyn)

# Kahan compensated summation: accuracy test + 1-year energy conservation
add_executable(test_kahan_energy test_kahan_energy.cpp)
target_link_libraries(test_kahan_energy PRIVATE astdyn)

# Example: Configurable parsers system
# add_executable(example_configurable_parsers example_configurable_parsers.cpp)
# target_link_libraries(example_configurable_parsers PRIVATE astdyn)

# Example: Propagate 79148 for verification
# add_executable(propagate_79148 propagate_79148.cpp)
# target_link_libraries(propagate_79148 PRIVATE astdyn)

# Example: Generic propagation example for specific test case
# add_executable(propagation_example propagation_example.cpp)
# target_link_libraries(propagation_example PRIVATE astdyn)

# add_executable(fitting_comparison_34713 fitting_comparison_34713.cpp)
# target_link_libraries(fitting_comparison_34713 PRIVATE astdyn)

# JPL Horizons API Query Example
# add_executable(horizons_query horizons_query.cpp)
# target_link_libraries(horizons_query PRIVATE astdyn)

# Test asteroid 79518 for specific date
# add_executable(test_79518 test_79518.cpp)
# target_link_libraries(test_79518 PRIVATE astdyn)

# Gaia Occultation Search Test
# add_executable(gaia_occultation_test gaia_occultation_test.cpp)
# target_link_libraries(gaia_occultation_test PRIVATE astdyn Eigen3::Eigen)

# add_executable(full_od_workflow full_od_workflow.cpp)
# target_link_libraries(full_od_workflow PRIVATE astdyn Eigen3::Eigen)

# add_executable(critical_validation critical_validation.cpp)
# target_link_libraries(critical_validation PRIVATE astdyn Eigen3::Eigen)

add_executable(debug_hzn debug_hzn.cpp)
target_link_libraries(debug_hzn PRIVATE astdyn CURL::libcurl)

# add_executable(debug_engine debug_engine.cpp)
# target_link_libraries(debug_engine PRIVATE astdyn curl Eigen3::Eigen)

add_executable(scientific_validation scientific_validation.cpp)
target_link_libraries(scientific_validation PRIVATE astdyn Eigen3::Eigen CURL::libcurl)

# AAS Propagation Demo
# add_executable(aas_propagation_demo aas_propagation_demo.cpp)
# target_link_libraries(aas_propagation_demo PRIVATE astdyn Eigen3::Eigen)

# AAS vs SABA4 vs RKF78 integrator benchmark suite
add_executable(benchmark_integrators benchmark_integrators.cpp)
target_link_libraries(benchmark_integrators PRIVATE astdyn Eigen3::Eigen CURL::libcurl)

# Long-term benchmark: 12 asteroids × 3 integrators × 6 tests
add_executable(benchmark_long_term benchmark_long_term.cpp)
target_link_libraries(benchmark_long_term PRIVATE astdyn Eigen3::Eigen CURL::libcurl)

# IAS15/REBOUND Comparison Benchmarks
add_executable(benchmark_short_term benchmark_short_term.cpp)
target_link_libraries(benchmark_short_term PRIVATE astdyn Eigen3::Eigen CURL::libcurl)

add_executable(benchmark_long_term_v2 benchmark_long_term_v2.cpp)
target_link_libraries(benchmark_long_term_v2 PRIVATE astdyn Eigen3::Eigen CURL::libcurl)

# SABA4 Reversibility Test
add_executable(test_reversibility_saba4 test_reversibility_saba4.cpp)
target_link_libraries(test_reversibility_saba4 PRIVATE astdyn)

# Install examples (optional)
install(TARGETS example_basic
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}/examples
)


add_executable(test_fit_bk290 test_fit_bk290.cpp)
target_link_libraries(test_fit_bk290 PRIVATE astdyn)

add_executable(test_validate_integrators test_validate_integrators.cpp)
target_link_libraries(test_validate_integrators PRIVATE astdyn)

add_executable(test_batch_vs_single test_batch_vs_single.cpp)
target_link_libraries(test_batch_vs_single PRIVATE astdyn)

add_executable(test_jacobian test_jacobian.cpp)
target_link_libraries(test_jacobian PRIVATE astdyn)

add_executable(test_interp_error test_interp_error.cpp)
target_link_libraries(test_interp_error PRIVATE astdyn)

add_executable(test_residui_vs_astdys test_residui_vs_astdys.cpp)
target_link_libraries(test_residui_vs_astdys PRIVATE astdyn)

add_executable(test_earth_vel test_earth_vel.cpp)
target_link_libraries(test_earth_vel PRIVATE astdyn)

add_executable(test_residui_generic test_residui_generic.cpp)
target_link_libraries(test_residui_generic PRIVATE astdyn)

add_executable(test_greenwich test_greenwich.cpp)
target_link_libraries(test_greenwich PRIVATE astdyn)

add_executable(test_integrators_bench test_integrators_bench.cpp)
target_link_libraries(test_integrators_bench PRIVATE astdyn)

add_executable(test_covarianza test_covarianza.cpp)
target_link_libraries(test_covarianza PRIVATE astdyn)

add_executable(test_fit_generic test_fit_generic.cpp)
target_link_libraries(test_fit_generic PRIVATE astdyn)

add_executable(test_orbita_mutua test_orbita_mutua.cpp)
target_link_libraries(test_orbita_mutua PRIVATE astdyn)

add_executable(test_satellite test_satellite.cpp)
target_link_libraries(test_satellite PRIVATE astdyn)

add_executable(test_separazione test_separazione.cpp)
target_link_libraries(test_separazione PRIVATE astdyn)

add_executable(test_curvatura_ombra test_curvatura_ombra.cpp)
target_link_libraries(test_curvatura_ombra PRIVATE astdyn)

add_executable(test_posizione test_posizione.cpp)
target_link_libraries(test_posizione PRIVATE astdyn)

add_executable(test_occultazione test_occultazione.cpp)
target_link_libraries(test_occultazione PRIVATE astdyn)

add_executable(test_terra test_terra.cpp)
target_link_libraries(test_terra PRIVATE astdyn)

add_executable(test_marte test_marte.cpp)
target_link_libraries(test_marte PRIVATE astdyn)
