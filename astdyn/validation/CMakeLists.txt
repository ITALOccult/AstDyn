# Repeatable validation against frozen JPL Horizons, AstDyS, Gaia DR3 and OWC data.
# Run with validation/run_validation.py (see validation/README.md).
add_executable(astdyn_validation astdyn_validation.cpp)
target_link_libraries(astdyn_validation PRIVATE astdyn)
