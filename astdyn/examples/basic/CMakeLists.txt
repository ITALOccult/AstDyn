# Basic examples (ASTDYN_BUILD_EXAMPLES=ON). Each one is described at the top of its source.
foreach(example_name IN ITEMS propagate_orbit astrometric_position fit_orbit predict_occultation)
    add_executable(${example_name} ${example_name}.cpp)
    target_link_libraries(${example_name} PRIVATE astdyn)
    set_target_properties(${example_name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endforeach()
