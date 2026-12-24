# Collect all source files
file(GLOB_RECURSE ASTDYN_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/core/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/math/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/time/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/coordinates/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/orbit/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/io/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/utils/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/ephemeris/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/observations/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/propagation/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/orbit_determination/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/close_approach/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/astrometry/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/pipeline/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/engine/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/star/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/shape/*.cpp
)

file(GLOB CATALOG_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/catalog/*.cpp)
file(GLOB GAIA_SOURCES   ${CMAKE_CURRENT_SOURCE_DIR}/catalog/gaia/*.cpp)
list(APPEND ASTDYN_SOURCES ${CATALOG_SOURCES} ${GAIA_SOURCES})

# Add AstDynEngine to the library
list(APPEND ASTDYN_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/AstDynEngine.cpp)

# Create static library
add_library(astdyn STATIC ${ASTDYN_SOURCES})

# Create shared library (if enabled)
if(ASTDYN_BUILD_SHARED)
    add_library(astdyn_shared SHARED ${ASTDYN_SOURCES})
    set_target_properties(astdyn_shared PROPERTIES
        OUTPUT_NAME astdyn
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        PUBLIC_HEADER "${CMAKE_CURRENT_SOURCE_DIR}/../include/astdyn/AstDyn.hpp"
    )
endif()

# Set library properties for static library
set_target_properties(astdyn PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    PUBLIC_HEADER "${CMAKE_CURRENT_SOURCE_DIR}/../include/astdyn/AstDyn.hpp"
)

# Link dependencies for static library
target_link_libraries(astdyn
    PUBLIC
        Eigen3::Eigen
        Boost::filesystem
        Boost::program_options
        Boost::date_time
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
    PRIVATE
        CURL::libcurl
)

target_link_libraries(astdyn PRIVATE
    SQLite::SQLite3
    LibXml2::LibXml2
    ZLIB::ZLIB
)

if(OpenMP_FOUND)
    target_link_libraries(astdyn PUBLIC OpenMP::OpenMP_CXX)
endif()


# Include directories for static library
target_include_directories(astdyn
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
        $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

# Link dependencies for shared library (if built)
if(ASTDYN_BUILD_SHARED)
    target_link_libraries(astdyn_shared
        PUBLIC
            Eigen3::Eigen
            Boost::filesystem
            Boost::program_options
            Boost::date_time
            $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
        PRIVATE
            CURL::libcurl
    )

    target_link_libraries(astdyn_shared PRIVATE
        SQLite::SQLite3
        LibXml2::LibXml2
        ZLIB::ZLIB
    )
    
    if(OpenMP_FOUND)
        target_link_libraries(astdyn_shared PUBLIC OpenMP::OpenMP_CXX)
    endif()
    
    
    target_include_directories(astdyn_shared
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
            $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
            $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include>
            $<INSTALL_INTERFACE:include>
    )
endif()

# Install library
install(TARGETS astdyn
    EXPORT AstDynTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/astdyn
)

# Install export targets
install(EXPORT AstDynTargets
    FILE AstDynTargets.cmake
    NAMESPACE AstDyn::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/AstDyn
)

# ============================================================================
# Development programs: astdyn (orbit determination) and astdyn_convert
# (configuration converter). Built only with ASTDYN_BUILD_DEVELOPMENT_TOOLS
# and where their sources are present: the public distribution does not ship them.
# ============================================================================

if(ASTDYN_BUILD_DEVELOPMENT_TOOLS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/astdyn_main.cpp")
    add_executable(astdyn_program astdyn_main.cpp)
    target_link_libraries(astdyn_program PRIVATE astdyn)
    set_target_properties(astdyn_program PROPERTIES OUTPUT_NAME astdyn)
    add_executable(astdyn_convert astdyn_convert.cpp io/AstDynConfig.cpp)
    target_link_libraries(astdyn_convert PRIVATE astdyn)
    install(TARGETS astdyn_program astdyn_convert RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
