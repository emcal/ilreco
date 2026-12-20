# The ilreco library target + install/export rules (find_package support).
add_library(ilreco ilreco.c)
add_library(ilreco::ilreco ALIAS ilreco)

# Reconstruction results are bit-identical across platforms only if the
# compiler cannot contract a*b+c into fused multiply-add (arm64 compilers do
# by default, x86 ones do not) — a last-ulp energy difference can flip the
# ordering of near-degenerate clusters. Pin contraction off.
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(ilreco PRIVATE -ffp-contract=off)
endif()

target_include_directories(ilreco PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}>
    $<INSTALL_INTERFACE:include>)
if(UNIX)
    target_link_libraries(ilreco PUBLIC m)
endif()
# position-independent code: the static library can then go into shared
# objects too (plugins, python extensions), also with compilers that do not
# build position-independent executables by default
set_target_properties(ilreco PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    PUBLIC_HEADER "ilreco.h;ilreco.hpp")

include(GNUInstallDirs)
set(ILRECO_INSTALL_DATADIR ${CMAKE_INSTALL_DATADIR}/ilreco)
# the shower-profile tables for a project that embeds ilreco
# (add_subdirectory / FetchContent); find_package sets the installed location
set(ilreco_DATA_DIR "${PROJECT_SOURCE_DIR}/data" CACHE INTERNAL
    "folder of the ilreco shower-profile tables prof_pwo.dat and prof_lg.dat")
install(TARGETS ilreco EXPORT ilrecoTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES ${PROJECT_SOURCE_DIR}/data/prof_pwo.dat
              ${PROJECT_SOURCE_DIR}/data/prof_lg.dat
        DESTINATION ${ILRECO_INSTALL_DATADIR})

install(EXPORT ilrecoTargets
    NAMESPACE ilreco::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ilreco)

include(CMakePackageConfigHelpers)
configure_package_config_file(
    ${CMAKE_CURRENT_LIST_DIR}/ilrecoConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/ilrecoConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ilreco
    PATH_VARS ILRECO_INSTALL_DATADIR)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/ilrecoConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/ilrecoConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/ilrecoConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ilreco)
