cmake_minimum_required(VERSION 3.22)
project(sbsearch)

# set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

find_package(Boost 1.81.0 REQUIRED COMPONENTS program_options json)
find_package(GSL REQUIRED)

# use, i.e. don't skip the full RPATH for the build tree
set(CMAKE_SKIP_BUILD_RPATH FALSE)

# when building, don't use the install RPATH already
# (but later on when installing)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)

set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")

# add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# the RPATH to be used when installing, but only if it's not a system directory
list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${CMAKE_INSTALL_PREFIX}/lib" isSystemDir)
if("${isSystemDir}" STREQUAL "-1")
    set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
endif("${isSystemDir}" STREQUAL "-1")

find_library(S2LIB NAME s2
    HINTS "${CMAKE_PREFIX_PATH}/lib"
)
if (NOT S2LIB)
    message(FATAL_ERROR "Cannot find libs2")
endif()
message(STATUS "Found libs2 (${S2LIB})")

find_path(S2INCLUDE NAME s2/s2polygon.h
    HINTS "${CMAKE_PREFIX_PATH}"
)
message(STATUS "Found s2 include directory (${S2INCLUDE})")

# Get gtest
include(FetchContent)
FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG        063de7e9578f82b369302001269680b4b1553359 # release-1.18.0
)
FetchContent_MakeAvailable(googletest)

include_directories(
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>"
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>"
    ${S2INCLUDE}
    ${PROJECT_BINARY_DIR}
    ${CMAKE_BINARY_DIR}
)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(Boost_FOUND)
  include_directories(${Boost_INCLUDE_DIRS})
endif()

# handy to avoid excessive warnings due to s2 version
add_definitions(-Wno-deprecated-declarations)

# compile to ephemeris.o rather than ephemeris.cc.o
# this will help gcov find the compiled files
set(CMAKE_CXX_OUTPUT_EXTENSION_REPLACE ON)

set(CONFIG_H "${CMAKE_CURRENT_BINARY_DIR}/sbsearch/config.h")

# add_custom_target(version
#     OUTPUT "${CONFIG_H}"
#     ${CMAKE_COMMAND} -D SRC=${CMAKE_SOURCE_DIR}/src/sbsearch/config.h.in
#                      -D DST=${CONFIG_H}
#                      -P ${CMAKE_SOURCE_DIR}/GenerateVersion.cmake
#     DEPENDS
#         ${CMAKE_CURRENT_SOURCE_DIR}/src/sbsearch/config.h.in
#         ${CMAKE_CURRENT_SOURCE_DIR}/GenerateVersion.cmake
#     VERBATIM
# )

include(${CMAKE_SOURCE_DIR}/GenerateVersion.cmake)

configure_file(
    ${CMAKE_SOURCE_DIR}/src/sbsearch/config.h.in
    ${CONFIG_H}
    @ONLY
)

add_library(sbsearch SHARED)

target_sources(sbsearch PRIVATE
    src/sbsearch/cli.cc
    src/sbsearch/csv.cc
    src/sbsearch/date.cc
    src/sbsearch/env.cc
    src/sbsearch/files.cc
    src/sbsearch/found.cc
    src/sbsearch/horizons.cc
    src/sbsearch/intersection.cc
    src/sbsearch/indexer.cc
    src/sbsearch/json.cc
    src/sbsearch/logging.cc
    src/sbsearch/moving_target.cc
    src/sbsearch/observation.cc
    src/sbsearch/observatory.cc
    src/sbsearch/orbital_elements.cc
    src/sbsearch/polygons.cc
    src/sbsearch/progress_widgets.cc
    src/sbsearch/query_info.cc
    src/sbsearch/table.cc
    src/sbsearch/vertices.cc
    src/sbsearch/ephemeris/ephemeris.cc
    src/sbsearch/ephemeris/extrapolate.cc
    src/sbsearch/ephemeris/interpolate.cc
    src/sbsearch/ephemeris/parallax_offset.cc
    src/sbsearch/ephemeris/split.cc
    src/sbsearch/ephemeris/safe_sampler.cc
    src/sbsearch/ephemeris/subsample.cc
    src/sbsearch/sbsdb/add.cc
    src/sbsearch/sbsdb/count.cc
    src/sbsearch/sbsdb/get.cc
    src/sbsearch/sbsdb/postgresql.cc
    src/sbsearch/sbsdb/remove.cc
    src/sbsearch/sbsdb/search.cc
    src/sbsearch/sbsdb/update.cc
    src/sbsearch/sbsdb/verify.cc
    src/sbsearch/sbsearch/add.cc
    src/sbsearch/sbsearch/fixed_target.cc
    src/sbsearch/sbsearch/index.cc
    src/sbsearch/sbsearch/moving_target.cc
    src/sbsearch/sbsearch/sbsearch.cc
    src/sbsearch/sbsearch/update.cc
    src/sbsearch/util/math.cc
    src/sbsearch/util/spherical.cc
    src/sbsearch/util/string.cc
    src/sofa/anp.c
    src/sofa/cal2jd.c
    src/sofa/dat.c
    src/sofa/era00.c
    src/sofa/d2tf.c
    src/sofa/jd2cal.c
    src/sofa/taiut1.c
    src/sofa/taiutc.c
    src/sofa/utctai.c
    src/sofa/utcut1.c
)

target_sources(sbsearch
    PUBLIC
    FILE_SET headers
    TYPE HEADERS
    BASE_DIRS
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
        "${CMAKE_CURRENT_BINARY_DIR}"
    FILES
        ${CONFIG_H}
        src/sbsearch/cli.h
        src/sbsearch/constants.h
        src/sbsearch/csv.h
        src/sbsearch/date.h
        src/sbsearch/env.h
        src/sbsearch/ephemeris/ephemeris.h
        src/sbsearch/ephemeris/extrapolate.h
        src/sbsearch/ephemeris/interpolate.h
        src/sbsearch/ephemeris/parallax_offset.h
        src/sbsearch/ephemeris/safe_sampler.h
        src/sbsearch/ephemeris/split.h
        src/sbsearch/ephemeris/subsample.h
        src/sbsearch/exceptions.h
        src/sbsearch/files.h
        src/sbsearch/found.h
        src/sbsearch/horizons.h
        src/sbsearch/indexer.h
        src/sbsearch/intersection.h
        src/sbsearch/json.h
        src/sbsearch/logging.h
        src/sbsearch/moving_target.h
        src/sbsearch/observation.h
        src/sbsearch/observatory.h
        src/sbsearch/orbital_elements.h
        src/sbsearch/polygons.h
        src/sbsearch/polyline.h
        src/sbsearch/progress_widgets.h
        src/sbsearch/query_info.h
        src/sbsearch/queue.h
        src/sbsearch/sbsdb/add.h
        src/sbsearch/sbsdb/count.h
        src/sbsearch/sbsdb/get.h
        src/sbsearch/sbsdb.h
        src/sbsearch/sbsdb/postgresql.h
        src/sbsearch/sbsdb/remove.h
        src/sbsearch/sbsdb/search.h
        src/sbsearch/sbsdb/update.h
        src/sbsearch/sbsdb/verify.h
        src/sbsearch/sbsearch.h
        src/sbsearch/sbsearch_testing.h
        src/sbsearch/table.h
        src/sbsearch/util/math.h
        src/sbsearch/util/optional.h
        src/sbsearch/util/spherical.h
        src/sbsearch/util/string.h
        src/sbsearch/vertices.h
)

set(SBSEARCHLIBS
    sbsearch
    Boost::program_options
    Boost::json
    GSL::gsl
    curl
    m
    ${S2LIB}
    sqlite3
    pq
    pqxx
)

add_executable(sbs-ephemeris
    src/sbs-ephemeris/add.cc
    src/sbs-ephemeris/arguments.cc
    src/sbs-ephemeris/clean_cache.cc
    src/sbs-ephemeris/get.cc
    src/sbs-ephemeris/interpolate.cc
    src/sbs-ephemeris/list.cc
    src/sbs-ephemeris/main.cc
    src/sbs-ephemeris/remove.cc
)
target_link_libraries(sbs-ephemeris
    ${SBSEARCHLIBS}
)

add_executable(sbs-configure
    src/sbs-configure/arguments.cc
    src/sbs-configure/main.cc
)
target_link_libraries(sbs-configure
    ${SBSEARCHLIBS}
)

add_executable(sbs-found
    src/sbs-found/arguments.cc
    src/sbs-found/filter_sources.cc
    src/sbs-found/list.cc
    src/sbs-found/main.cc
    src/sbs-found/remove.cc
    src/sbs-found/summarize.cc
)
target_link_libraries(sbs-found
    ${SBSEARCHLIBS}
)

add_executable(sbs-moving-target
    src/sbs-moving-target/add.cc
    src/sbs-moving-target/arguments.cc
    src/sbs-moving-target/list.cc
    src/sbs-moving-target/main.cc
    src/sbs-moving-target/remove.cc
    src/sbs-moving-target/summarize.cc
)
target_link_libraries(sbs-moving-target
    ${SBSEARCHLIBS}
)

add_executable(sbs-observation
    src/sbs-observation/add.cc
    src/sbs-observation/arguments.cc
    src/sbs-observation/main.cc
    src/sbs-observation/summarize.cc
)
target_link_libraries(sbs-observation
    ${SBSEARCHLIBS}
)

add_executable(sbs-observatory
    src/sbs-observatory/arguments.cc
    src/sbs-observatory/list.cc
    src/sbs-observatory/main.cc
)
target_link_libraries(sbs-observatory
    ${SBSEARCHLIBS}
)

add_executable(sbs-query
    src/sbs-query/arguments.cc
    src/sbs-query/fixed_target.cc
    src/sbs-query/main.cc
    src/sbs-query/moving_target.cc
    src/sbs-ephemeris/get.cc
    src/sbs-ephemeris/interpolate.cc
)
target_link_libraries(sbs-query
    ${SBSEARCHLIBS}
)

install(TARGETS
    sbsearch
    sbs-ephemeris
    sbs-configure
    sbs-found
    sbs-moving-target
    sbs-observation
    sbs-observatory
    sbs-query
)

install(TARGETS sbsearch FILE_SET headers)

################################################################
# test binaries
add_custom_target(tests
    DEPENDS
        sbs-test
        build_test_db
        query_test_db
        diagnostics
)

add_executable(sbs-test
    src/tests/csv_test.cc
    src/tests/date_test.cc
    src/tests/ephemeris_test.cc
    src/tests/files_test.cc
    src/tests/found_test.cc
    src/tests/horizons_test.cc
    src/tests/intersection_test.cc
    src/tests/indexer_test.cc
    src/tests/logging_test.cc
    src/tests/moving_target_test.cc
    src/tests/observation_test.cc
    src/tests/observatory_test.cc
    src/tests/orbital_elements_test.cc
    src/tests/polygons_test.cc
    src/tests/progress_widgets_test.cc
    src/tests/sbsearch_test.cc
    src/tests/test.cc
    src/tests/vertices_test.cc
    src/tests/sbsdb/ephemeris_io_test.cc
    src/tests/sbsdb/found_io_test.cc
    src/tests/sbsdb/indexer_options_io_test.cc
    src/tests/sbsdb/moving_target_io_test.cc
    src/tests/sbsdb/observations_io_test.cc
    src/tests/sbsdb/observatory_io_test.cc
    src/tests/sbsdb/postgresql_test.cc
    src/tests/sbsdb/search_test.cc
    src/tests/queue_test.cc
    src/tests/table_test.cc
    src/tests/util/math_test.cc
    src/tests/util/spherical_test.cc
    src/tests/util/string_test.cc
)
target_compile_options(sbs-test PUBLIC
    -g
    -O0
    # -Wall
    --coverage
)
target_link_libraries(sbs-test
    ${SBSEARCHLIBS}
    gtest
    gtest_main
    -lgcov
)

add_executable(build_test_db src/tests/build_test_db.cc)
target_link_libraries(build_test_db PUBLIC
    ${SBSEARCHLIBS}
)

add_executable(query_test_db src/tests/query_test_db.cc)
target_link_libraries(query_test_db PUBLIC
    ${SBSEARCHLIBS}
)

add_executable(diagnostics
    src/diagnostics.cc
)
target_link_libraries(diagnostics
    ${SBSEARCHLIBS}
)

set_target_properties(
    sbs-test build_test_db query_test_db diagnostics
    PROPERTIES
    EXCLUDE_FROM_ALL TRUE
)

############# Examples
add_custom_target(examples
    DEPENDS sbs-add-lsst
)

add_executable(sbs-add-lsst
    src/sbs-add-lsst.cc
    src/sofa/taiutc.c
)
target_link_libraries(sbs-add-lsst
    ${SBSEARCHLIBS}
)

set_target_properties(
    sbs-add-lsst
    PROPERTIES
    EXCLUDE_FROM_ALL TRUE
)

############# Coverage targets
# Based on https://dr-kino.github.io/2019/12/22/test-coverage-using-gtest-gcov-and-lcov/

set(OBJECT_DIR ${CMAKE_BINARY_DIR}/CMakeFiles/sbs-test.dir/src)

add_custom_target(gcov
    COMMAND mkdir -p gcoverage
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    DEPENDS sbs-test
)
add_custom_command(TARGET gcov
    COMMAND sbs-test
    COMMAND echo "=================== GCOV ===================="
    COMMAND gcov -b ${CMAKE_SOURCE_DIR}/src/*.cc -o ${OBJECT_DIR}
    COMMAND echo "-- Source diretories: ${CMAKE_SOURCE_DIR}/src/"
    COMMAND echo "-- Coverage files have been output to ${CMAKE_BINARY_DIR}/gcoverage"
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/gcoverage
)
add_dependencies(gcov sbs-test)

add_custom_target(lcov
    COMMAND mkdir -p lcoverage
    DEPENDS gcov
)
add_custom_command(TARGET lcov
    COMMAND echo "=================== LCOV ===================="
    COMMAND echo "-- Passing lcov tool under code coverage"
    COMMAND lcov --capture --directory ../ --output-file lcoverage/main_coverage.info
    COMMAND echo "-- Generating HTML output files"
    COMMAND genhtml lcoverage/main_coverage.info --output-directory lcoverage
)
set_property(DIRECTORY APPEND PROPERTY ADDITIONAL_MAKE_CLEAN_FILES gcoverage)

add_custom_target(cov-clean
    COMMAND ${CMAKE_MAKE_PROGRAM} clean
    COMMAND rm -f ${OBJECT_DIR}/*.gcno
    COMMAND rm -f ${OBJECT_DIR}/*.gcda
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Testing
enable_testing()
include(GoogleTest)
include(CTest)

gtest_discover_tests(sbs-test)