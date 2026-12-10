cmake_minimum_required(VERSION 3.26)
project(Testing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(SOURCE_FILES
    main.cpp
    compare_traces.cpp
    test_test.cpp)

enable_testing()

# Boost is found in the top-level CMakeLists.txt so that the tests use the same
# Boost as the seismic_forward executable.
include_directories(${CMAKE_CURRENT_SOURCE_DIR} ${Boost_INCLUDE_DIRS})

add_executable(test_seismic_forward ${SOURCE_FILES})
target_link_libraries(test_seismic_forward seismic-forward-lib ${MATH_LIBRARIES} Boost::unit_test_framework)

# Shared Boost.Test needs BOOST_TEST_DYN_LINK for the test entry point to be provided.
if(NOT Boost_USE_STATIC_LIBS)
  target_compile_definitions(test_seismic_forward PRIVATE BOOST_TEST_DYN_LINK)
endif()

set (DATA_DIR ${CMAKE_SOURCE_DIR}/tests/data)
add_test(NAME test_seismic_forward WORKING_DIRECTORY ${DATA_DIR} COMMAND test_seismic_forward)

# The input grids are stored gzipped; unzip them before the tests run.
find_program(GZIP_EXECUTABLE gzip)
if(GZIP_EXECUTABLE)
  add_test(NAME unzip_test_data
           WORKING_DIRECTORY ${DATA_DIR}
           COMMAND ${GZIP_EXECUTABLE} -dkf Input_grid.grdecl.gz dztest.grdecl.gz)
  set_tests_properties(unzip_test_data PROPERTIES FIXTURES_SETUP test_data)
  set_tests_properties(test_seismic_forward PROPERTIES FIXTURES_REQUIRED test_data)
else()
  message(WARNING "gzip not found: unzip tests/data/*.grdecl.gz manually before running ctest")
endif()
