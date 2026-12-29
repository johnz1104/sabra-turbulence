cmake_minimum_required(VERSION 3.16)
project(shell_turbulence LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)
option(SABRA_DTLES_FUSED "Use explicit FMA in DT-LES turnover and pair denominator" OFF)

# Keep implicit contraction and fast-math disabled in both solver modes.
set(SABRA_FLAGS -O3 -ffp-contract=off -fno-fast-math)
string(REPLACE ";" " " SABRA_FLAGS_TEXT "${SABRA_FLAGS}")

add_library(sabra SHARED src/sabra_capi.cpp src/dtles_capi.cpp)
target_include_directories(sabra PUBLIC include)
target_compile_options(sabra PRIVATE ${SABRA_FLAGS})
target_compile_definitions(sabra PRIVATE SABRA_BUILD_FLAGS="cmake ${SABRA_FLAGS_TEXT}")
target_link_libraries(sabra PRIVATE Threads::Threads)

add_executable(sabra_tests tests/test_sabra.cpp)
target_include_directories(sabra_tests PRIVATE include)
target_compile_options(sabra_tests PRIVATE ${SABRA_FLAGS})
target_link_libraries(sabra_tests PRIVATE Threads::Threads)

add_executable(sabra_capi_tests tests/test_sabra_capi.cpp)
target_compile_options(sabra_capi_tests PRIVATE ${SABRA_FLAGS})
target_link_libraries(sabra_capi_tests PRIVATE sabra)

add_executable(sabra_bench bench/bench_sabra.cpp)
target_include_directories(sabra_bench PRIVATE include)
target_compile_options(sabra_bench PRIVATE ${SABRA_FLAGS})
target_link_libraries(sabra_bench PRIVATE Threads::Threads)

enable_testing()
add_test(NAME sabra_tests COMMAND sabra_tests)
add_test(NAME sabra_capi_tests COMMAND sabra_capi_tests)

add_executable(dtles_bench bench/bench_dtles.cpp)
target_include_directories(dtles_bench PRIVATE include)
target_compile_options(dtles_bench PRIVATE ${SABRA_FLAGS})
target_link_libraries(dtles_bench PRIVATE Threads::Threads)

if(SABRA_DTLES_FUSED)
  target_compile_definitions(sabra PUBLIC SABRA_DTLES_FUSED=1)
  target_compile_definitions(dtles_bench PRIVATE SABRA_DTLES_FUSED=1)
endif()

# Frozen, test-only C implementation. GNU C11 provides M_PI on glibc.
set(DTLES_REFERENCE tests/reference/abi1/dtles.c)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${DTLES_REFERENCE}")
file(SHA256 "${CMAKE_CURRENT_SOURCE_DIR}/${DTLES_REFERENCE}" DTLES_SHA256)
if(NOT DTLES_SHA256 STREQUAL "aa26bc9d97b2e33de7abfb518ea57a40c64865663d36c9de3bddce2f4496f253")
  message(FATAL_ERROR "Unexpected DT-LES reference source")
endif()
add_library(dtles_reference STATIC ${DTLES_REFERENCE})
set_target_properties(dtles_reference PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS ON)
target_compile_options(dtles_reference PRIVATE ${SABRA_FLAGS})

# Always compare the strict header with the strict reference, independently
# of the arithmetic selected for the shared library.
add_executable(dtles_tests tests/test_dtles.cpp)
target_include_directories(dtles_tests PRIVATE include)
target_compile_options(dtles_tests PRIVATE ${SABRA_FLAGS})
target_link_libraries(dtles_tests PRIVATE dtles_reference Threads::Threads)
add_test(NAME dtles_tests COMMAND dtles_tests)

add_executable(dtles_capi_tests tests/test_dtles_capi.cpp)
target_compile_options(dtles_capi_tests PRIVATE ${SABRA_FLAGS})
target_link_libraries(dtles_capi_tests PRIVATE sabra)
add_test(NAME dtles_capi_tests COMMAND dtles_capi_tests)

# Apple Clang on arm64 contracts the real square and the s*s subtraction
# at its default settings. Other compilers can choose different operations.
if(CMAKE_SYSTEM_NAME STREQUAL "Darwin" AND CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64"
   AND (NOT CMAKE_OSX_ARCHITECTURES OR CMAKE_OSX_ARCHITECTURES STREQUAL "arm64")
   AND CMAKE_C_COMPILER_ID STREQUAL "AppleClang"
   AND CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
  add_library(dtles_contracted_reference STATIC ${DTLES_REFERENCE})
  set_target_properties(dtles_contracted_reference PROPERTIES
                        C_STANDARD 11 C_STANDARD_REQUIRED ON C_EXTENSIONS ON)
  target_compile_options(dtles_contracted_reference PRIVATE -O2)

  add_executable(dtles_fused_tests tests/test_dtles.cpp)
  target_include_directories(dtles_fused_tests PRIVATE include)
  target_compile_options(dtles_fused_tests PRIVATE ${SABRA_FLAGS})
  target_compile_definitions(dtles_fused_tests PRIVATE SABRA_DTLES_FUSED=1)
  target_link_libraries(dtles_fused_tests PRIVATE dtles_contracted_reference Threads::Threads)
  add_test(NAME dtles_fused_tests COMMAND dtles_fused_tests)
else()
  add_test(NAME dtles_fused_tests
           COMMAND ${CMAKE_COMMAND} -E echo "Requires Apple Clang on arm64 macOS")
  set_tests_properties(dtles_fused_tests PROPERTIES SKIP_REGULAR_EXPRESSION "Requires Apple Clang")
endif()
