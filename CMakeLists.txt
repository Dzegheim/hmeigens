cmake_minimum_required(VERSION 3.21)

project(HMEigenS
    VERSION 1.0.0
    DESCRIPTION "HMEigenS (Householder Matrix Eigenvalues Solver) is a program that searches the eigenvalues of arbitrary square matrices."
    LANGUAGES CXX)

# Lowercase name for identifiers in project, to avoid stylization issues in include paths.
string(TOLOWER "${PROJECT_NAME}" PROJECT_NAME_LOWER)

# Global variables related to standard.
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Static libraries by default.
set(BUILD_SHARED_LIBS OFF)

# Tests to check whether some tools are available that may not be.
include(CheckSourceCompiles)
# Verify std::from_chars can read from double.
check_source_compiles(CXX "
    #include <charconv>
    int main() {
        const char* s = \"1.5\";
        double d{};
        std::from_chars(s, s+3, d);
    }
" HMEIGENS_HAS_CHARCONV)
# Verify std::format is available.
check_source_compiles(CXX "
    #include <format>
    int main() {
        std::format(\"{}\", 1);
    }
" HMEIGENS_HAS_FORMAT)
if(NOT (HMEIGENS_HAS_CHARCONV AND HMEIGENS_HAS_FORMAT))
    set(MISSING "")
    if(NOT HMEIGENS_HAS_CHARCONV)
        list(APPEND MISSING "  - std::from_chars for floating-point types")
    endif()
    if(NOT HMEIGENS_HAS_FORMAT)
        list(APPEND MISSING "  - std::format")
    endif()
    list(JOIN MISSING "\n" MISSING_INFO)
    message(FATAL_ERROR
        "HMEigenS requires std::format and std::from_chars for floating-point numbers.\n"
        "Detected compiler (${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}).\n"
        "Missing:\n"
        "${MISSING_INFO}")
endif()


# Interface for the compile flags for the library.
add_library(${PROJECT_NAME_LOWER}_flags INTERFACE)

# Flags for warnings.
if(MSVC)
    target_compile_options(${PROJECT_NAME_LOWER}_flags INTERFACE /W4 /permissive-)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${PROJECT_NAME_LOWER}_flags INTERFACE
        -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
endif()

# Link compiler runtime statically.
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_options(${PROJECT_NAME_LOWER}_flags INTERFACE
        -static -static-libgcc -static-libstdc++)
endif()

# Source code for the project.
set(HMEIGENS_SOURCES
    complex_parse.cpp
    square_matrix.cpp
    predicates.cpp
    detail/text_escape.cpp
    detail/to_scalar.cpp
    detail/square_matrix_helpers.cpp
    detail/algebra_helpers.cpp
    detail/householder.cpp
    eigenvalues_solver.cpp
    detail/qrgivens.cpp
    detail/matrix_io_helpers.cpp
    matrix_io.cpp
)
list(TRANSFORM HMEIGENS_SOURCES PREPEND src/hmeigens/)

add_library(${PROJECT_NAME_LOWER}_core STATIC ${HMEIGENS_SOURCES})
target_include_directories(${PROJECT_NAME_LOWER}_core PUBLIC include)
# Private to prevent carrying over flags.
target_link_libraries(${PROJECT_NAME_LOWER}_core PRIVATE ${PROJECT_NAME_LOWER}_flags)

# Selector for the floating-point type in include/hmeigens/scalar.hpp.
# The header documents why double is the default.
set(HMEIGENS_SCALAR "double" CACHE STRING "Floating-point type for all computation: float, double.")
set_property(CACHE HMEIGENS_SCALAR PROPERTY STRINGS float double)
# Public, cannot be private, as scalar.hpp needs these to choose a floating-point type.
# Anything that includes it must be built with the same choice as the library, to prevent mismatches.
if(HMEIGENS_SCALAR STREQUAL "float")
    target_compile_definitions(${PROJECT_NAME_LOWER}_core PUBLIC HMEIGENS_SCALAR_FLOAT)
elseif(NOT HMEIGENS_SCALAR STREQUAL "double")
    message(FATAL_ERROR "HMEIGENS_SCALAR must be float or double (got '${HMEIGENS_SCALAR}').")
endif()
message(STATUS "Floating-point type selected: ${HMEIGENS_SCALAR}.")

# Command-line program.
add_executable(${PROJECT_NAME_LOWER} src/app/hmeigens.cpp)
target_link_libraries(${PROJECT_NAME_LOWER} PRIVATE ${PROJECT_NAME_LOWER}_core ${PROJECT_NAME_LOWER}_flags)

# Coverage options.
# Used for testing to verify what parts of the code ACTUALLY run.
# Note: It's only for GCC and Clang.
option(HMEIGENS_COVERAGE "Build with coverage for testing." OFF)
if(HMEIGENS_COVERAGE)
    # Check the appropriate compiler is used.
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "HMEIGENS_COVERAGE requires GCC or Clang.")
    endif()
    # Private for compile but public for linking.
    # Coverage only makes sense for -O0 optimization.
    target_compile_options(${PROJECT_NAME_LOWER}_core PRIVATE --coverage -O0)
    target_link_options(${PROJECT_NAME_LOWER}_core PUBLIC --coverage)
endif()

# Testing and benchmarking are performed with Catch2 (https://github.com/catchorg/Catch2).
# Options to enable/disable them are controlled by the HMEIGENS_BUILD_TESTS and HMEIGENS_BUILD_BENCHMARKS variables.
# This just declares the dependency.
# Downloading of content only happens if the tests or benchmarks are enabled with FetchContent_MakeAvailable.
include(FetchContent)
FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG        v3.15.3
    GIT_SHALLOW    TRUE)

# Below are the options to build the tests.
# On by default.
option(HMEIGENS_BUILD_TESTS "Build the test suite." ON)

if(HMEIGENS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Below are the options to build benchmarks.
# Off by default.
option(HMEIGENS_BUILD_BENCHMARKS "Build the benchmarks." OFF)

if(HMEIGENS_BUILD_BENCHMARKS)
    if(NOT CMAKE_BUILD_TYPE STREQUAL "Release" OR HMEIGENS_COVERAGE)
        message(WARNING "HMEIGENS_BUILD_BENCHMARKS is active on a non-optimized build. The bench timings are meaningless.")
    endif()
    add_subdirectory(benchmarks)
endif()

message(STATUS "${PROJECT_NAME} ${PROJECT_VERSION}")
message(STATUS "Compiler: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
