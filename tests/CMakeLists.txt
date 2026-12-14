# Testing is performed with Catch2. Options to enable/disable them are controlled by the HMEIGENS_BUILD_TESTS variable.
# Its dependency is declared in the top-level CMakeLists.txt.
FetchContent_MakeAvailable(Catch2)

# Source code for the tests.
set(HMEIGENS_TEST_SOURCES
    is_it_alive_test.cpp
    complex_parse_test.cpp
    detail/text_escape_test.cpp
    detail/to_scalar_test.cpp
    square_matrix_test.cpp
    detail/square_matrix_helpers_test.cpp
    scalar_test.cpp
    detail/isqrt_test.cpp
    predicates_test.cpp
    tolerances_test.cpp
    detail/algebra_helpers_test.cpp
    detail/householder_test.cpp
    eigenvalues_solver_test.cpp
    detail/qrgivens_test.cpp
    detail/matrix_io_helpers_test.cpp
    matrix_io_test.cpp
    argparse_test.cpp
    )

add_executable(${PROJECT_NAME_LOWER}_tests ${HMEIGENS_TEST_SOURCES})
target_link_libraries(${PROJECT_NAME_LOWER}_tests PRIVATE ${PROJECT_NAME_LOWER}_core ${PROJECT_NAME_LOWER}_flags Catch2::Catch2WithMain)

# Absolute path of the folder with the input files used by the I/O tests.
target_compile_definitions(${PROJECT_NAME_LOWER}_tests PRIVATE HMEIGENS_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)
catch_discover_tests(${PROJECT_NAME_LOWER}_tests)

# Below are variables that may be useful for testing.

# This is a multiplicative constant for the number of ULPs a computed norm has as tolerance for the tests of the function hmeigens::SquareMatrix::norm().
# The actual tolerance is HMEIGENS_HYPOT_ULPS*2*size^2, where size is the size of the matrix.
# The default is set to 2 in the library. Reasoning is provided in the documentation for HMEIGENS_HYPOT_ULPS in tolerances.hpp.
# This value is left modifiable if the tests fail due to implementation-specific rounding errors (which matter less and less for large matrices, as the odds of all size^2 errors moving in the same direction are low).
set(HMEIGENS_HYPOT_ULPS "" CACHE STRING "This is a multiplicative constant for the number of ULPs a computed norm has as tolerance for the tests of the function hmeigens::SquareMatrix::norm(). Uses the default in tolerances.hpp if empty. See documentation for details.")
if(NOT HMEIGENS_HYPOT_ULPS STREQUAL "")
    if(NOT HMEIGENS_HYPOT_ULPS MATCHES "^[1-9][0-9]*$")
        message(FATAL_ERROR "HMEIGENS_HYPOT_ULPS must be a positive integer, got \"${HMEIGENS_HYPOT_ULPS}\".")
    endif()
    # Private to prevent carrying over flags.
    target_compile_definitions(${PROJECT_NAME_LOWER}_tests PRIVATE HMEIGENS_HYPOT_ULPS=${HMEIGENS_HYPOT_ULPS})
endif()

# Add coverage instrumentation to tests.
if(HMEIGENS_COVERAGE)
    target_compile_options(${PROJECT_NAME_LOWER}_tests PRIVATE --coverage -O0)
endif()

# Tests of the program.
# Bad call. No arguments.
add_test(NAME program_no_arguments COMMAND ${PROJECT_NAME_LOWER})
set_tests_properties(program_no_arguments PROPERTIES PASS_REGULAR_EXPRESSION "Usage")
# Bad call. Bad arguments.
add_test(NAME program_bad_parameter COMMAND ${PROJECT_NAME_LOWER} ${CMAKE_CURRENT_SOURCE_DIR}/data/plain_2x2.txt ${CMAKE_CURRENT_BINARY_DIR}/program_output_parameters 1 10aaaah! 5)
set_tests_properties(program_bad_parameter PROPERTIES PASS_REGULAR_EXPRESSION "Invalid stall limit")
# Bad input. File doesn't exist.
add_test(NAME program_missing_input COMMAND ${PROJECT_NAME_LOWER} ${CMAKE_CURRENT_SOURCE_DIR}/data/garbage.txt ${CMAKE_CURRENT_BINARY_DIR}/program_output)
set_tests_properties(program_missing_input PROPERTIES PASS_REGULAR_EXPRESSION "Could not open the input file")
# Good input. Plain format.
add_test(NAME program_plain_input COMMAND ${PROJECT_NAME_LOWER} ${CMAKE_CURRENT_SOURCE_DIR}/data/plain_2x2.txt ${CMAKE_CURRENT_BINARY_DIR}/program_output)
set_tests_properties(program_plain_input PROPERTIES PASS_REGULAR_EXPRESSION "Eigenvalues found!")
# Good input. Matrix Market format. Valid arguments.
add_test(NAME program_with_parameters COMMAND ${PROJECT_NAME_LOWER} ${CMAKE_CURRENT_SOURCE_DIR}/data/mm_complex_2x2.txt ${CMAKE_CURRENT_BINARY_DIR}/program_output_parameters 1 10 5)
set_tests_properties(program_with_parameters PROPERTIES PASS_REGULAR_EXPRESSION "Eigenvalues found!")
