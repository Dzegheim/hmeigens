// Test file for matrix_io.hpp/.cpp.
// Sections:
// - test cases:
//      - hmeigens::readMatrix.
#include "hmeigens/matrix_io.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"

#include "comparison_helpers.hpp"

#include <string>
#include <stdexcept>     // For std::invalid_argument, std::length_error, std::runtime_error
#include <fstream>
#include <sstream>
#include <ios>           // For std::ios_base

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

// Readability of tests.
#define HMS HMEIGENS_MAKE_SCALAR
using hmeigens::test::checkMatrixULPs;

/* --------------------------------------------- */
/* ---------------- Test cases ----------------- */
/* --------------------------------------------- */
//
/* --------------------------------------------- */
/* ----------- hmeigens::readMatrix ------------ */
/* --------------------------------------------- */
//
TEST_CASE("Matrix input test: a correctly formatted file is read appropriately.", "[matrix_io][readMatrix]") {
    // GIVEN a file holding a valid matrix in either accepted format
    // WHEN  hmeigens::readMatrix reads it
    // THEN  it correctly reads the matrix in the expected format
    //
    // Plain format.
    std::ifstream file1{HMEIGENS_TEST_DATA_DIR "/plain_2x2.txt"};
    REQUIRE(file1.is_open());
    const auto testMatrix1 = hmeigens::readMatrix(file1);
    checkMatrixULPs(
        testMatrix1,
        hmeigens::SquareMatrix{
            {{HMS(1.), HMS(2.)}, {HMS(3.), HMS(4.)},
             {HMS(5.), HMS(6.)}, {HMS(7.), HMS(8.)}}
        },
        0
    );
    file1.close();
    // Matrix Market format.
    // Real.
    std::ifstream file2{HMEIGENS_TEST_DATA_DIR "/mm_real_2x2.txt"};
    REQUIRE(file2.is_open());
    const auto testMatrix2 = hmeigens::readMatrix(file2);
    checkMatrixULPs(
        testMatrix2,
        hmeigens::SquareMatrix{
            {HMS(1.), HMS(2.),
             HMS(3.), HMS(4.)}
        },
        0
    );
    file2.close();
    // Complex.
    std::ifstream file3{HMEIGENS_TEST_DATA_DIR "/mm_complex_2x2.txt"};
    REQUIRE(file3.is_open());
    const auto testMatrix3 = hmeigens::readMatrix(file3);
    checkMatrixULPs(
        testMatrix3,
        hmeigens::SquareMatrix{
            {{HMS(1.), HMS(2.)}, {HMS(3.), HMS(4.)},
             {HMS(5.), HMS(6.)}, {HMS(7.), HMS(8.)}}
        },
        0
    );
    file3.close();
}

TEST_CASE("Matrix input test: an incorrectly formatted file is rejected.", "[matrix_io][readMatrix]") {
    // GIVEN an input stream holding text that is NOT a valid matrix
    // WHEN  hmeigens::readMatrix reads it
    // THEN  the correct exception is thrown, with the expected message
    //
    // Plain.
    std::ifstream file1{HMEIGENS_TEST_DATA_DIR "/plain_bad.txt"};
    REQUIRE(file1.is_open());
    CHECK_THROWS_MATCHES(
        hmeigens::readMatrix(file1),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring("Plain format error:")
        )
    );
    file1.close();
    // Matrix Market.
    std::ifstream file2{HMEIGENS_TEST_DATA_DIR "/mm_bad.txt"};
    REQUIRE(file2.is_open());
    CHECK_THROWS_MATCHES(
        hmeigens::readMatrix(file2),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring("Matrix Market format error:")
        )
    );
    file2.close();
    // Matrix Market size that is ok for std::size_t but still too large for hmeigens::detail::validateSize.
    const std::string sizeOverLimit = std::to_string(hmeigens::maxMatrixSize+1);
    std::istringstream badString{"%%MatrixMarket matrix array real general\n" + sizeOverLimit + " " + sizeOverLimit + "\n1 2 3 4 5 6\n"};
    CHECK_THROWS_AS(
        hmeigens::readMatrix(badString),
        std::length_error
    );
}

TEST_CASE("Matrix input test: a bad stream is caught as expected.", "[matrix_io][readMatrix]") {
    // GIVEN a bad() input stream
    // WHEN  hmeigens::readMatrix reads it
    // THEN  the correct exception is thrown, with the expected message
    std::ifstream file1{HMEIGENS_TEST_DATA_DIR "/plain_2x2.txt"};
    REQUIRE(file1.is_open());
    file1.setstate(std::ios_base::badbit);
    CHECK_THROWS_MATCHES(
        hmeigens::readMatrix(file1),
        std::runtime_error,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring("Could not read input.")
        )
    );
    file1.close();
}

#undef HMS
