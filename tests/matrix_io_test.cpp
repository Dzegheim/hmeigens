// Test file for matrix_io.hpp/.cpp.
// Sections:
// - test cases:
//      - hmeigens::readMatrix;
//      - hmeigens::writeMatrix;
//      - hmeigens::writeEigenvalues.
#include "hmeigens/matrix_io.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/complex_parse.hpp"

#include "comparison_helpers.hpp"

#include <string>
#include <stdexcept>     // For std::invalid_argument, std::length_error, std::runtime_error
#include <fstream>
#include <sstream>
#include <ios>           // For std::ios_base
#include <limits>        // For std::numeric_limits
#include <cstddef>       // For std::size_t

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

// Readability of tests.
#define HMS HMEIGENS_MAKE_SCALAR
using hmeigens::test::checkComplexULPs;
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

/* --------------------------------------------- */
/* ----------- hmeigens::writeMatrix ----------- */
/* --------------------------------------------- */
//
TEST_CASE("Matrix output test: a matrix is written correctly.", "[matrix_io][writeMatrix]") {
    // GIVEN a matrix
    // WHEN  hmeigens::writeMatrix writes it
    // THEN  the result is a correctly formatted Matrix Market text with the entries in column-major order and the exponent's comment where applicable
    //
    // No exponent.
    std::ostringstream output1;
    hmeigens::writeMatrix(
        output1,
        hmeigens::SquareMatrix{
            {{HMS(1.), HMS(-1.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
             {HMS(5.), HMS(-5.)},   {HMS(6.), HMS(-6.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
             {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
             {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
        }
    );
    CHECK(output1.str() == "%%MatrixMarket matrix array complex general\n4 4\n1 -1\n5 -5\n9 -9\n13 -13\n2 -2\n6 -6\n10 -10\n14 -14\n3 -3\n7 -7\n11 -11\n15 -15\n4 -4\n8 -8\n12 -12\n16 -16\n");
    // Positive exponent.
    const hmeigens::SquareMatrix testMatrix{
        {{HMS(67.), HMS(-67.)}, {HMS(42.), HMS(-42.)},
         {HMS(30.), HMS(110.)}, {HMS(110.), HMS(30.)}}
    };
    std::ostringstream output2;
    hmeigens::writeMatrix(
        output2,
        testMatrix,
        1000
    );
    CHECK(output2.str() == "%%MatrixMarket matrix array complex general\n%%%%%%%% IMPORTANT %%%%%%%%\n% All elements of the matrix must be multiplied by 2^1000.\n%%%%%%%% IMPORTANT %%%%%%%%\n2 2\n67 -67\n30 110\n42 -42\n110 30\n");
    // Negative exponent.
    std::ostringstream output3;
    hmeigens::writeMatrix(
        output3,
        testMatrix,
        -4
    );
    CHECK(output3.str() == "%%MatrixMarket matrix array complex general\n%%%%%%%% IMPORTANT %%%%%%%%\n% All elements of the matrix must be multiplied by 2^-4.\n%%%%%%%% IMPORTANT %%%%%%%%\n2 2\n67 -67\n30 110\n42 -42\n110 30\n");
}

TEST_CASE("Matrix output test: a matrix is written so that it is read back exactly.", "[matrix_io][writeMatrix]") {
    // GIVEN a matrix with values that are not exactly representable and various extreme values
    // WHEN  hmeigens::writeMatrix writes it
    // THEN  hmeigens::readMatrix reads back exactly the same matrix at 0 ULPs
    using lmt = std::numeric_limits<hmeigens::Scalar>;
    const hmeigens::SquareMatrix testMatrixExpected{
        {{lmt::max(), lmt::lowest()}, {HMS(0.), HMS(0.01)}, {HMS(5.234e-1), HMS(1.)/HMS(7.)},
         {lmt::min(), lmt::denorm_min()}, {-lmt::min(), -lmt::denorm_min()}, HMS(0.),
         {hmeigens::epsilon, HMS(0.)}, HMS(0.), {HMS(.67), HMS(-1.2345678)}}
    };
    std::ostringstream output;
    hmeigens::writeMatrix(
        output,
        testMatrixExpected,
        -5
    );
    std::istringstream input{output.str()};
    const auto testMatrix = hmeigens::readMatrix(input);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected,
        0
    );
}

/* --------------------------------------------- */
/* --------- hmeigens::writeEigenvalues -------- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues output test: the eigenvalues are written correctly.", "[matrix_io][writeEigenvalues]") {
    // GIVEN an hmeigens::Eigenvalues with a non-empty .values
    // WHEN  hmeigens::writeEigenvalues writes it
    // THEN  the first line records the exponent message with its correct value, then each following line holds one eigenvalue in algebraic form, in the same order
    //
    // Every combination of signs and zero parts, exponent 0.
    std::ostringstream output1;
    hmeigens::writeEigenvalues(
        output1,
        hmeigens::Eigenvalues{
            {{HMS(1.), HMS(0.)},
             {HMS(-2.), HMS(0.)},
             {HMS(0.), HMS(3.)},
             {HMS(0.), HMS(-4.)},
             {HMS(5.), HMS(6.)},
             {HMS(7.), HMS(-8.)},
             {HMS(-9.), HMS(10.)},
             {HMS(-11.), HMS(-12.)},
             {HMS(0.), HMS(0.)},
             {HMS(-0.), HMS(0.)},
             {HMS(0.), HMS(-0.)},
             {HMS(-0.), HMS(-0.)}},
            0
        }
    );
    CHECK(output1.str() == "IMPORTANT: all values below must be multiplied by 2^0.\n1\n-2\n3i\n-4i\n5+6i\n7-8i\n-9+10i\n-11-12i\n0\n-0\n0\n-0\n");
    // Positive exponent.
    std::ostringstream output2;
    hmeigens::writeEigenvalues(
        output2,
        hmeigens::Eigenvalues{{{HMS(67.), HMS(-42.)}}, 1000}
    );
    CHECK(output2.str() == "IMPORTANT: all values below must be multiplied by 2^1000.\n67-42i\n");
    // Negative exponent.
    std::ostringstream output3;
    hmeigens::writeEigenvalues(
        output3,
        hmeigens::Eigenvalues{{{HMS(67.), HMS(-42.)}}, -4}
    );
    CHECK(output3.str() == "IMPORTANT: all values below must be multiplied by 2^-4.\n67-42i\n");
}

TEST_CASE("Eigenvalues output test: an empty Eigenvalues.values throws.", "[matrix_io][writeEigenvalues]") {
    // GIVEN an hmeigens::Eigenvalues with an empty .values
    // WHEN  hmeigens::writeEigenvalues writes it
    // THEN  it throws the expected exception with the expected message, and nothing is written
    std::ostringstream output;
    CHECK_THROWS_MATCHES(
        hmeigens::writeEigenvalues(output, hmeigens::Eigenvalues{{}, 10}),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring("No eigenvalues provided.")
        )
    );
    CHECK(output.str().empty());
}

TEST_CASE("Eigenvalues output test: the eigenvalues are written so that they are read back exactly.", "[matrix_io][writeEigenvalues]") {
    // GIVEN eigenvalues with values that are not exactly representable and various extreme values
    // WHEN  hmeigens::writeEigenvalues writes them
    // THEN  hmeigens::parseComplex reads back each line after the first as exactly the same eigenvalue at 0 ULPs
    using lmt = std::numeric_limits<hmeigens::Scalar>;
    const hmeigens::Eigenvalues testEigenvalues{
         // Fractions that are not exactly representable.
        {{HMS(1.)/HMS(3.), HMS(1.)/HMS(7.)},
         // Extremes.
         {lmt::max(), lmt::lowest()},
         {lmt::min(), -lmt::denorm_min()},
         {lmt::denorm_min(), HMS(0.)},
         {HMS(0.), -lmt::min()},
         {hmeigens::epsilon, HMS(0.1)},
         // Exponent notation.
         {HMS(1e20), HMS(3e-7)}},
        -5
    };
    std::ostringstream output;
    hmeigens::writeEigenvalues(output, testEigenvalues);
    std::istringstream input{output.str()};
    std::string line;
    // Skips the line holding the exponent.
    std::getline(input, line);
    std::size_t index = 0;
    while (std::getline(input, line)) {
        CAPTURE(index, input, line);
        REQUIRE(index < testEigenvalues.values.size());
        checkComplexULPs(
            hmeigens::parseComplex(line),
            testEigenvalues.values[index],
            0
        );
        ++index;
    }
    CHECK(index == testEigenvalues.values.size());
}

#undef HMS
