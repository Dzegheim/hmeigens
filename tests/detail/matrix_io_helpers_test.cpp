// Test file for detail/matrix_io_helpers.hpp/.cpp.
// Sections:
// - helpers;
// - test cases:
//      - hmeigens::detail::toLower;
//      - hmeigens::detail::parseDimension;
//      - hmeigens::detail::readMatrixMarketMatrix;
//      - hmeigens::detail::readPlainMatrix.
#include "hmeigens/detail/matrix_io_helpers.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"

#include "../comparison_helpers.hpp"

#include <string>
#include <string_view>
#include <cstddef>       // For std::size_t
#include <stdexcept>     // For std::invalid_argument, std::length_error
#include <limits>        // For std::numeric_limits
#include <sstream>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

// Readability of tests.
#define HMS HMEIGENS_MAKE_SCALAR
using hmeigens::test::checkMatrixULPs;

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This is a helper function to test whether text that is not supposed to be a dimension:
// - throws;
// - throws the correct exception;
// - throws with a message containing the expected text.
static void checkRejectsDimension(std::string_view testString, std::string_view expectedText) {
    CAPTURE(testString, expectedText);
    CHECK_THROWS_MATCHES(
        hmeigens::detail::parseDimension(testString),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring(std::string{expectedText})
        )
    );
    return;
}

// This is a helper function to test whether text that is not a Matrix Market formatted matrix:
// - throws;
// - throws the correct exception;
// - throws with a message containing the expected text.
template<typename Exception>
static void checkRejectsMM(std::string_view testString, std::string_view expectedText) {
    CAPTURE(testString, expectedText);
    std::istringstream testInput{std::string{testString}};
    CHECK_THROWS_MATCHES(
        hmeigens::detail::readMatrixMarketMatrix(testInput),
        Exception,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring(std::string{expectedText})
        )
    );
    return;
}

// Same helper as checkRejectsMM, but calls the plain reader.
template<typename Exception>
static void checkRejectsPlain(std::string_view testString, std::string_view expectedText) {
    CAPTURE(testString, expectedText);
    std::istringstream testInput{std::string{testString}};
    CHECK_THROWS_MATCHES(
        hmeigens::detail::readPlainMatrix(testInput),
        Exception,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring(std::string{expectedText})
        )
    );
    return;
}

/* --------------------------------------------- */
/* ---------------- Test cases ----------------- */
/* --------------------------------------------- */
//
/* --------------------------------------------- */
/* -------- hmeigens::detail::toLower ---------- */
/* --------------------------------------------- */
//
TEST_CASE("Matrix I/O helpers test: only the letters A-Z are turned into lowercase.", "[matrix_io_helpers][detail][toLower]") {
    // GIVEN text with uppercase and lowercase ASCII letters, digits, symbols and non-ASCII bytes
    // WHEN  hmeigens::detail::toLower acts on it
    // THEN  A-Z become a-z, and everything else is unchanged
    CHECK(hmeigens::detail::toLower("") == "");
    CHECK(hmeigens::detail::toLower("AbCdEf") == "abcdef");
    CHECK(hmeigens::detail::toLower("general") == "general");
    CHECK(hmeigens::detail::toLower("%A1 Z@[") == "%a1 z@[");
    // Non-ASCII. The "È" is two negative bytes for a signed char. The conversion to unsigned prevents them from getting to std::tolower.
    CHECK(hmeigens::detail::toLower("OGGI È una Bella giornata") == "oggi È una bella giornata");
}

/* --------------------------------------------- */
/* ----- hmeigens::detail::parseDimension ------ */
/* --------------------------------------------- */
//
TEST_CASE("Matrix I/O helpers test: valid dimensions are read correctly.", "[matrix_io_helpers][detail][parseDimension]") {
    // GIVEN text containing only unsigned integers that fit into std::size_t
    // WHEN  hmeigens::detail::parseDimension reads it
    // THEN  it is read correctly
    //
    // 0 is accepted here, and will be rejected by hmeigens::detail::validateSize.
    CHECK(hmeigens::detail::parseDimension("0") == 0);
    // Valid sizes.
    CHECK(hmeigens::detail::parseDimension("1") == 1);
    CHECK(hmeigens::detail::parseDimension("0067") == 67);
    // Max valid value. Accepted here, rejected later by hmeigens::detail::validateSize.
    const auto maxSize = std::numeric_limits<std::size_t>::max();
    CHECK(hmeigens::detail::parseDimension(std::to_string(maxSize)) == maxSize);
}

TEST_CASE("Matrix I/O helpers test: invalid dimensions are rejected with the correct message.", "[matrix_io_helpers][detail][parseDimension]") {
    // GIVEN text containing anything but an unsigned integer that fits into std::size_t
    // WHEN  hmeigens::detail::parseDimension reads it
    // THEN  it is rejected, the exception type is correct, and the message is correct
    //
    // Empty.
    checkRejectsDimension("", "\"\"");
    // Leading signs.
    checkRejectsDimension("-2", "-2");
    checkRejectsDimension("+3", "+3");
    // Decimals.
    checkRejectsDimension("7.6", "7.6");
    // Exponent.
    checkRejectsDimension("1e6", "1e6");
    // Whitespace.
    checkRejectsDimension(" 42", " 42");
    checkRejectsDimension("42 ", "42 ");
    checkRejectsDimension("4 2", "4 2");
    // Garbage.
    checkRejectsDimension("abc", "abc");
    checkRejectsDimension("1abc", "1abc");
    // Text that needs escaping.
    checkRejectsDimension("\n1\n", "\\n1\\n");
    // Huuuuuge value. Too big to fit into std::size_t.
    checkRejectsDimension("10000000000000000000000000000000000000000000000000000000000", "10000000000000000000000000000000000000000000000000000000000");
}

/* --------------------------------------------- */
/* -- hmeigens::detail::readMatrixMarketMatrix - */
/* --------------------------------------------- */
//
TEST_CASE("Matrix I/O helpers test: valid Matrix Market format text is parsed correctly.", "[matrix_io_helpers][detail][readMatrixMarketMatrix]") {
    // GIVEN text representing a square matrix in the Matrix Market format
    // WHEN  hmeigens::detail::readMatrixMarketMatrix parses it
    // THEN  the matrix holds the expected entries in row-major order
    //
    // The tolerance here is 0 ULPs as all chosen elements are either exactly representable in both double and float or rounded to the same value in literal and text.
    //
    // Complex generic.
    std::istringstream testInput1{"%%MatrixMarket matrix array complex general\n2 2\n1 2\n5 6\n3 4\n7 8\n"};
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(1.), HMS(2.)}, {HMS(3.), HMS(4.)},
         {HMS(5.), HMS(6.)}, {HMS(7.), HMS(8.)}}
    };
    checkMatrixULPs(hmeigens::detail::readMatrixMarketMatrix(testInput1), testMatrixExpected1, 0);
    // Real generic.
    std::istringstream testInput2{"%%MatrixMarket matrix array real general\n2 2\n1\n23\n-4e5\n.67\n"};
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(1.), HMS(0.)}, {HMS(-4.e5), HMS(0.)},
         {HMS(23.), HMS(0.)}, {HMS(.67), HMS(0.)}}
    };
    checkMatrixULPs(hmeigens::detail::readMatrixMarketMatrix(testInput2), testMatrixExpected2, 0);
    // No \n at EOF (allowed).
    std::istringstream testInput3{"%%MatrixMarket matrix array complex general\n1 1\n-1.2 +3"};
    const hmeigens::SquareMatrix testMatrixExpected3{{{HMS(-1.2), HMS(3.)}}};
    checkMatrixULPs(hmeigens::detail::readMatrixMarketMatrix(testInput3), testMatrixExpected3, 0);
    // Various uppercase where allowed, random types of whitespace.
    // Entries can be spread over the lines arbitrarily as long as the numbers are correctly formatted and the correct amount.
    // Same expected value as case 1.
    std::istringstream testInput4{
        "%%MatrixMarket Matrix ARRAY CoMpLex GeNERAl\r\n"
        "% A random comment.\r\n"
        "\r\n"
        "%Another random comment.\r\n"
        "  2   2 \r\n"
        "1 2 5\r\n"
        "6\t\n\v\f\r"
        "\r\n"
        "3\t4      7 8\r\n"};
    checkMatrixULPs(hmeigens::detail::readMatrixMarketMatrix(testInput4), testMatrixExpected1, 0);
    // Sizes with leading zeroes are accepted and compared as numbers.
    std::istringstream testInput5{"%%MatrixMarket matrix array real general\n03 003\n1 4 7\n2 5\n8 3 6 9\n"};
    const hmeigens::SquareMatrix testMatrixExpected5{
        {{HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}, {HMS(3.), HMS(0.)},
         {HMS(4.), HMS(0.)}, {HMS(5.), HMS(0.)}, {HMS(6.), HMS(0.)},
         {HMS(7.), HMS(0.)}, {HMS(8.), HMS(0.)}, {HMS(9.), HMS(0.)}}
    };
    checkMatrixULPs(hmeigens::detail::readMatrixMarketMatrix(testInput5), testMatrixExpected5, 0);
}

TEST_CASE("Matrix I/O helpers test: invalid text in the Matrix Market format throws.", "[matrix_io_helpers][detail][readMatrixMarketMatrix]") {
    // GIVEN text that is NOT a square matrix in the Matrix Market format
    // WHEN  hmeigens::detail::readMatrixMarketMatrix parses it
    // THEN  it throws the expected exception with the expected message
    //
    // Empty.
    checkRejectsMM<std::invalid_argument>("", "Provided header: \"\"");
    // Invalid %%MatrixMarket.
    // Case sensitive.
    checkRejectsMM<std::invalid_argument>("%%matrixmarket matrix array complex general\n1 1\n1 2\n", "Provided header: \"%%matrixmarket matrix array complex general\"");
    // Needs "%%".
    checkRejectsMM<std::invalid_argument>("%MatrixMarket matrix array real general\n1 1\n67\n", "Provided header: \"%MatrixMarket matrix array real general\"");
    // A comment instead of the header.
    checkRejectsMM<std::invalid_argument>("% Not a header.\n1 1\n1 2\n", "Provided header: \"% Not a header.\"");
    // Only "matrix" objects are supported.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket vector array real general\n1 1\n67\n", "Provided header: \"%%MatrixMarket vector array real general\"");
    // Other formats are not supported.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix coordinate complex general\n1 1 1\n1 1 2 2\n", "Provided header: \"%%MatrixMarket matrix coordinate complex general\"");
    // Other fields are not supported.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array integer general\n1 1\n1\n", "Provided header: \"%%MatrixMarket matrix array integer general\"");
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array pattern general\n1 1\n", "Provided header: \"%%MatrixMarket matrix array pattern general\"");
    // Other types of matrices are not supported.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex hermitian\n1 1\n67 42\n", "Provided header: \"%%MatrixMarket matrix array complex hermitian\"");
    // Missing word in the header.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex\n1 1\n67 42\n", "Provided header: \"%%MatrixMarket matrix array complex\"");
    // Extra word in the header.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general garbage\n1 1\n67 42\n", "Provided header: \"%%MatrixMarket matrix array complex general garbage\"");
    // No size line.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general\n% Random garbage.\n\n", "failed to find the matrix size.");
    // Too few numbers in the size line.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1\n1\n", "Provided line: \"1\"");
    // Too many numbers in the size line.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1 1 1\n1\n", "Provided line: \"1 1 1\"");
    // Sizes that cannot be parsed.
    // Text.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n2 x\n1 2 3 4\n", "Provided value: \"x\"");
    // Negative.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n-1 -1\n1\n", "Provided value: \"-1\"");
    // Floating point.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1.0 1.0\n1\n", "Provided value: \"1.0\"");
    // Too large to fit into std::size_t.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n99999999999999999999999 99999999999999999999999\n1\n", "Provided value: \"99999999999999999999999\"");
    // Mismatching size, i.e. non-square matrix.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n2 3\n1 2 3 4 5 6\n", "The provided matrix is 2x3.");
    // Sizes that are rejected by hmeigens::detail::validateSize.
    // 0.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n0 0\n", "Size 0 is invalid for a matrix.");
    // Larger than hmeigens::maxMatrixSize.
    const std::string sizeOverLimit = std::to_string(hmeigens::maxMatrixSize+1);
    checkRejectsMM<std::length_error>("%%MatrixMarket matrix array real general\n" + sizeOverLimit + " " + sizeOverLimit + "\n1\n", "A " + sizeOverLimit + "x" + sizeOverLimit + " matrix cannot be created.");
    // Missing entry.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n2 2\n1 2 3\n", "The matrix is 2x2.\n---> Issue: entry number 4 at row 2, column 2.");
    // Missing imaginary part.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general\n1 1\n67\n", "The matrix is 1x1.\n---> Issue: entry number 1 at row 1, column 1.");
    // Positioning check: the missing element of the matrix in the column-major text is identified by its coordinates as expected.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n3 3\n1 4 7\n2 5 8\n", "The matrix is 3x3.\n---> Issue: entry number 7 at row 1, column 3.");
    // Invalid entries for the numbers.
    // Algebraic form complex.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general\n1 1\n1 2i\n", "incorrectly formatted entry.\n---> Issue: entry number 1 at row 1, column 1.");
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1 1\n1+i\n", "incorrectly formatted entry.\n---> Issue: entry number 1 at row 1, column 1.");
    // Comma separator.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general\n1 1\n1,2 3\n", "incorrectly formatted entry.\n---> Issue: entry number 1 at row 1, column 1.");
    // Text.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1 1\nx\n", "incorrectly formatted entry.\n---> Issue: entry number 1 at row 1, column 1.");
    // Positioning check: the correct entry is reported as wrong.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array complex general\n2 2\n1 2\n5 6\n4x2 67\n7 8\n", "incorrectly formatted entry.\n---> Issue: entry number 3 at row 1, column 2.");
    // Trailing text.
    // Too many entries.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1 1\n1 2\n", "Unexpected text after last entry: \"2\"");
    // Comment after the body.
    checkRejectsMM<std::invalid_argument>("%%MatrixMarket matrix array real general\n1 1\n42\n% Comment after the body.\n", "Unexpected text after last entry: \"%\"");
}

/* --------------------------------------------- */
/* ---- hmeigens::detail::readPlainMatrix ------ */
/* --------------------------------------------- */
//
TEST_CASE("Matrix I/O helpers test: valid plain format text is parsed correctly.", "[matrix_io_helpers][detail][readPlainMatrix]") {
    // GIVEN text representing a square matrix in the plain format
    // WHEN  hmeigens::detail::readPlainMatrix parses it
    // THEN  the matrix holds the expected entries in row-major order
    //
    // The tolerance here is 0 ULPs as all chosen elements are either exactly representable in both double and float or rounded to the same value in literal and text.
    //
    // Real.
    std::istringstream testInput1{"1 2\n3 4\n"};
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)},
         {HMS(3.), HMS(0.)}, {HMS(4.), HMS(0.)}}
    };
    checkMatrixULPs(hmeigens::detail::readPlainMatrix(testInput1), testMatrixExpected1, 0);
    // 1x1, no \n at EOF (allowed).
    std::istringstream testInput2{"42"};
    const hmeigens::SquareMatrix testMatrixExpected2{{{HMS(42.), HMS(0.)}}};
    checkMatrixULPs(hmeigens::detail::readPlainMatrix(testInput2), testMatrixExpected2, 0);
    // Fors accepted by hmeigens::parseComplex.
    std::istringstream testInput3{"1,2 3i .4\n5+6i 7e7 8.i \n9e-1,9e1 -i +i\n"};
    const hmeigens::SquareMatrix testMatrixExpected3{
        {{HMS(1.), HMS(2.)}, {HMS(0.), HMS(3.)}, {HMS(.4), HMS(0.)},
         {HMS(5.), HMS(6.)}, {HMS(7e7), HMS(0.)}, {HMS(0.), HMS(8.)},
         {HMS(9.e-1), HMS(9.e1)}, {HMS(0.), HMS(-1.)}, {HMS(0.), HMS(1.)}}
    };
    checkMatrixULPs(hmeigens::detail::readPlainMatrix(testInput3), testMatrixExpected3, 0);
    // Blank lines before, between, and after the rows.
    // Same expected value as case 1.
    std::istringstream testInput4{"\n \t\n1 2\n\n3 4\n\n"};
    checkMatrixULPs(hmeigens::detail::readPlainMatrix(testInput4), testMatrixExpected1, 0);
    // Random types of whitespace and line endings.
    // Same expected value as case 1.
    std::istringstream testInput5{"1\t 2 \r\n3  4\r\n"};
    checkMatrixULPs(hmeigens::detail::readPlainMatrix(testInput5), testMatrixExpected1, 0);
}

TEST_CASE("Matrix I/O helpers test: invalid text in the plain format throws.", "[matrix_io_helpers][detail][readPlainMatrix]") {
    // GIVEN text that is NOT a square matrix in the plain format
    // WHEN  hmeigens::detail::readPlainMatrix parses it
    // THEN  it throws the expected exception with the expected message
    //
    // Empty.
    checkRejectsPlain<std::invalid_argument>("", "the input is blank.");
    // Only blank lines.
    checkRejectsPlain<std::invalid_argument>(" \n\t\n\n", "the input is blank.");
    // Invalid entries.
    checkRejectsPlain<std::invalid_argument>("1 x\n3 4\n", "entry number 2 at line 1.");
    checkRejectsPlain<std::invalid_argument>("% 67\n1\n", "entry number 1 at line 1.");
    checkRejectsPlain<std::invalid_argument>("weewoo\n1\n", "entry number 1 at line 1.");
    // Positioning check: blank lines are counted, so the message points at the line in the text.
    checkRejectsPlain<std::invalid_argument>("\n\n1 2\n3 x\n", "entry number 2 at line 4.");
    // Rows that don't match the first one.
    // Shorter.
    checkRejectsPlain<std::invalid_argument>("1 2\n3\n", "Entries in the first row: 2.\n---> Entries in line 2: 1.");
    // Longer.
    checkRejectsPlain<std::invalid_argument>("\n\n1 2\n3 4 5\n", "Entries in the first row: 2.\n---> Entries in line 4: 3.");
    // Non-square matrices.
    // A single row.
    checkRejectsPlain<std::invalid_argument>("42 67\n", "The provided matrix is 1x2.");
    // More columns than rows.
    checkRejectsPlain<std::invalid_argument>("1 2 3\n4 5 6\n", "The provided matrix is 2x3.");
    // More rows than columns.
    checkRejectsPlain<std::invalid_argument>("1 2\n3 4\n5 6\n", "The provided matrix is 3x2.");
}

#undef HMS
