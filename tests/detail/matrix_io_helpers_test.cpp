// Test file for detail/matrix_io_helpers.hpp/.cpp.
// Sections:
// - helpers;
// - test cases:
//      - hmeigens::detail::toLower;
//      - hmeigens::detail::parseDimension.
#include "hmeigens/detail/matrix_io_helpers.hpp"

#include <string>
#include <string_view>
#include <cstddef>       // For std::size_t
#include <stdexcept>     // For std::invalid_argument
#include <limits>        // For std::numeric_limits

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This is a helper function to test whether text that is not supposed to be a dimension:
// - throws;
// - throws the correct exception;
// - throws with a message containing the expected text.
static void checkRejects(std::string_view testString, std::string_view expectedText) {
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
    checkRejects("", "\"\"");
    // Leading signs.
    checkRejects("-2", "-2");
    checkRejects("+3", "+3");
    // Decimals.
    checkRejects("7.6", "7.6");
    // Exponent.
    checkRejects("1e6", "1e6");
    // Whitespace.
    checkRejects(" 42", " 42");
    checkRejects("42 ", "42 ");
    checkRejects("4 2", "4 2");
    // Garbage.
    checkRejects("abc", "abc");
    checkRejects("1abc", "1abc");
    // Text that needs escaping.
    checkRejects("\n1\n", "\\n1\\n");
    // Huuuuuge value. Too big to fit into std::size_t.
    checkRejects("10000000000000000000000000000000000000000000000000000000000", "10000000000000000000000000000000000000000000000000000000000");
}
