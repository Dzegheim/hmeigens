// Test file for the header-only argparse.hpp.
// Sections:
// - helpers;
// - test cases:
//      - hmeigens::parseTolerance;
//      - hmeigens::parseLimit.
#include "hmeigens/argparse.hpp"
#include "hmeigens/scalar.hpp"

#include "comparison_helpers.hpp"

#include <string>
#include <string_view>
#include <cstdint>       // For std::uint64_t
#include <stdexcept>     // For std::invalid_argument

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

// Readability of tests.
#define HMS HMEIGENS_MAKE_SCALAR
using hmeigens::test::checkRealULPs;

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This is a helper function to test whether text that is not supposed to be a tolerance factor:
// - throws;
// - throws the correct exception;
// - throws with a message containing the expected text.
static void checkRejectsTolerance(std::string_view testString, std::string_view expectedText) {
    CAPTURE(testString, expectedText);
    CHECK_THROWS_MATCHES(
        hmeigens::parseTolerance(testString),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(
            Catch::Matchers::ContainsSubstring(std::string{expectedText})
        )
    );
    return;
}

// This is a helper function to test whether text that is not supposed to be a limit:
// - throws;
// - throws the correct exception;
// - throws with a message containing the expected text.
static void checkRejectsLimit(std::string_view testString, std::string_view testName, std::string_view expectedText) {
    CAPTURE(testString, expectedText);
    CHECK_THROWS_MATCHES(
        hmeigens::parseLimit(testString, testName),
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
/* ---------- hmeigens::parseTolerance --------- */
/* --------------------------------------------- */
//
TEST_CASE("Argument parsing test: a valid tolerance factor is read correctly.", "[argparse][parseTolerance]") {
    // GIVEN text holding a valid hmeigens::Scalar
    // WHEN  hmeigens::parseTolerance reads it
    // THEN  it returns the expected number
    //
    // 0 ULPs tolerance as the values are all exact.
    //
    // Positive.
    checkRealULPs(hmeigens::parseTolerance("0.5"), HMS(0.5), 0);
    // Negative.
    checkRealULPs(hmeigens::parseTolerance("-2.5"), HMS(2.5), 0);
}

TEST_CASE("Argument parsing test: an invalid tolerance factor is rejected.", "[argparse][parseTolerance]") {
    // GIVEN text that is NOT a valid hmeigens::Scalar
    // WHEN  hmeigens::parseTolerance reads it
    // THEN  it throws the expected exception with the expected message
    //
    // Text before or after the number.
    checkRejectsTolerance("67a", "Invalid tolerance factor.\n---> Provided value: \"67a\".");
    checkRejectsTolerance("b67", "Invalid tolerance factor.\n---> Provided value: \"b67\".");
    // Out of range in both double and float.
    checkRejectsTolerance("1e40000", "Invalid tolerance factor.\n---> Provided value: \"1e40000\".");
    // Not finite.
    checkRejectsTolerance("inf", "Invalid tolerance factor: the value is not finite.\n---> Provided value: \"inf\".");
    checkRejectsTolerance("NaN", "Invalid tolerance factor: the value is not finite.\n---> Provided value: \"NaN\".");
}

/* --------------------------------------------- */
/* ------------ hmeigens::parseLimit ----------- */
/* --------------------------------------------- */
//
TEST_CASE("Argument parsing test: a valid limit is read correctly.", "[argparse][parseLimit]") {
    // GIVEN text containing only unsigned integers that fit into std::uint64_t
    // WHEN  hmeigens::parseLimit reads it
    // THEN  it returns the expected number
    CHECK(hmeigens::parseLimit("67", "name") == std::uint64_t{67});
}

TEST_CASE("Argument parsing test: an invalid limit is rejected.", "[argparse][parseLimit]") {
    // GIVEN text containing anything but an unsigned integer that fits into std::uint64_t
    // WHEN  hmeigens::parseLimit reads it
    // THEN  it throws the expected exception with the expected message
    //
    // Text before or after the number.
    checkRejectsLimit("a67", "name1", "Invalid name1.\n---> Provided value: \"a67\".");
    checkRejectsLimit("67b", "", "Invalid .\n---> Provided value: \"67b\".");
    // Negative.
    checkRejectsLimit("-1", "stall limit", "Invalid stall limit.\n---> Provided value: \"-1\".");
    // Way too large to fit into std::uint64_t.
    checkRejectsLimit("10000000000000000000000000000000000000000000000000000000000", "stall limit", "Invalid stall limit.\n---> Provided value: \"10000000000000000000000000000000000000000000000000000000000\".");
}

#undef HMS
