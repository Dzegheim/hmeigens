// Test file for detail/matrix_io_helpers.hpp/.cpp.
// Sections:
// - test cases:
//      - hmeigens::detail::toLower.
#include "hmeigens/detail/matrix_io_helpers.hpp"

#include <catch2/catch_test_macros.hpp>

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
    // Non-ASCII. The "È" is two negative bytes for a signed char, the conversion to unsigned prevents them from getting to std::tolower.
    CHECK(hmeigens::detail::toLower("OGGI È una Bella giornata") == "oggi È una bella giornata");
}
