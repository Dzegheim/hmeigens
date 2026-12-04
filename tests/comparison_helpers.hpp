// Header-only collection of functions used by the tests to compare floating-point values.
// Contents:
// - hmeigens::test::checkRealULPs;
// - hmeigens::test::checkComplexULPs;
// - hmeigens::test::checkRealAbs;
// - hmeigens::test::checkComplexAbs;
// - hmeigens::test::checkMatrixULPs;
// - hmeigens::test::checkMatrixAbs.
#ifndef HMEIGENS_TEST_COMPARISON_HELPERS_HPP
#define HMEIGENS_TEST_COMPARISON_HELPERS_HPP

#include "hmeigens/scalar.hpp"
#include "hmeigens/square_matrix.hpp"

#include <cstddef>     // For std::size_t
#include <cstdint>     // For std::uint64_t

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

namespace hmeigens::test {

    // This helper checks that two real numbers are within the expected tolerance of one another in ULPs.
    inline void checkRealULPs(
        // The value to be checked.
        const Scalar toCheck,
        // The expected value.
        const Scalar expected,
        // How many ULPs they can be apart.
        const std::uint64_t toleranceULPs
    );
    
    // This helper checks that both the real and the imaginary part of two complex numbers are within the expected tolerance of one another in ULPs.
    inline void checkComplexULPs(
        // The value to be checked.
        const Complex toCheck,
        // The expected value.
        const Complex expected,
        // How many ULPs can each part (re, im) be apart.
        const std::uint64_t toleranceULPs);

    // This helper checks that two real numbers are within the expected tolerance of one another in absolute value.
    inline void checkRealAbs(
        // The value to be checked.
        const Scalar toCheck,
        // The expected value.
        const Scalar expected,
        // How much they can be apart.
        const Scalar tolerance
    );
    
    // This helper checks that both the real and the imaginary part of two complex numbers are within the expected tolerance of one another in absolute value.
    inline void checkComplexAbs(
        // The value to be checked.
        const Complex toCheck,
        // The expected value.
        const Complex expected,
        // How much can each part (re, im) be apart.
        const Scalar tolerance);

    // This helper checks that two matrices are element-by-element within toleranceULPs of each other.
    inline void checkMatrixULPs(
        // The matrix to be checked.
        const SquareMatrix& toCheck,
        // The expected matrix.
        const SquareMatrix& expected,
        // How many ULPs can each part (re, im) of each element be apart.
        const std::uint64_t toleranceULPs
    );

    // This helper checks that two matrices are element-by-element within the expected tolerance of one another in absolute value.
    inline void checkMatrixAbs(
        // The matrix to be checked.
        const SquareMatrix& toCheck,
        // The expected matrix.
        const SquareMatrix& expected,
        // How much can each part (re, im) of each element be apart.
        const Scalar tolerance
    );

}

/* ----------------------------- */
/* -------- Definitions -------- */
/* ----------------------------- */
//
// All functions are fully documented at their declarations.
//
inline void hmeigens::test::checkRealULPs(const hmeigens::Scalar toCheck, const hmeigens::Scalar expected, const std::uint64_t toleranceULPs) {
    CAPTURE(toCheck, expected, toleranceULPs);
    CHECK_THAT(
        toCheck,
        Catch::Matchers::WithinULP(expected, toleranceULPs)
    );
    return;
}

inline void hmeigens::test::checkComplexULPs(const hmeigens::Complex toCheck, const hmeigens::Complex expected, const std::uint64_t toleranceULPs) {
    CAPTURE(toCheck, expected, toleranceULPs);
    // Real part check.
    hmeigens::test::checkRealULPs(toCheck.real(), expected.real(), toleranceULPs);
    // Imaginary part check.
    hmeigens::test::checkRealULPs(toCheck.imag(), expected.imag(), toleranceULPs);
    return;
}

inline void hmeigens::test::checkRealAbs(const hmeigens::Scalar toCheck, const hmeigens::Scalar expected, const hmeigens::Scalar tolerance) {
    CAPTURE(toCheck, expected, tolerance);
    CHECK_THAT(
        toCheck,
        Catch::Matchers::WithinAbs(expected, tolerance)
    );
    return;
}

inline void hmeigens::test::checkComplexAbs(const hmeigens::Complex toCheck, const hmeigens::Complex expected, const hmeigens::Scalar tolerance) {
    CAPTURE(toCheck, expected, tolerance);
    // Real part check.
    hmeigens::test::checkRealAbs(toCheck.real(), expected.real(), tolerance);
    // Imaginary part check.
    hmeigens::test::checkRealAbs(toCheck.imag(), expected.imag(), tolerance);
    return;
}

inline void hmeigens::test::checkMatrixULPs(const hmeigens::SquareMatrix& toCheck, const hmeigens::SquareMatrix& expected, const std::uint64_t toleranceULPs) {
    REQUIRE(toCheck.size() == expected.size());
    for (std::size_t row = 0; row < toCheck.size(); ++row) {
        for (std::size_t col = 0; col < toCheck.size(); ++col) {
            CAPTURE(row, col);
            hmeigens::test::checkComplexULPs(
                toCheck(row, col),
                expected(row, col),
                toleranceULPs
            );
        }
    }
    return;
}

inline void hmeigens::test::checkMatrixAbs(const hmeigens::SquareMatrix& toCheck, const hmeigens::SquareMatrix& expected, const hmeigens::Scalar tolerance) {
    REQUIRE(toCheck.size() == expected.size());
    for (std::size_t row = 0; row < toCheck.size(); ++row) {
        for (std::size_t col = 0; col < toCheck.size(); ++col) {
            CAPTURE(row, col);
            hmeigens::test::checkComplexAbs(
                toCheck(row, col),
                expected(row, col),
                tolerance
            );
        }
    }
    return;
}

#endif
