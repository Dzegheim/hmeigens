// Test file for qrgivens.hpp/.cpp.
// Sections:
// - constants;
// - test cases:
//      - hmeigens::detail::shiftWilkinson.
#include "hmeigens/detail/qrgivens.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/square_matrix.hpp"

#include "../comparison_helpers.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

// Readability of tests.
using hmeigens::test::checkComplexAbs;
using hmeigens::test::checkRealAbs;
#define HMS HMEIGENS_MAKE_SCALAR

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The names of the values cited in the comments and the formulas that are referenced are those used in the documentation of hmeigens::makeUpperTriangularInPlace in eigenvalues_solver.hpp.

/* --------------------------------------------- */
/* ----------------- Constants ----------------- */
/* --------------------------------------------- */
//
// Base tolerance for the tests.
// See householder_test.cpp for the reasoning.
// IMPORTANT: this value must be multiplied by the size of the expected value.
constexpr hmeigens::Scalar testTolerance = HMS(100.)*hmeigens::epsilon;

/* -------------------------------------------------- */
/* ------------------- Test cases ------------------- */
/* -------------------------------------------------- */
//
/* -------------------------------------------------- */
/* -------- hmeigens::detail::shiftWilkinson -------- */
/* -------------------------------------------------- */
//
TEST_CASE("Wilkinson shift test: the shift is the expected value.", "[qrgivens][detail][shiftWilkinson]") {
    // GIVEN a matrix
    // WHEN  hmeigens::detail::shiftWilkinson computes the shift
    // THEN  the value is the expected one
    //
    // Another case verifies that the function takes the correct portion of the matrix as input. Here all cases are 2x2 for brevity.
    // Here q and delta are those described in the function's definition in qrgivens.cpp.
    //
    // Triangulars. Expected is the bottom right entry.
    // Null.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(0.), HMS(0.), HMS(0.), HMS(0.)}},
            1
        ),
        HMS(0.),
        testTolerance
    );
    // Upper.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(1.), HMS(5.), HMS(0.), HMS(3.)}},
            1
        ),
        HMS(3.),
        testTolerance*HMS(3.)
    );
    // Lower.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(4.), HMS(0.), HMS(7.), HMS(-1.)}},
            1
        ),
        HMS(-1.),
        testTolerance
    );
    // Value where q comes out 0.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(-2.), HMS(5.), HMS(0.), HMS(-2.)}},
            1
        ),
        HMS(-2.),
        testTolerance*HMS(2.)
    );
    // Generic block.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{
                {{HMS(3.), HMS(-1.)}, {HMS(2.), HMS(0.)},
                 {HMS(0.), HMS(-2.)}, {HMS(2.), HMS(0.)}}
            },
            1
        ),
        {HMS(1.), HMS(1.)},
        testTolerance*HMS(2.) // Would be sqrt(2), nothing is lost.
    );
    // Cases where the eigenvalues are equidistant.
    // Here they are 3. and -1., and either would be correct.
    // The code returns -1., but the check verifies it's one of them.
    const auto s1 = hmeigens::detail::shiftWilkinson(
        hmeigens::SquareMatrix{{HMS(1.), HMS(4.), HMS(1.), HMS(1.)}},
        1
    );
    CHECK_THAT(
        s1.real(),
        Catch::Matchers::WithinAbs(HMS(3.), testTolerance*HMS(3.)) or
        Catch::Matchers::WithinAbs(HMS(-1.), testTolerance)
    );
    checkRealAbs(s1.imag(), HMS(0.), testTolerance);
    // Here the eigenvalues are 2+2i and 2-2i. The code returns 2-2i.
    const auto s2 = hmeigens::detail::shiftWilkinson(
        hmeigens::SquareMatrix{{HMS(3.), HMS(-5.), HMS(1.), HMS(1.)}},
        1
    );
    checkRealAbs(s2.real(), HMS(2.), testTolerance*HMS(2.));
    CHECK_THAT(
        s2.imag(),
        Catch::Matchers::WithinAbs(HMS(2.), testTolerance*HMS(2.)) or
        Catch::Matchers::WithinAbs(HMS(-2.), testTolerance*HMS(2.))
    );
    // Cases with a large difference among the components. Here severe cancellation could occur.
    // Case +delta.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(1e8), HMS(1.), HMS(1.), HMS(0.)}},
            1
        ),
        HMS(-1e-8),
        testTolerance*HMS(1e-8)
    );
    // Case -delta.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(-1e8), HMS(1.), HMS(1.), HMS(0.)}},
            1
        ),
        HMS(1e-8),
        testTolerance*HMS(1e-8)
    );
    // An imaginary element.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{{HMS(0.), HMS(1e8)}, HMS(1.), HMS(1.), HMS(0.)}},
            1
        ),
        {HMS(0.), HMS(1e-8)},
        testTolerance*HMS(1e-8)
    );
    // Cases with duplicate eigenvalues.
    // Real.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(3.), HMS(1.), HMS(-1.), HMS(1.)}},
            1
        ),
        HMS(2.),
        testTolerance*HMS(2.)
    );
    // Complex.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{
                {{HMS(1.), HMS(1.)}, {HMS(1.), HMS(0.)},
                 {HMS(-1.), HMS(0.)}, {HMS(-1.), HMS(1.)}}
            },
            1
        ),
        {HMS(0.), HMS(1.)},
        testTolerance
    );
    // Already diagonal.
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(
            hmeigens::SquareMatrix{{HMS(2.), HMS(0.), HMS(0.), HMS(2.)}},
            1
        ),
        HMS(2.),
        testTolerance*HMS(2.)
    );
}

TEST_CASE("Wilkinson shift test: the shift is computed on the correct part of the matrix.", "[qrgivens][detail][shiftWilkinson]") {
    // GIVEN a matrix
    // WHEN  hmeigens::detail::shiftWilkinson computes the shift
    // THEN  the block the shift is computed on is the expected one
    const auto k = HMS(1e6);
    hmeigens::SquareMatrix testMatrix{
        {k, k, k, k,
        k, k, k, k,
        k, k, k, k,
        k, k, k, k}
    };
    // Only 4 specific elements are replaced, and the value of the shift is computed on the expected block.
    // Last = 1.
    testMatrix(0, 0) = HMS(4.);
    testMatrix(0, 1) = HMS(1.);
    testMatrix(1, 0) = HMS(2.);
    testMatrix(1, 1) = HMS(3.);
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(testMatrix, 1),
        HMS(2.),
        testTolerance*HMS(2.)
    );
    testMatrix(0, 0) = k;
    testMatrix(0, 1) = k;
    testMatrix(1, 0) = k;
    testMatrix(1, 1) = k;
    // Last = 2.
    testMatrix(1, 1) = HMS(4.);
    testMatrix(1, 2) = HMS(1.);
    testMatrix(2, 1) = HMS(2.);
    testMatrix(2, 2) = HMS(3.);
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(testMatrix, 2),
        HMS(2.),
        testTolerance*HMS(2.)
    );
    testMatrix(1, 1) = k;
    testMatrix(1, 2) = k;
    testMatrix(2, 1) = k;
    testMatrix(2, 2) = k;
    // Last = 3.
    testMatrix(2, 2) = HMS(4.);
    testMatrix(2, 3) = HMS(1.);
    testMatrix(3, 2) = HMS(2.);
    testMatrix(3, 3) = HMS(3.);
    checkComplexAbs(
        hmeigens::detail::shiftWilkinson(testMatrix, 3),
        HMS(2.),
        testTolerance*HMS(2.)
    );
}

#undef HMS
