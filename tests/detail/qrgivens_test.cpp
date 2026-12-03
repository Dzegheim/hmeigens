// Test file for qrgivens.hpp/.cpp.
// Sections:
// - constants;
// - test cases:
//      - hmeigens::detail::shiftWilkinson;
//      - hmeigens::detail::shiftExceptional;
//      - hmeigens::detail::applyShiftInPlace.
#include "hmeigens/detail/qrgivens.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/square_matrix.hpp"

#include "../comparison_helpers.hpp"

#include <limits>       // For std::numeric_limits
#include <cstdint>      // For std::uint64_t

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

// Readability of tests.
using hmeigens::test::checkComplexAbs;
using hmeigens::test::checkRealAbs;
using hmeigens::test::checkMatrixULPs;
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

/* -------------------------------------------------- */
/* ------- hmeigens::detail::shiftExceptional ------- */
/* -------------------------------------------------- */
//
// Note: all the tests of this function are value tests. It does not access the individual elements of the matrix, but just computes the norm of the sub-block, whose correctness is tested elsewhere and here just affects the value.
//
TEST_CASE("Exceptional shift test: the shift is the expected value.", "[qrgivens][detail][shiftExceptional]") {
    // GIVEN a matrix
    // WHEN  the exceptional shift is computed on it
    // THEN  it is the expected value
    //
    // Tolerance is the same as for the Wilkinson shift tests.
    // Here the "size of the expected value" is the absolute value of the largest part of the expected complex number.
    //
    using hmeigens::detail::shiftExceptional;
    // Degenerate case: null matrix. Must be exact.
    checkComplexAbs(
        shiftExceptional(hmeigens::SquareMatrix{5}, 3, 5, 80),
        HMS(0.),
        0
    );
    //
    // Here the matrix has elements so that the norm of every sub-block is exact. The norms are respectively 3., 5., 13., 85. for last 0, 1, 2, 3.
    const hmeigens::SquareMatrix testMatrix{
        {HMS(3.), HMS(4.), HMS(12.), HMS(84.),
         HMS(0.), HMS(0.), HMS(0.),  HMS(0.),
         HMS(0.), HMS(0.), HMS(0.),  HMS(0.),
         HMS(0.), HMS(0.), HMS(0.),  HMS(0.)}
    };
    // All expected values are computed by hand from the formula
    // sigma = ||M||/(n+chi)*(1-a; a),
    // where a = chi/(attemptsLimit+1), n=last+1, and chi is attempt.
    //
    // Here last = 2, attemptsLimit = 5.
    // Various values of attempt: 1 to 5 in order.
    const auto expected1 = hmeigens::Complex{HMS(65.)/HMS(24.), HMS(13.)/HMS(24.)};
    const auto expected2 = hmeigens::Complex{HMS(26.)/HMS(15.), HMS(13.)/HMS(15.)};
    const auto expected3 = hmeigens::Complex{HMS(13.)/HMS(12.), HMS(13.)/HMS(12.)};
    const auto expected4 = hmeigens::Complex{HMS(13.)/HMS(21.), HMS(26.)/HMS(21.)};
    const auto expected5 = hmeigens::Complex{HMS(13.)/HMS(48.), HMS(65.)/HMS(48.)};
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 1, 5),
        expected1,
        testTolerance*expected1.real()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 2, 5),
        expected2,
        testTolerance*expected2.real()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 3, 5),
        expected3,
        testTolerance*expected3.real()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 4, 5),
        expected4,
        testTolerance*expected4.imag()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 5, 5),
        expected5,
        testTolerance*expected5.imag()
    );
    // Here attempt = 1, attemptsLimit = 5.
    // Various values of last: 0 to 3 in order.
    const auto expected6 = hmeigens::Complex{HMS(5.)/HMS(4.), HMS(1.)/HMS(4.)};
    const auto expected7 = hmeigens::Complex{HMS(25.)/HMS(18.), HMS(5.)/HMS(18.)};
    // Same as expected1. Left commented for completeness.
    //const auto expected8 = hmeigens::Complex{HMS(65.)/HMS(24.), HMS(13.)/HMS(24.)};
    const auto expected9 = hmeigens::Complex{HMS(85.)/HMS(6.), HMS(17.)/HMS(6.)};
    checkComplexAbs(
        shiftExceptional(testMatrix, 0, 1, 5),
        expected6,
        testTolerance*expected6.real()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 1, 1, 5),
        expected7,
        testTolerance*expected7.real()
    );
    //checkComplexAbs(
    //    shiftExceptional(testMatrix, 2, 1, 5),
    //    expected8,
    //    testTolerance*expected8.real()
    //);
    checkComplexAbs(
        shiftExceptional(testMatrix, 3, 1, 5),
        expected9,
        testTolerance*expected9.real()
    );
    // Here attempt = 1, last = 3.
    // Various values of attemptsLimit: 1 and 2.
    const auto expected10 = hmeigens::Complex{HMS(17.)/HMS(2.), HMS(17.)/HMS(2.)};
    const auto expected11 = hmeigens::Complex{HMS(34.)/HMS(3.), HMS(17.)/HMS(3.)};
    checkComplexAbs(
        shiftExceptional(testMatrix, 3, 1, 1),
        expected10,
        testTolerance*expected10.real()
    );
    checkComplexAbs(
        shiftExceptional(testMatrix, 3, 1, 2),
        expected11,
        testTolerance*expected11.real()
    );
    // No wraparound: attemptsLimit is the largest it can be.
    // Here attempt = 1, last = 2.
    const auto max = std::numeric_limits<std::uint64_t>::max();
    const auto uismax = static_cast<hmeigens::Scalar>(max);
    const auto expected12 = hmeigens::Complex{HMS(13.)/HMS(4.), HMS(13.)/HMS(4.)/(uismax+HMS(1.))};
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 1, max),
        expected12,
        testTolerance*expected12.real()
    );
}

/* -------------------------------------------------- */
/* ------ hmeigens::detail::applyShiftInPlace ------- */
/* -------------------------------------------------- */
//
// Tolerance here is 0 as the operations are correctly rounded, performed on exactly representable values, and have exactly representable results.
//
TEST_CASE("Shift test: the shift is applied in the correct location and gives the correct results.", "[qrgivens][detail][applyShiftInPlace]") {
    // GIVEN a matrix and various shifts
    // WHEN  hmeigens::detail::applyShiftInPlace applies those shifts
    // THEN  only the correct positions are altered and the results are correct
    //
    // After every shift check, the shift is applied again with opposite sign, and the matrix is compared with the reference one.
    const hmeigens::SquareMatrix testMatrixReference{
        {{HMS(1.), HMS(-1.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},   {HMS(6.), HMS(-6.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
    };
    auto testMatrix = testMatrixReference;
    const hmeigens::Complex shift{HMS(20.), HMS(10.)};
    // Null shift. The matrix must be unchanged.
    hmeigens::detail::applyShiftInPlace(testMatrix, HMS(0.), 0);
    checkMatrixULPs(
        testMatrix,
        testMatrixReference,
        0
    );
    // Last = 0.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(-19.), HMS(-11.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},   {HMS(6.), HMS(-6.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
    };
    hmeigens::detail::applyShiftInPlace(testMatrix, shift, 0);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected1,
        0
    );
    hmeigens::detail::applyShiftInPlace(testMatrix, -shift, 0);
    checkMatrixULPs(
        testMatrix,
        testMatrixReference,
        0
    );
    // Last = 1.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(-19.), HMS(-11.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},   {HMS(-14.), HMS(-16.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
    };
    hmeigens::detail::applyShiftInPlace(testMatrix, shift, 1);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected2,
        0
    );
    hmeigens::detail::applyShiftInPlace(testMatrix, -shift, 1);
    checkMatrixULPs(
        testMatrix,
        testMatrixReference,
        0
    );
    // Last = 2.
    const hmeigens::SquareMatrix testMatrixExpected3{
        {{HMS(-19.), HMS(-11.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},   {HMS(-14.), HMS(-16.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(-9.), HMS(-21.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
    };
    hmeigens::detail::applyShiftInPlace(testMatrix, shift, 2);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected3,
        0
    );
    hmeigens::detail::applyShiftInPlace(testMatrix, -shift, 2);
    checkMatrixULPs(
        testMatrix,
        testMatrixReference,
        0
    );
    // Last = 3.
    const hmeigens::SquareMatrix testMatrixExpected4{
        {{HMS(-19.), HMS(-11.)},   {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},   {HMS(-14.), HMS(-16.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},   {HMS(10.), HMS(-10.)}, {HMS(-9.), HMS(-21.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)}, {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(-4.), HMS(-26.)}}
    };
    hmeigens::detail::applyShiftInPlace(testMatrix, shift, 3);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected4,
        0
    );
    hmeigens::detail::applyShiftInPlace(testMatrix, -shift, 3);
    checkMatrixULPs(
        testMatrix,
        testMatrixReference,
        0
    );
}

#undef HMS
