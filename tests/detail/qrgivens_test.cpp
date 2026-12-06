// Test file for qrgivens.hpp/.cpp.
// Sections:
// - constants;
// - test cases:
//      - hmeigens::detail::shiftWilkinson;
//      - hmeigens::detail::shiftExceptional;
//      - hmeigens::detail::applyShiftInPlace;
//      - hmeigens::detail::getGivens;
//      - hmeigens::detail::applyLeftGivensInPlace;
//      - hmeigens::detail::applyRightGivensInPlace.
#include "hmeigens/detail/qrgivens.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/square_matrix.hpp"

#include "../comparison_helpers.hpp"

#include <limits>       // For std::numeric_limits
#include <cstdint>      // For std::uint64_t
#include <cmath>        // For std::sqrt, std::abs
#include <complex>      // For std::conj
#include <algorithm>    // For std::max
#include <tuple>        // For std::get

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

// Readability of tests.
using hmeigens::test::checkRealAbs;
using hmeigens::test::checkComplexAbs;
using hmeigens::test::checkMatrixAbs;
using hmeigens::test::checkRealULPs;
using hmeigens::test::checkComplexULPs;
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

constexpr hmeigens::Scalar max = std::numeric_limits<hmeigens::Scalar>::max();
constexpr hmeigens::Scalar denormMin = std::numeric_limits<hmeigens::Scalar>::denorm_min();

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This helper builds a full Givens matrix to test both the left and right application functions.
// The matrix is built starting from the identity, and then changing the four required elements from the parameters.
static hmeigens::SquareMatrix buildGivensForTesting(const hmeigens::detail::Givens& givens, const std::size_t size, const std::size_t index) {
    hmeigens::SquareMatrix rotation = hmeigens::SquareMatrix::identity(size);
    const auto& c = std::get<0>(givens);
    const auto& s = std::get<1>(givens);
    rotation(index, index) = c;
    rotation(index, index+1) = s;
    rotation(index+1, index) = -std::conj(s);
    rotation(index+1, index+1) = c;
    return rotation;
}

// Important: each applicator assumes some elements have been zeroed by previous applications. The helpers below manually set those elements to 0., so that the matrices can be compared effectively, or the comparisons would be meaningless.

// This helper compares the explicit left application of a Givens matrix to the input matrix against the fast application performed by hmeigens::detail::applyLeftGivensInPlace.
// It must hold that index+1 < matrix.size().
static void checkLeftGivens(const hmeigens::SquareMatrix& matrix, const std::size_t index) {
    auto zeroedMatrix = matrix;
    // The left applicator assumes rows index and index+1 are 0. left of column index.
    for (std::size_t i = 0; i < index; ++i) {
        zeroedMatrix(index, i) = HMS(0.);
        zeroedMatrix(index+1, i) = HMS(0.);
    }
    const auto givens = hmeigens::detail::getGivens(
        zeroedMatrix(index, index),
        zeroedMatrix(index+1, index)
    );
    const auto tolerance = testTolerance*zeroedMatrix.norm();
    const auto rotation = buildGivensForTesting(givens, zeroedMatrix.size(), index);
    const auto expected = rotation.adjoint()*zeroedMatrix;
    auto toCheck = zeroedMatrix;
    hmeigens::detail::applyLeftGivensInPlace(toCheck, givens, index);
    // The left applicator only acts on rows index and index+1, from column index onwards. All other elements must be untouched.
    // First index rows: untouched.
    for (std::size_t i = 0; i < index; ++i) {
        for (std::size_t j = 0; j < toCheck.size(); ++j) {
            INFO("Before row index.");
            CAPTURE(i, j);
            checkComplexULPs(
                toCheck(i, j),
                zeroedMatrix(i, j),
                0
            );
        }
    }
    // The two affected rows.
    // First index columns: untouched.
    for (std::size_t j = 0; j < index; ++j) {
        INFO("At rows index and index+1, before column index.");
        CAPTURE(j);
        checkComplexULPs(
            toCheck(index, j),
            zeroedMatrix(index, j),
            0
        );
        checkComplexULPs(
            toCheck(index+1, j),
            zeroedMatrix(index+1, j),
            0
        );
    }
    // The left applicator manually sets (index, index) and (index+1, index).
    checkComplexULPs(
        toCheck(index, index),
        std::get<2>(givens),
        0
    );
    checkComplexULPs(
        toCheck(index+1, index),
        HMS(0.),
        0
    );
    // Last size()-index-1 columns: checked within absolute tolerance.
    for (std::size_t j = index+1; j < toCheck.size(); ++j) {
        INFO("At rows index and index+1, after column index.");
        CAPTURE(j);
        checkComplexAbs(
            toCheck(index, j),
            expected(index, j),
            tolerance
        );
        checkComplexAbs(
            toCheck(index+1, j),
            expected(index+1, j),
            tolerance
        );
    }
    // Last size-index-2 rows: untouched.
    for (std::size_t i = index+2; i < toCheck.size(); ++i) {
        for (std::size_t j = 0; j < toCheck.size(); ++j) {
            INFO("After row index+1.");
            CAPTURE(i, j);
            checkComplexULPs(
                toCheck(i, j),
                zeroedMatrix(i, j),
                0
            );
        }
    }
    return;
}

// This helper compares the explicit right application of a Givens matrix to the input matrix against the fast application performed by hmeigens::detail::applyRightGivensInPlace.
// It must hold that index+1 < matrix.size().
static void checkRightGivens(const hmeigens::SquareMatrix& matrix, const std::size_t index) {
    auto zeroedMatrix = matrix;
    // The right applicator assumes columns index and index+1 are 0. below row index+1.
    for (std::size_t i = index+2; i < matrix.size(); ++i) {
        zeroedMatrix(i, index) = HMS(0.);
        zeroedMatrix(i, index+1) = HMS(0.);
    }
    const auto givens = hmeigens::detail::getGivens(
        zeroedMatrix(index, index),
        zeroedMatrix(index+1, index)
    );
    const auto tolerance = testTolerance*zeroedMatrix.norm();
    const auto rotation = buildGivensForTesting(givens, zeroedMatrix.size(), index);
    const auto expected = zeroedMatrix*rotation;
    auto toCheck = zeroedMatrix;
    hmeigens::detail::applyRightGivensInPlace(toCheck, givens, index);
    // The right applicator only acts on columns index and index+1 from row 0 to index+1.
    for (std::size_t i = 0; i <= index+1; ++i) {
        // Before column index: untouched.
        for (std::size_t j = 0; j < index; ++j) {
            INFO("Before column index.");
            CAPTURE(i, j);
            checkComplexULPs(
                toCheck(i, j),
                zeroedMatrix(i, j),
                0
            );
        }
        // Columns index and index+1.
        { // Temporary scope so Catch2's happy (INFO and CAPTURE are active until end of scope).
            INFO("At columns index, index+1.");
            CAPTURE(i);
            checkComplexAbs(
                toCheck(i, index),
                expected(i, index),
                tolerance
            );
            checkComplexAbs(
                toCheck(i, index+1),
                expected(i, index+1),
                tolerance
            );
        }
        // After column index+1: untouched.
        for (std::size_t j = index+2; j < toCheck.size(); ++j) {
            INFO("After column index+1.");
            CAPTURE(i, j);
            checkComplexULPs(
                toCheck(i, j),
                zeroedMatrix(i, j),
                0
            );
        }
    }
    // Rest of the matrix: untouched.
    for (std::size_t i = index+2; i < toCheck.size(); ++i) {
        for (std::size_t j = 0; j < toCheck.size(); ++j) {
            INFO("After row index+1.");
            CAPTURE(i, j);
            checkComplexULPs(
                toCheck(i, j),
                zeroedMatrix(i, j),
                0
            );
        }
    }
    return;
}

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
    const auto maxui64 = std::numeric_limits<std::uint64_t>::max();
    const auto uismax = static_cast<hmeigens::Scalar>(maxui64);
    const auto expected12 = hmeigens::Complex{HMS(13.)/HMS(4.), HMS(13.)/HMS(4.)/(uismax+HMS(1.))};
    checkComplexAbs(
        shiftExceptional(testMatrix, 2, 1, maxui64),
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
        {{HMS(-19.), HMS(-11.)}, {HMS(2.), HMS(-2.)},   {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},    {HMS(6.), HMS(-6.)},   {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},    {HMS(10.), HMS(-10.)}, {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)},  {HMS(14.), HMS(-14.)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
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
        {{HMS(-19.), HMS(-11.)}, {HMS(2.), HMS(-2.)},    {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},    {HMS(-14.), HMS(-16.)}, {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},    {HMS(10.), HMS(-10.)},  {HMS(11.), HMS(-11.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)},  {HMS(14.), HMS(-14.)},  {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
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
        {{HMS(-19.), HMS(-11.)}, {HMS(2.), HMS(-2.)},    {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},    {HMS(-14.), HMS(-16.)}, {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},    {HMS(10.), HMS(-10.)},  {HMS(-9.), HMS(-21.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)},  {HMS(14.), HMS(-14.)},  {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-16.)}}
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
        {{HMS(-19.), HMS(-11.)}, {HMS(2.), HMS(-2.)},    {HMS(3.), HMS(-3.)},   {HMS(4.), HMS(-4.)},
         {HMS(5.), HMS(-5.)},    {HMS(-14.), HMS(-16.)}, {HMS(7.), HMS(-7.)},   {HMS(8.), HMS(-8.)},
         {HMS(9.), HMS(-9.)},    {HMS(10.), HMS(-10.)},  {HMS(-9.), HMS(-21.)}, {HMS(12.), HMS(-12.)},
         {HMS(13.), HMS(-13.)},  {HMS(14.), HMS(-14.)},  {HMS(15.), HMS(-15.)}, {HMS(-4.), HMS(-26.)}}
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

/* -------------------------------------------------- */
/* ---------- hmeigens::detail::getGivens ----------- */
/* -------------------------------------------------- */
//
TEST_CASE("Givens rotations test: the values of the rotation components match the expected ones.", "[qrgivens][detail][getGivens]") {
    // GIVEN two complex numbers m1, m2
    // WHEN  hmeigens::detail::getGivens computes c, s, r
    // THEN  the values of the trio are correct
    //
    // All expected values are computed by hand.
    //
    // Manually built identity. Exact result.
    // Case m1 = (0.; 0.), m2 = (0.; 0.).
    const auto [c1, s1, r1] = hmeigens::detail::getGivens(HMS(0.), HMS(0.));
    checkRealULPs(c1, HMS(1.), 0);
    checkComplexULPs(s1, HMS(0.), 0);
    checkComplexULPs(r1, HMS(0.), 0);
    // Already zero below the diagonal, nothing to rotate.
    // Real m1 = (2.; 0.), m2 = (0.; 0.).
    const auto [c2, s2, r2] = hmeigens::detail::getGivens(HMS(2.), HMS(0.));
    checkRealAbs(c2, HMS(1.), testTolerance);
    checkComplexAbs(s2, HMS(0.), testTolerance);
    checkComplexAbs(r2, HMS(2.), testTolerance*HMS(2.));
    // Complex m1 = (3.; 4.), m2 = (0.; 0.).
    const auto [c3, s3, r3] = hmeigens::detail::getGivens(
        {HMS(3.), HMS(4.)},
        {HMS(0.), HMS(0.)}
    );
    checkRealAbs(c3, HMS(1.), testTolerance);
    checkComplexAbs(s3, HMS(0.), testTolerance);
    checkComplexAbs(r3, {HMS(3.), HMS(4.)}, testTolerance*HMS(4.));
    // Special case with m1 = (0.; 0.), generic m2.
    const auto [c4, s4, r4] = hmeigens::detail::getGivens(
        {HMS(0.), HMS(0.)},
        {HMS(4.), HMS(-3.)}
    );
    checkRealAbs(c4, HMS(0.), testTolerance);
    checkComplexAbs(s4, {HMS(-4.)/HMS(5.), HMS(-3.)/HMS(5.)}, testTolerance);
    checkComplexAbs(r4, {HMS(5.), HMS(0.)}, testTolerance*HMS(5.));
    // Generic values.
    // Reals.
    const auto [c5, s5, r5] = hmeigens::detail::getGivens(
        {HMS(3.), HMS(0.)},
        {HMS(4.), HMS(0.)}
    );
    checkRealAbs(c5, HMS(3.)/HMS(5.), testTolerance);
    checkComplexAbs(s5, {HMS(-4.)/HMS(5.), HMS(0.)}, testTolerance);
    checkComplexAbs(r5, {HMS(5.), HMS(0.)}, testTolerance*HMS(5.));
    const auto [c6, s6, r6] = hmeigens::detail::getGivens(
        {HMS(-3.), HMS(0.)},
        {HMS(4.), HMS(0.)}
    );
    checkRealAbs(c6, HMS(3.)/HMS(5.), testTolerance);
    checkComplexAbs(s6, {HMS(4.)/HMS(5.), HMS(0.)}, testTolerance);
    checkComplexAbs(r6, {HMS(-5.), HMS(0.)}, testTolerance*HMS(5.));
    // Complex.
    const auto [c7, s7, r7] = hmeigens::detail::getGivens(
        {HMS(-3.), HMS(4.)},
        {HMS(12.), HMS(-84.)}
    );
    checkRealAbs(c7, HMS(1.)/HMS(17.), testTolerance);
    checkComplexAbs(s7, {HMS(372.)/HMS(425.), HMS(12.)/HMS(25.)}, testTolerance);
    checkComplexAbs(r7, {HMS(-51.), HMS(68.)}, testTolerance*HMS(68.));
    // Extremes.
    // Small values. Tolerance for subnormals is the subnormal min itself, multiplying it by testTolerance would underflow.
    const auto [c8, s8, r8] = hmeigens::detail::getGivens(
        {HMS(3.)*denormMin, HMS(0.)},
        {HMS(4.)*denormMin, HMS(0.)}
    );
    checkRealAbs(c8, HMS(3.)/HMS(5.), testTolerance);
    checkComplexAbs(s8, {HMS(-4.)/HMS(5.), HMS(0.)}, testTolerance);
    checkComplexAbs(r8, {HMS(5.)*denormMin, HMS(0.)}, denormMin);
    // Smallest values.
    const auto [c9, s9, r9] = hmeigens::detail::getGivens(
        {denormMin, HMS(0.)},
        {HMS(0.), denormMin}
    );
    checkRealAbs(c9, HMS(1.)/std::sqrt(HMS(2.)), testTolerance);
    checkComplexAbs(s9, {HMS(0.), HMS(1.)/std::sqrt(HMS(2.))}, testTolerance);
    checkComplexAbs(r9, {denormMin*std::sqrt(HMS(2.)), HMS(0.)}, denormMin);
    // Large difference. The underflow of m1 when normalizing must not break the computation.
    const auto [c10, s10, r10] = hmeigens::detail::getGivens(
        {HMS(0.), denormMin},
        {HMS(6.7), HMS(0.)}
    );
    checkRealAbs(c10, HMS(0.), testTolerance);
    checkComplexAbs(s10, {HMS(0.), HMS(-1.)}, testTolerance);
    checkComplexAbs(r10, {HMS(0.), HMS(6.7)}, testTolerance*HMS(6.7));
    // Large values.
    const auto [c11, s11, r11] = hmeigens::detail::getGivens(
        max/HMS(2.),
        max/HMS(2.)
    );
    checkRealAbs(c11, HMS(1.)/std::sqrt(HMS(2.)), testTolerance);
    checkComplexAbs(s11, HMS(-1.)/std::sqrt(HMS(2.)), testTolerance);
    checkComplexAbs(r11, max/std::sqrt(HMS(2.)), testTolerance*max);
}

TEST_CASE("Givens rotations test: the rotation satisfies the expected geometrical properties.", "[qrgivens][detail][getGivens]") {
    // GIVEN two complex numbers m1, m2
    // WHEN  hmeigens::detail::getGivens computes c, s, r
    // THEN  the matrix built from them is unitary and its left application to (m1; m2) produces (r; 0)
    //
    // Deliberately generic values.
    const hmeigens::Complex m1{HMS(6.7), HMS(-1.)};
    const hmeigens::Complex m2{HMS(-1.234), HMS(-2.3)};
    const auto [c, s, r] = hmeigens::detail::getGivens(m1, m2);
    const hmeigens::SquareMatrix givens{
        {c, s,
         -std::conj(s), c}
    };
    // Unitary: the adjoint is the inverse.
    const auto identity = givens*givens.adjoint();
    checkMatrixAbs(
        identity,
        hmeigens::SquareMatrix::identity(2),
        testTolerance
    );
    // Rotation: G_adj*(m1; m2) =
    // = (c*m1-s*m2; conj(s)*m1+c*m2)
    // must be equal to (r; 0).
    const auto tol = testTolerance*std::max(std::abs(r.real()), std::abs(r.imag()));
    checkComplexAbs(
        c*m1-s*m2,
        r,
        tol
    );
    checkComplexAbs(
        std::conj(s)*m1+c*m2,
        {HMS(0.), HMS(0.)},
        tol
    );
}

/* -------------------------------------------------- */
/* ---- hmeigens::detail::applyLeftGivensInPlace ---- */
/* -------------------------------------------------- */
//
TEST_CASE("Left Givens application test: the application is correct.", "[qrgivens][detail][applyLeftGivensInPlace]") {
    // GIVEN a matrix
    // WHEN  the result produced by hmeigens::detail::applyLeftGivensInPlace is compared with the manual left application of the rotation in the relevant spots
    // THEN  they match at all relevant indices
    //
    // Note that while hmeigens::detail::applyLeftGivensInPlace requires a matrix with some elements already zeroed, the helper can take a generic one and make the required entries 0. to allow for proper testing.
    //
    // Smallest matrix that can be rotated.
    const hmeigens::SquareMatrix testMatrix{
        {{HMS(1.), HMS(-1.)},  {HMS(2.), HMS(-.02)},
         {HMS(-3.), HMS(-.3)}, {HMS(4.), HMS(40.)}}
    };
    checkLeftGivens(testMatrix, 0);
    // A larger matrix.
    const hmeigens::SquareMatrix testMatrixLarge{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(7.), HMS(-.07)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(9.), HMS(-.8)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(44.), HMS(-.44)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(24.), HMS(-3.4)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    checkLeftGivens(testMatrixLarge, 0);
    checkLeftGivens(testMatrixLarge, 1);
    checkLeftGivens(testMatrixLarge, 2);
    checkLeftGivens(testMatrixLarge, 3);
    checkLeftGivens(testMatrixLarge, 4);
    // Manual checks on corner cases.
    // These matrices produce an identity as rotation, so the result must be the input at 0 ULPs.
    // Index = 0.
    const hmeigens::SquareMatrix testMatrixCorner1{
        {HMS(0.), HMS(2.), HMS(3.),
         HMS(0.), HMS(5.), HMS(6.),
         HMS(0.), HMS(0.), HMS(9.)}
    };
    const auto givens1 = hmeigens::detail::getGivens(
        testMatrixCorner1(0, 0),
        testMatrixCorner1(1, 0)
    );
    auto copyMatrix1 = testMatrixCorner1;
    hmeigens::detail::applyLeftGivensInPlace(copyMatrix1, givens1, 0);
    checkMatrixULPs(copyMatrix1, testMatrixCorner1, 0);
    // Index = 1.
    const hmeigens::SquareMatrix testMatrixCorner2{
        {HMS(1.), HMS(2.), HMS(3.),
         HMS(0.), HMS(0.), HMS(6.),
         HMS(0.), HMS(0.), HMS(9.)}
    };
    const auto givens2 = hmeigens::detail::getGivens(
        testMatrixCorner2(1, 1),
        testMatrixCorner2(2, 1)
    );
    auto copyMatrix2 = testMatrixCorner2;
    hmeigens::detail::applyLeftGivensInPlace(copyMatrix2, givens2, 1);
    checkMatrixULPs(copyMatrix2, testMatrixCorner2, 0);
}

/* -------------------------------------------------- */
/* --- hmeigens::detail::applyRightGivensInPlace ---- */
/* -------------------------------------------------- */
//
TEST_CASE("Right Givens application test: the application is correct.", "[qrgivens][detail][applyRightGivensInPlace]") {
    // GIVEN a matrix
    // WHEN  the result produced by hmeigens::detail::applyRightGivensInPlace is compared with the manual right application of the rotation in the relevant spots
    // THEN  they match at all relevant indices
    //
    // Note that while hmeigens::detail::applyRightGivensInPlace requires a matrix with some elements already zeroed, the helper can take a generic one and make the required entries 0. to allow for proper testing.
    //
    // Smallest matrix that can be rotated.
    const hmeigens::SquareMatrix testMatrix{
        {{HMS(1.), HMS(-1.)},  {HMS(2.), HMS(-.02)},
         {HMS(-3.), HMS(-.3)}, {HMS(4.), HMS(40.)}}
    };
    checkRightGivens(testMatrix, 0);
    // A larger matrix.
    const hmeigens::SquareMatrix testMatrixLarge{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(7.), HMS(-.07)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(9.), HMS(-.8)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(44.), HMS(-.44)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(24.), HMS(-3.4)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    checkRightGivens(testMatrixLarge, 0);
    checkRightGivens(testMatrixLarge, 1);
    checkRightGivens(testMatrixLarge, 2);
    checkRightGivens(testMatrixLarge, 3);
    checkRightGivens(testMatrixLarge, 4);
    // Manual checks on corner cases.
    // These matrices produce an identity as rotation, so the result must be the input at 0 ULPs.
    // Index = 0.
    const hmeigens::SquareMatrix testMatrixCorner1{
        {HMS(0.), HMS(2.), HMS(3.),
         HMS(0.), HMS(5.), HMS(6.),
         HMS(0.), HMS(0.), HMS(9.)}
    };
    const auto givens1 = hmeigens::detail::getGivens(
        testMatrixCorner1(0, 0),
        testMatrixCorner1(1, 0)
    );
    auto copyMatrix1 = testMatrixCorner1;
    hmeigens::detail::applyRightGivensInPlace(copyMatrix1, givens1, 0);
    checkMatrixULPs(copyMatrix1, testMatrixCorner1, 0);
    // Index = 1.
    const hmeigens::SquareMatrix testMatrixCorner2{
        {HMS(1.), HMS(2.), HMS(3.),
         HMS(0.), HMS(0.), HMS(6.),
         HMS(0.), HMS(0.), HMS(9.)}
    };
    const auto givens2 = hmeigens::detail::getGivens(
        testMatrixCorner2(1, 1),
        testMatrixCorner2(2, 1)
    );
    auto copyMatrix2 = testMatrixCorner2;
    hmeigens::detail::applyRightGivensInPlace(copyMatrix2, givens2, 1);
    checkMatrixULPs(copyMatrix2, testMatrixCorner2, 0);
}

#undef HMS
