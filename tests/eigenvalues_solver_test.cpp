// Test file for eigenvalues_solver.hpp/.cpp.
// Sections:
// - constants;
// - helpers;
// - test cases:
//      - hmeigens::makeUpperHessenbergInPlace;
//      - hmeigens::makeUpperHessenberg;
//      - hmeigens::scaleInPlace;
//      - hmeigens::scaleByLargestInPlace;
//      - hmeigens::makeUpperTriangularInPlace;
//      - hmeigens::makeUpperTriangular;
//      - hmeigens::findEigenvaluesInPlace.
// - helper test cases:
//      - checkComplexSets.
#include "hmeigens/eigenvalues_solver.hpp"
#include "hmeigens/predicates.hpp"
#include "hmeigens/tolerances.hpp"
#include "hmeigens/square_matrix.hpp"

#include "comparison_helpers.hpp"

#include <cstddef>       // For std::size_t
#include <cstdint>       // For std::uint64_t
#include <vector>
#include <limits>        // For std::numeric_limits
#include <cmath>         // For std::nextafter, std::hypot, std::scalbn
#include <stdexcept>     // For std::invalid_argument, std::runtime_error
#include <algorithm>     // For std::ranges::min_element

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

// Readability of tests.
using hmeigens::test::checkComplexULPs;
using hmeigens::test::checkComplexAbs;
using hmeigens::test::checkRealAbs;
using hmeigens::test::checkMatrixULPs;
using hmeigens::test::checkMatrixAbs;
#define HMS HMEIGENS_MAKE_SCALAR

/* --------------------------------------------- */
/* ----------------- Constants ----------------- */
/* --------------------------------------------- */
//
constexpr hmeigens::Scalar max = std::numeric_limits<hmeigens::Scalar>::max();
constexpr hmeigens::Scalar lowest = std::numeric_limits<hmeigens::Scalar>::lowest();
constexpr hmeigens::Scalar min = std::numeric_limits<hmeigens::Scalar>::min();
constexpr hmeigens::Scalar denormMin = std::numeric_limits<hmeigens::Scalar>::denorm_min();
// Here -1 is due to different definitions of the exponents in std::numeric_limits vs std::ilogb.
// 1023 for double, 127 for float.
constexpr int maxExp = std::numeric_limits<hmeigens::Scalar>::max_exponent-1;
// -1022 for double, -126 for float.
constexpr int minExpNorm = std::numeric_limits<hmeigens::Scalar>::min_exponent-1;
// -1074 for double, -149 for float.
constexpr int minExpDenorm = std::numeric_limits<hmeigens::Scalar>::min_exponent-std::numeric_limits<hmeigens::Scalar>::digits;
static const hmeigens::Scalar belowTwo = std::nextafter(HMS(2.), HMS(0.));
static const hmeigens::Scalar belowOne = std::nextafter(HMS(1.), HMS(0.));

// Addendum: after HMEIGENS_TOLERANCE_K was benchmarked and selected as 0.01 (from its temporary value of 1.) some of these tests broke. Since the idea remains correct, the simple fix here is to cancel out K by "scaling it back" to 1. by hand.
// The issue comes from the fact that the error on the eigenvalues is due to the rounding, not due to the deflation.
// Me recycling it here caused the issue as it was the correct value for the "wrong" reason.
constexpr hmeigens::Scalar kInverse = HMS(1.)/hmeigens::toleranceK;

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This helper produces an std::vector holding every matrix power of its input from 0 (identity matrix) to size.
// The original matrix is copied in position 1 to make the loop in the checkTracesIdentity helper easier to read.
static std::vector<hmeigens::SquareMatrix> matrixPowers(const hmeigens::SquareMatrix& matrix) {
    std::vector<hmeigens::SquareMatrix> powers;
    powers.reserve(matrix.size()+1);
    powers.push_back(hmeigens::SquareMatrix::identity(matrix.size()));
    powers.push_back(matrix);
    auto matrixPower = matrix;
    for (std::size_t i = 0; i < matrix.size()-1; ++i) {
        matrixPower = matrixPower*matrix;
        powers.push_back(matrixPower);
    }
    return powers;
}

// This helper verifies Newton's identities for the traces of the powers of the matrix. See the IMPORTANT notice at the tests of hmeigens::makeUpperHessenbergInPlace for more details.
static void checkTracesIdentity(const hmeigens::SquareMatrix& toCheck, const hmeigens::SquareMatrix& reference) {
    const auto powersReference = matrixPowers(reference);
    const auto powersToCheck = matrixPowers(toCheck);
    for (std::size_t m = 1; m < powersReference.size(); ++m) {
        CAPTURE(m);
        checkComplexAbs(
            powersToCheck[m].trace(),
            powersReference[m].trace(),
            hmeigens::eigenPreservationTolerance(
                powersToCheck[1],
                m,
                powersReference[m-1].norm()
            )
        );
    }
    return;
}

// This helper compares two sets of complex numbers to see if they contain the same elements within tolerance.
// This is needed as the eigenvalues are not guaranteed to come out in any specific order during the triangularization process, so checking for them requires matching the sets element by element.
static void checkComplexSets(hmeigens::SquareMatrix::Container toCheck, const hmeigens::SquareMatrix::Container& expected, const hmeigens::Scalar tolerance) {
    REQUIRE(toCheck.size() == expected.size());
    // Every value in expected is matched to its closest one in toCheck, which is subsequently erased.
    // If the closest element is not within tolerance, the two sets don't match.
    // In any case the check continues to see how different the two sets are as a whole.
    for (const auto& ze : expected) {
        CAPTURE(ze);
        const auto closest = std::ranges::min_element(
            toCheck,
            // Default check is <.
            {},
            // Finds the distance between ze and all elements of toCheck, so that min_element can get the minimum distance.
            [&ze](const hmeigens::Complex& ztc) {
                const auto distance = ztc-ze;
                return std::hypot(distance.real(), distance.imag());
            }
        );
        checkComplexAbs(*closest, ze, tolerance);
        toCheck.erase(closest);
    }
    return;
}

/* --------------------------------------------- */
/* ---------------- Test cases ----------------- */
/* --------------------------------------------- */
//
/* --------------------------------------------- */
/* --- hmeigens::makeUpperHessenbergInPlace ---- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: 1x1 and 2x2 matrices are untouched by the in-place upper Hessenberg transformation.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN a 1x1 or 2x2 matrix
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it
    // THEN  the matrix is untouched
    //
    // 0 ULPs tolerance. The matrix has no work done on it.
    hmeigens::SquareMatrix testMatrix1{{{HMS(6.7), HMS(4.2)}}};
    const auto copyMatrix1 = testMatrix1;
    checkMatrixULPs(hmeigens::makeUpperHessenbergInPlace(testMatrix1), copyMatrix1, 0);
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(6.), HMS(7.)}, {HMS(4.), HMS(2.)},
         {HMS(1000000.), HMS(0.)}, {HMS(1.e-5), HMS(-6.7)}}
    };
    const auto copyMatrix2 = testMatrix2;
    checkMatrixULPs(hmeigens::makeUpperHessenbergInPlace(testMatrix2), copyMatrix2, 0);
}

TEST_CASE("Eigenvalues solver test: upper Hessenberg matrices are untouched by the in-place upper Hessenberg transformation.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN an upper Hessenberg matrix
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it
    // THEN  the matrix is untouched
    //
    // 0 ULPs tolerance. The matrix has no work done on it.
    hmeigens::SquareMatrix testMatrix{
        {{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)},   {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(5.), HMS(5.)}, {HMS(6.), HMS(6.)},   {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(0.), HMS(0.)}, {HMS(10.), HMS(10.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(15.), HMS(15.)}, {HMS(16.), HMS(16.)}}
    };
    const auto copyMatrix = testMatrix;
    checkMatrixULPs(hmeigens::makeUpperHessenbergInPlace(testMatrix), copyMatrix, 0);
}

TEST_CASE("Eigenvalues solver test: in-place upper Hessenberg transformation is the correct shape.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it
    // THEN  the matrix is exactly upper Hessenberg
    //
    // Tolerance here is 0 ULPs, as the function writes exact 0.s in the columns. The correctness of those zeroes is guaranteed by the tests of hmeigens::detail::makeHouseholderInPlace.
    //
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(hmeigens::isUpperHessenberg(hmeigens::makeUpperHessenbergInPlace(testMatrix), HMS(0.)));
    hmeigens::SquareMatrix testMatrixLarge{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(7.), HMS(-.07)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(9.), HMS(-.8)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(44.), HMS(-.44)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(24.), HMS(-3.4)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    CHECK(hmeigens::isUpperHessenberg(hmeigens::makeUpperHessenbergInPlace(testMatrixLarge), 0));
    // A matrix with an already ok column, but not the others.
    testMatrixLarge = hmeigens::SquareMatrix{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(0.), HMS(0.)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(0.), HMS(0.)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(0.), HMS(0.)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(0.), HMS(0.)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(0.), HMS(0.)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    CHECK(hmeigens::isUpperHessenberg(hmeigens::makeUpperHessenbergInPlace(testMatrixLarge), HMS(0.)));
}

TEST_CASE("Eigenvalues solver test: the in-place upper Hessenberg transformation returns the correct reference.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it
    // THEN  the returned reference matches the one of the matrix it was called on
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(&testMatrix == &hmeigens::makeUpperHessenbergInPlace(testMatrix));
}

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The two test cases below together verify that a matrix that has been processed by hmeigens::makeUpperHessenbergInPlace is similar to the input.
// The first check verifies that the transformation is unitary by checking that the norm is unchanged within tolerance.
// The second check verifies that the eigenvalues are the same via Newton's identities (https://en.wikipedia.org/wiki/Newton%27s_identities).
// In particular:
// "The eigenvalues of a power of a matrix are the corresponding power of the eigenvalues of the matrix."
//
TEST_CASE("Eigenvalues solver test: the in-place upper Hessenberg transformation preserves the norm.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it
    // THEN  the norm before and after the operation is the same within tolerance
    //
    // Smallest meaningful size.
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    const auto expectedNorm = testMatrix.norm();
    const auto tolerance = hmeigens::normPreservationTolerance(testMatrix);
    hmeigens::makeUpperHessenbergInPlace(testMatrix);
    checkRealAbs(
        testMatrix.norm(),
        expectedNorm,
        tolerance
    );
    // Larger size. Requires multiple reductions.
    hmeigens::SquareMatrix testMatrixLarge{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(7.), HMS(-.07)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(9.), HMS(-.8)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(44.), HMS(-.44)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(24.), HMS(-3.4)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    const auto expectedNormLarge = testMatrixLarge.norm();
    const auto toleranceLarge = hmeigens::normPreservationTolerance(testMatrixLarge);
    hmeigens::makeUpperHessenbergInPlace(testMatrixLarge);
    checkRealAbs(
        testMatrixLarge.norm(),
        expectedNormLarge,
        toleranceLarge
    );
}

TEST_CASE("Eigenvalues solver test: the in-place upper Hessenberg transformation preserves the eigenvalues.", "[eigenvalues_solver][makeUpperHessenbergInPlace]") {
    // GIVEN a matrix A
    // WHEN  hmeigens::makeUpperHessenbergInPlace acts on it and transforms it into A_H
    // THEN  the identity Tr(A^m) = Tr(A_H^m) holds for all m values from 1 to A.size()
    //
    // Smallest meaningful size.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    auto testMatrix1 = testMatrixExpected1;
    hmeigens::makeUpperHessenbergInPlace(testMatrix1);
    checkTracesIdentity(testMatrix1, testMatrixExpected1);
    // Larger size.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)}, {HMS(-4.), HMS(.4)}, {HMS(-5.), HMS(5.)}, {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)}, {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)}, {HMS(15.), HMS(-15.)}, {HMS(16.), HMS(-1.06)},
         {HMS(7.), HMS(-.07)}, {HMS(8.), HMS(-.8)}, {HMS(9.), HMS(-9.)}, {HMS(-.07), HMS(7.)}, {HMS(-.8), HMS(8.)}, {HMS(-9.), HMS(9.)},
         {HMS(9.), HMS(-.8)}, {HMS(7.), HMS(-6.)}, {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)}, {HMS(11.), HMS(-11.)}, {HMS(10.), HMS(-0.06)},
         {HMS(44.), HMS(-.44)}, {HMS(45.), HMS(-45.)}, {HMS(46.), HMS(-1.46)}, {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(24.), HMS(-3.4)}, {HMS(15.), HMS(-45.)}, {HMS(66.), HMS(-7.06)}, {HMS(14.8), HMS(-1.49)}, {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    auto testMatrix2 = testMatrixExpected2;
    hmeigens::makeUpperHessenbergInPlace(testMatrix2);
    checkTracesIdentity(testMatrix2, testMatrixExpected2);
}

/* --------------------------------------------- */
/* ------- hmeigens::makeUpperHessenberg ------- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: the copying upper Hessenberg transformation behaves exactly like the in-place version without altering the input matrix.", "[eigenvalues_solver][makeUpperHessenberg]") {
    // GIVEN a matrix
    // WHEN  hmeigens::makeUpperHessenberg acts on it
    // THEN  the returned matrix is identical to what would be produced by hmeigens::makeUpperHessenbergInPlace and the input is unchanged
    //
    // Tolerance is 0 ULPs on both checks:
    // - the first is to ensure the input is completely unchanged;
    // - the second is to ensure the behaviour is identical.
    //
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    const auto copyMatrix = testMatrix;
    const auto result = hmeigens::makeUpperHessenberg(testMatrix);
    // Check that the input is unchanged.
    checkMatrixULPs(testMatrix, copyMatrix, 0);
    // Now testMatrix can be changed, and recycling it spares a copy.
    hmeigens::makeUpperHessenbergInPlace(testMatrix);
    checkMatrixULPs(result, testMatrix, 0);
}

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// All tests for hmeigens::scaleInPlace and hmeigens::scaleByLargestInPlace are exact. Scaling by powers of 2 is exact unless a component becomes subnormal. No test is performed on such values as per the tolerance reasons at the declaration of hmeigens::scaleByLargestInPlace.
//
/* --------------------------------------------- */
/* ---------- hmeigens::scaleInPlace ----------- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: scaling a matrix gives the expected results.", "[eigenvalues_solver][scaleInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::scaleInPlace acts on it
    // THEN  the elements are transformed as expected
    //
    // 1x1 matrix.
    hmeigens::SquareMatrix testMatrix{{HMS(4.)}};
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, 1),
        hmeigens::SquareMatrix{{HMS(8.)}},
        0
    );
    // 3x3 matrix.
    // Exponent 0.
    testMatrix = hmeigens::SquareMatrix{
        {{HMS(3.), HMS(0.)}, {HMS(0.), HMS(1.5)}, {HMS(-.5), HMS(0.)},
         {HMS(.25), HMS(.125)}, {HMS(.5), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(-.75)}, {HMS(1.), HMS(0.)}, {HMS(-2.5), HMS(.5)}}
    };
    const auto testMatrixExpected1 = testMatrix;
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, 0),
        testMatrixExpected1,
        0
    );
    // Exponents 1, 10, -1, -10.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(6.), HMS(0.)}, {HMS(0.), HMS(3.)}, {HMS(-1.), HMS(0.)},
        {HMS(0.5), HMS(0.25)}, {HMS(1.), HMS(-0.5)}, {HMS(-2.), HMS(4.)},
        {HMS(0.), HMS(-1.5)}, {HMS(2.), HMS(0.)}, {HMS(-5.), HMS(1.)}}
    };
    const hmeigens::SquareMatrix testMatrixExpected3{
        {{HMS(3072.), HMS(0.)}, {HMS(0.), HMS(1536.)}, {HMS(-512.), HMS(0.)},
         {HMS(256.), HMS(128.)}, {HMS(512.), HMS(-256.)}, {HMS(-1024.), HMS(2048.)},
         {HMS(0.), HMS(-768.)}, {HMS(1024.), HMS(0.)}, {HMS(-2560.), HMS(512.)}}
    };
    const hmeigens::SquareMatrix testMatrixExpected4{
        {{HMS(1.5), HMS(0.)}, {HMS(0.), HMS(0.75)}, {HMS(-0.25), HMS(0.)},
         {HMS(0.125), HMS(0.0625)}, {HMS(0.25), HMS(-0.125)}, {HMS(-0.5), HMS(1.)},
         {HMS(0.), HMS(-0.375)}, {HMS(0.5), HMS(0.)}, {HMS(-1.25), HMS(0.25)}}
    };
    const hmeigens::SquareMatrix testMatrixExpected5{
        {{HMS(0.0029296875), HMS(0.)}, {HMS(0.), HMS(0.00146484375)}, {HMS(-0.00048828125), HMS(0.)},
         {HMS(0.000244140625), HMS(0.0001220703125)}, {HMS(0.00048828125), HMS(-0.000244140625)}, {HMS(-0.0009765625), HMS(0.001953125)},
         {HMS(0.), HMS(-0.000732421875)}, {HMS(0.0009765625), HMS(0.)},           {HMS(-0.00244140625), HMS(0.00048828125)}}
    };
    testMatrix = testMatrixExpected1;
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, 1),
        testMatrixExpected2,
        0
    );
    testMatrix = testMatrixExpected1;
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, 10),
        testMatrixExpected3,
        0
    );
    testMatrix = testMatrixExpected1;
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, -1),
        testMatrixExpected4,
        0
    );
    testMatrix = testMatrixExpected1;
    checkMatrixULPs(
        hmeigens::scaleInPlace(testMatrix, -10),
        testMatrixExpected5,
        0
    );
}

TEST_CASE("Eigenvalues solver test: scaling a matrix by a value and then by its opposite does not alter it.", "[eigenvalues_solver][scaleInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::scaleInPlace acts on it twice with opposite exponents
    // THEN  the matrix is unchanged.
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(3.), HMS(0.)},    {HMS(0.), HMS(1.5)},  {HMS(-.5), HMS(0.)},
         {HMS(.25), HMS(.125)}, {HMS(.5), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(-.75)},  {HMS(1.), HMS(0.)},   {HMS(-2.5), HMS(.5)}}
    };
    auto testMatrix = testMatrixExpected;
    hmeigens::scaleInPlace(testMatrix, 4);
    hmeigens::scaleInPlace(testMatrix, -4);
    checkMatrixULPs(
        testMatrix,
        testMatrixExpected,
        0
    );
}

TEST_CASE("Eigenvalues solver test: the in-place scaling function returns the correct reference.", "[eigenvalues_solver][scaleInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::scaleInPlace acts on it
    // THEN  the returned reference matches the one of the matrix it was called on
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(&testMatrix == &hmeigens::scaleInPlace(testMatrix, 5));
}

/* --------------------------------------------- */
/* ------ hmeigens::scaleByLargestInPlace ------ */
/* --------------------------------------------- */
//
// See atop the case for hmeigens::scaleInPlace for information on the tolerance.
//
TEST_CASE("Eigenvalues solver test: scaling the null matrix behaves as expected.", "[eigenvalues_solver][scaleByLargestInPlace]") {
    // GIVEN the null matrix
    // WHEN  hmeigens::scaleByLargestInPlace acts on it
    // THEN  the returned value is 0 and the matrix is untouched
    hmeigens::SquareMatrix testMatrix{6};
    const auto m = hmeigens::scaleByLargestInPlace(testMatrix);
    CHECK(m == 0);
    checkMatrixULPs(
        testMatrix,
        hmeigens::SquareMatrix(6),
        0
    );
}

TEST_CASE("Eigenvalues solver test: scaleByLargestInPlace finds the correct exponent.", "[eigenvalues_solver][scaleByLargestInPlace]") {
    // GIVEN a non-null matrix
    // WHEN  hmeigens::scaleByLargestInPlace acts on it
    // THEN  the returned value is the correct exponent
    //
    // Matrices whose largest element is already in [1., 2.).
    // Lower bound of m == 0.
    hmeigens::SquareMatrix testMatrix1{{HMS(1.)}};
    const auto m1 = hmeigens::scaleByLargestInPlace(testMatrix1);
    CHECK(m1 == 0);
    // Upper bound of m == 0 (2. is excluded).
    hmeigens::SquareMatrix testMatrix2{{belowTwo}};
    const auto m2 = hmeigens::scaleByLargestInPlace(testMatrix2);
    CHECK(m2 == 0);
    // Generic in range.
    hmeigens::SquareMatrix testMatrix3{{{HMS(1.5), HMS(-1.7)}}};
    const auto m3 = hmeigens::scaleByLargestInPlace(testMatrix3);
    CHECK(m3 == 0);
    // Matrices that get scaled down.
    // Lower bound of m == 1.
    hmeigens::SquareMatrix testMatrix4{{HMS(2.)}};
    const auto m4 = hmeigens::scaleByLargestInPlace(testMatrix4);
    CHECK(m4 == 1);
    // Generic exponent.
    hmeigens::SquareMatrix testMatrix5{{HMS(1024.)}};
    const auto m5 = hmeigens::scaleByLargestInPlace(testMatrix5);
    CHECK(m5 == 10);
    // Matrices that get scaled up.
    // Upper bound of m == -1.
    hmeigens::SquareMatrix testMatrix6{{belowOne}};
    const auto m6 = hmeigens::scaleByLargestInPlace(testMatrix6);
    CHECK(m6 == -1);
    // Generic exponents.
    hmeigens::SquareMatrix testMatrix7{{HMS(.75)}};
    const auto m7 = hmeigens::scaleByLargestInPlace(testMatrix7);
    CHECK(m7 == -1);
    hmeigens::SquareMatrix testMatrix7b{{HMS(.0009765625)}};
    const auto m7b = hmeigens::scaleByLargestInPlace(testMatrix7b);
    CHECK(m7b == -10);
    // Generic values.
    hmeigens::SquareMatrix testMatrix8{{HMS(-3.)}};
    const auto m8 = hmeigens::scaleByLargestInPlace(testMatrix8);
    CHECK(m8 == 1);
    hmeigens::SquareMatrix testMatrix9{{{HMS(0.), HMS(3.)}}};
    const auto m9 = hmeigens::scaleByLargestInPlace(testMatrix9);
    CHECK(m9 == 1);
    hmeigens::SquareMatrix testMatrix10{{{HMS(0.), HMS(-3.)}}};
    const auto m10 = hmeigens::scaleByLargestInPlace(testMatrix10);
    CHECK(m10 == 1);
    hmeigens::SquareMatrix testMatrix11{{{HMS(3.), HMS(-3.)}}};
    const auto m11 = hmeigens::scaleByLargestInPlace(testMatrix11);
    CHECK(m11 == 1);
    // Generic size, various locations of the largest element.
    hmeigens::SquareMatrix testMatrix12{
        {{HMS(8.1), HMS(8.1)}, {HMS(.2), HMS(.2)}, {HMS(.3), HMS(.3)},
         {HMS(.4), HMS(.4)},   {HMS(.5), HMS(.5)}, {HMS(.6), HMS(.6)},
         {HMS(.7), HMS(.7)},   {HMS(.8), HMS(.8)}, {HMS(.9), HMS(.9)}}
    };
    const auto m12 = hmeigens::scaleByLargestInPlace(testMatrix12);
    CHECK(m12 == 3);
    hmeigens::SquareMatrix testMatrix13{
        {{HMS(.1), HMS(.1)}, {HMS(.2), HMS(.2)}, {HMS(.3), HMS(.3)},
         {HMS(.4), HMS(.4)}, {HMS(.5), HMS(.5)}, {HMS(.6), HMS(.6)},
         {HMS(.7), HMS(.7)}, {HMS(.8), HMS(.8)}, {HMS(8.9), HMS(8.9)}}
    };
    const auto m13 = hmeigens::scaleByLargestInPlace(testMatrix13);
    CHECK(m13 == 3);
    hmeigens::SquareMatrix testMatrix14{
        {{HMS(.1), HMS(.1)}, {HMS(.2), HMS(.2)}, {HMS(8.3), HMS(8.3)},
         {HMS(.4), HMS(.4)}, {HMS(.5), HMS(.5)}, {HMS(.6), HMS(.6)},
         {HMS(.7), HMS(.7)}, {HMS(.8), HMS(.8)}, {HMS(.9), HMS(.9)}}
    };
    const auto m14 = hmeigens::scaleByLargestInPlace(testMatrix14);
    CHECK(m14 == 3);
    hmeigens::SquareMatrix testMatrix15{
        {{HMS(.1), HMS(.1)},   {HMS(.2), HMS(.2)}, {HMS(.3), HMS(.3)},
         {HMS(.4), HMS(.4)},   {HMS(.5), HMS(.5)}, {HMS(.6), HMS(.6)},
         {HMS(8.7), HMS(8.7)}, {HMS(.8), HMS(.8)}, {HMS(.9), HMS(.9)}}
    };
    const auto m15 = hmeigens::scaleByLargestInPlace(testMatrix15);
    CHECK(m15 == 3);
    // Domain boundaries.
    hmeigens::SquareMatrix testMatrix16{{{max, max}}};
    const auto m16 = hmeigens::scaleByLargestInPlace(testMatrix16);
    CHECK(m16 == maxExp);
    hmeigens::SquareMatrix testMatrix17{{lowest}};
    const auto m17 = hmeigens::scaleByLargestInPlace(testMatrix17);
    CHECK(m17 == maxExp);
    hmeigens::SquareMatrix testMatrix18{{min}};
    const auto m18 = hmeigens::scaleByLargestInPlace(testMatrix18);
    CHECK(m18 == minExpNorm);
    hmeigens::SquareMatrix testMatrix19{{denormMin}};
    const auto m19 = hmeigens::scaleByLargestInPlace(testMatrix19);
    CHECK(m19 == minExpDenorm);
}

TEST_CASE("Eigenvalues solver test: scaleByLargestInPlace scales non-null matrices as expected.", "[eigenvalues_solver][scaleByLargestInPlace]") {
    // GIVEN a non-null matrix
    // WHEN  hmeigens::scaleByLargestInPlace acts on it
    // THEN  the matrix is edited correctly
    //
    // Matrix that is scaled down
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(3.), HMS(0.)}, {HMS(0.), HMS(1.5)}, {HMS(-.5), HMS(0.)},
         {HMS(.25), HMS(.125)}, {HMS(0.), HMS(0.)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(-.75)}, {HMS(1.), HMS(0.)}, {HMS(-2.5), HMS(.5)}}
    };
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(1.5), HMS(0.)}, {HMS(0.), HMS(0.75)}, {HMS(-0.25), HMS(0.)},
         {HMS(0.125), HMS(0.0625)}, {HMS(0.), HMS(0.)}, {HMS(-0.5), HMS(1.)},
         {HMS(0.), HMS(-0.375)}, {HMS(0.5), HMS(0.)}, {HMS(-1.25), HMS(0.25)}}
    };
    static_cast<void>(hmeigens::scaleByLargestInPlace(testMatrix1));
    checkMatrixULPs(
        testMatrix1,
        testMatrixExpected,
        0
    );
    // Matrix that is scaled up. Same expected result as it is the first matrix divided by 16.
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(0.1875), HMS(0.)}, {HMS(0.), HMS(0.09375)}, {HMS(-0.03125), HMS(0.)},
         {HMS(0.015625), HMS(0.0078125)}, {HMS(0.), HMS(0.)}, {HMS(-0.0625), HMS(0.125)},
         {HMS(0.), HMS(-0.046875)}, {HMS(0.0625), HMS(0.)}, {HMS(-0.15625), HMS(0.03125)}}
    };
    static_cast<void>(hmeigens::scaleByLargestInPlace(testMatrix2));
    checkMatrixULPs(
        testMatrix2,
        testMatrixExpected,
        0
    );
}

TEST_CASE("Eigenvalues solver test: the exponent returned by scaleByLargestInPlace passed to scaleInPlace restores the original matrix.", "[eigenvalues_solver][scaleByLargestInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::scaleByLargestInPlace acts on it
    // THEN  the returned exponent passed to hmeigens::scaleInPlace restores the original matrix
    //
    // Matrix that is scaled down.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(6.), HMS(0.)}, {HMS(0.), HMS(1.5)}, {HMS(-.5), HMS(0.)},
         {HMS(.25), HMS(.125)}, {HMS(0.), HMS(0.)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(-.75)}, {HMS(1.), HMS(0.)}, {HMS(-2.5), HMS(.5)}}
    };
    hmeigens::SquareMatrix testMatrix1 = testMatrixExpected1;
    const auto m1 = hmeigens::scaleByLargestInPlace(testMatrix1);
    CHECK(m1 == 2);
    hmeigens::scaleInPlace(testMatrix1, m1);
    checkMatrixULPs(
        testMatrix1,
        testMatrixExpected1,
        0
    );
    // Matrix that is scaled up.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(0.1875), HMS(0.)}, {HMS(0.), HMS(0.09375)}, {HMS(-0.03125), HMS(0.)},
         {HMS(0.015625), HMS(0.0078125)}, {HMS(0.), HMS(0.)}, {HMS(-0.0625), HMS(0.125)},
         {HMS(0.), HMS(-0.046875)}, {HMS(0.0625), HMS(0.)}, {HMS(-0.15625), HMS(0.03125)}}
    };
    hmeigens::SquareMatrix testMatrix2 = testMatrixExpected2;
    const auto m2 = hmeigens::scaleByLargestInPlace(testMatrix2);
    CHECK(m2 == -3);
    hmeigens::scaleInPlace(testMatrix2, m2);
    checkMatrixULPs(
        testMatrix2,
        testMatrixExpected2,
        0
    );
}

/* --------------------------------------------- */
/* --- hmeigens::makeUpperTriangularInPlace ---- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: the in-place upper triangular transformation throws when stallLimit is invalid.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace is called with stallLimit = 0
    // THEN  it throws std::invalid_argument with the correct message and the matrix is unchanged
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    auto testMatrix = testMatrixExpected;
    CHECK_THROWS_MATCHES(
        hmeigens::makeUpperTriangularInPlace(testMatrix, hmeigens::getTolerance(testMatrix), 0, 5),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("stallLimit cannot be 0."))
    );
    // 0 ULPs tolerance. The matrix has no work done on it.
    checkMatrixULPs(testMatrix, testMatrixExpected, 0);
}

TEST_CASE("Eigenvalues solver test: 1x1 matrices are untouched by the in-place upper triangular transformation.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a 1x1 matrix
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it
    // THEN  the matrix is untouched
    //
    // 0 ULPs tolerance. The matrix has no work done on it.
    const hmeigens::SquareMatrix testMatrixExpected{{{HMS(6.7), HMS(4.2)}}};
    auto testMatrix = testMatrixExpected;
    checkMatrixULPs(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix,
            hmeigens::getTolerance(testMatrix)
        ),
        testMatrixExpected,
        0
    );
}

TEST_CASE("Eigenvalues solver test: upper triangular matrices are the same within tolerance when handled by the in-place upper triangular transformation.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN an upper triangular matrix
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it
    // THEN  the matrix is the same within tolerance
    //
    // Null matrix. Exact as every rotation is the identity (manually built).
    const hmeigens::SquareMatrix nullMatrix{10};
    auto copyNull = nullMatrix;
    hmeigens::makeUpperTriangularInPlace(copyNull, HMS(0.));
    checkMatrixULPs(copyNull, nullMatrix, 0);
    // Diagonal matrix.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(1.), HMS(1.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(6.), HMS(6.)}, {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(11.), HMS(11.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(16.), HMS(16.)}}
    };
    auto testMatrix1 = testMatrixExpected1;
    const auto tolerance1 = hmeigens::getTolerance(testMatrix1);
    hmeigens::makeUpperTriangularInPlace(testMatrix1, tolerance1);
    checkMatrixAbs(testMatrix1, testMatrixExpected1, kInverse*tolerance1);
    // Upper triangular matrix.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}, {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(0.), HMS(0.)}, {HMS(6.), HMS(6.)}, {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(16.), HMS(16.)}}
    };
    auto testMatrix2 = testMatrixExpected2;
    const auto tolerance2 = hmeigens::getTolerance(testMatrix2);
    hmeigens::makeUpperTriangularInPlace(testMatrix2, tolerance2);
    checkMatrixAbs(testMatrix2, testMatrixExpected2, kInverse*tolerance2);
}

TEST_CASE("Eigenvalues solver test: the in-place upper triangular transformation returns the correct reference.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it
    // THEN  the returned reference matches the one of the matrix it was called on
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(&testMatrix == &hmeigens::makeUpperTriangularInPlace(testMatrix, hmeigens::getTolerance(testMatrix)));
}

TEST_CASE("Eigenvalues solver test: in-place upper triangular transformation is the correct shape.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it
    // THEN  the matrix is upper triangular within tolerance
    //
    // Tolerance here is 0 ULPs, as the function writes exact 0.s in the columns. The correctness of those zeroes is guaranteed by the tests of hmeigens::detail::applyLeftGivensInPlace and hmeigens::detail::applyRightGivensInPlace.
    //
    // Small.
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix1,
            hmeigens::getTolerance(testMatrix1)
        ),
        HMS(0.)
    ));
    // Large.
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)},    {HMS(-4.), HMS(.4)},     {HMS(-5.), HMS(5.)},     {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)},  {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)},   {HMS(15.), HMS(-15.)},   {HMS(16.), HMS(-1.06)},
         {HMS(0.), HMS(0.)},  {HMS(8.), HMS(-.8)},  {HMS(9.), HMS(-9.)},    {HMS(-.07), HMS(7.)},    {HMS(-.8), HMS(8.)},     {HMS(-9.), HMS(9.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)},   {HMS(11.), HMS(-11.)},   {HMS(10.), HMS(-.06)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(0.), HMS(0.)},      {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix2,
            hmeigens::getTolerance(testMatrix2)
        ),
        HMS(0.)
    ));
    // Real with complex eigenvalues.
    hmeigens::SquareMatrix testMatrix3{
        {{HMS(0.), HMS(0.)}, {HMS(-1.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix3,
            hmeigens::getTolerance(testMatrix3)
        ),
        HMS(0.)
    ));
    // Cyclic permutation matrices.
    // These are known cases that fail without the exceptional shift.
    // Their Wilkinson shift is exactly 0. and they are not altered by the rotations.
    // Various sizes, odd and even.
    // Size 3. Real.
    hmeigens::SquareMatrix testMatrix4{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix4,
            hmeigens::getTolerance(testMatrix4)
        ),
        HMS(0.)
    ));
    // Size 4. Real.
    hmeigens::SquareMatrix testMatrix5{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix5,
            hmeigens::getTolerance(testMatrix5)
        ),
        HMS(0.)
    ));
    // Size 6. Real.
    hmeigens::SquareMatrix testMatrix6{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix6,
            hmeigens::getTolerance(testMatrix6)
        ),
        HMS(0.)
    ));
    // Size 4. Complex. This is testMatrix5*(1.; 2.).
    hmeigens::SquareMatrix testMatrix7{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(2.)},
         {HMS(1.), HMS(2.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(2.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(2.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix7,
            hmeigens::getTolerance(testMatrix7)
        ),
        HMS(0.)
    ));
    // Already 0. in the middle of the subdiagonal.
    hmeigens::SquareMatrix testMatrix8{
        {{HMS(0.), HMS(0.)}, {HMS(-1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},  {HMS(2.), HMS(0.)}, {HMS(1.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},  {HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}}
    };
    CHECK(hmeigens::isUpperTriangular(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix8,
            hmeigens::getTolerance(testMatrix8)
        ),
        HMS(0.)
    ));
}

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The two test cases below together verify that a matrix that has been processed by hmeigens::makeUpperTriangularInPlace is similar to the input.
// See the analogous notice for the tests of hmeigens::makeUpperHessenbergInPlace for additional information.

TEST_CASE("Eigenvalues solver test: the in-place upper triangular transformation preserves the norm.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it
    // THEN  the norm before and after the operation is the same within tolerance
    //
    // Tolerance here is the one computed by hmeigens::normPreservationTolerance().
    //
    // Small.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    auto testMatrix1 = testMatrixExpected1;
    hmeigens::makeUpperTriangularInPlace(
        testMatrix1,
        hmeigens::getTolerance(testMatrix1)
    );
    checkRealAbs(
        testMatrix1.norm(),
        testMatrixExpected1.norm(),
        hmeigens::normPreservationTolerance(testMatrixExpected1)
    );
    // Large.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)},    {HMS(-4.), HMS(.4)},     {HMS(-5.), HMS(5.)},     {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)},  {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)},   {HMS(15.), HMS(-15.)},   {HMS(16.), HMS(-1.06)},
         {HMS(0.), HMS(0.)},  {HMS(8.), HMS(-.8)},  {HMS(9.), HMS(-9.)},    {HMS(-.07), HMS(7.)},    {HMS(-.8), HMS(8.)},     {HMS(-9.), HMS(9.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)},   {HMS(11.), HMS(-11.)},   {HMS(10.), HMS(-.06)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(0.), HMS(0.)},      {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    auto testMatrix2 = testMatrixExpected2;
    hmeigens::makeUpperTriangularInPlace(
        testMatrix2,
        hmeigens::getTolerance(testMatrix2)
    );
    checkRealAbs(
        testMatrix2.norm(),
        testMatrixExpected2.norm(),
        hmeigens::normPreservationTolerance(testMatrixExpected2)
    );
}

TEST_CASE("Eigenvalues solver test: the in-place upper triangular transformation preserves the eigenvalues.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix A in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace acts on it and transforms it into A_T
    // THEN  the identity Tr(A^m) = Tr(A_T^m) holds for all m values from 1 to A.size()
    //
    // Small.
    const hmeigens::SquareMatrix testMatrixExpected1{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    auto testMatrix1 = testMatrixExpected1;
    hmeigens::makeUpperTriangularInPlace(
        testMatrix1,
        hmeigens::getTolerance(testMatrix1)
    );
    checkTracesIdentity(testMatrix1, testMatrixExpected1);
    // Large.
    const hmeigens::SquareMatrix testMatrixExpected2{
        {{HMS(1.), HMS(-1.)}, {HMS(2.), HMS(-.02)}, {HMS(3.), HMS(-.3)},    {HMS(-4.), HMS(.4)},     {HMS(-5.), HMS(5.)},     {HMS(-6.), HMS(.06)},
         {HMS(4.), HMS(-.4)}, {HMS(5.), HMS(-5.)},  {HMS(16.), HMS(-1.06)}, {HMS(14.), HMS(-1.4)},   {HMS(15.), HMS(-15.)},   {HMS(16.), HMS(-1.06)},
         {HMS(0.), HMS(0.)},  {HMS(8.), HMS(-.8)},  {HMS(9.), HMS(-9.)},    {HMS(-.07), HMS(7.)},    {HMS(-.8), HMS(8.)},     {HMS(-9.), HMS(9.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(25.), HMS(-4.06)}, {HMS(13.), HMS(-2.2)},   {HMS(11.), HMS(-11.)},   {HMS(10.), HMS(-.06)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(14.4), HMS(-1.44)}, {HMS(15.4), HMS(-15.4)}, {HMS(16.4), HMS(-1.064)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},   {HMS(0.), HMS(0.)},     {HMS(0.), HMS(0.)},      {HMS(15.1), HMS(-15.2)}, {HMS(16.3), HMS(-1.006)}}
    };
    auto testMatrix2 = testMatrixExpected2;
    hmeigens::makeUpperTriangularInPlace(
        testMatrix2,
        hmeigens::getTolerance(testMatrix2)
    );
    checkTracesIdentity(testMatrix2, testMatrixExpected2);
}

TEST_CASE("Eigenvalues solver test: the in-place upper triangular transformation throws when triangularization fails.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace fails to triangularize it within attemptsLimit
    // THEN  it throws std::runtime_error with the correct message
    //
    // This is a matrix which is known to fail without exceptional shifts, as its Wilkinson shift is always 0. so it comes back unchanged at every iteration.
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK_THROWS_MATCHES(
        hmeigens::makeUpperTriangularInPlace(testMatrix1, hmeigens::getTolerance(testMatrix1), 10, 0),
        std::runtime_error,
        Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("Number of eigenvalues found: 0."))
    );
    // This matrix also fails, but the bottom row is all 0., so the first eigenvalue is found.
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}}
    };
    CHECK_THROWS_MATCHES(
        hmeigens::makeUpperTriangularInPlace(testMatrix2, hmeigens::getTolerance(testMatrix2), 10, 0),
        std::runtime_error,
        Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("Number of eigenvalues found: 1."))
    );
}

TEST_CASE("Eigenvalues solver test: a failed in-place upper triangular transformation preserves matrix similarity.", "[eigenvalues_solver][makeUpperTriangularInPlace]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangularInPlace fails to triangularize it within attemptsLimit
    // THEN  the matrix is left similar to the original one
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    auto testMatrix = testMatrixExpected;
    // This check fails the test if the function does not throw and skips the checks below, which wouldn't make sense.
    REQUIRE_THROWS_AS(
        hmeigens::makeUpperTriangularInPlace(
            testMatrix,
            // A tolerance of 0. ensures this reduction will not succeed as the matrix cannot deflate this quickly.
            HMS(0.),
            // A few passes to change it significantly enough.
            3,
            0
        ),
        std::runtime_error
    );
    checkRealAbs(
        testMatrix.norm(),
        testMatrixExpected.norm(),
        hmeigens::normPreservationTolerance(testMatrixExpected)
    );
    checkTracesIdentity(testMatrix, testMatrixExpected);
}

/* --------------------------------------------- */
/* ------- hmeigens::makeUpperTriangular ------- */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: the copying upper triangular transformation behaves exactly like the in-place version without altering the input matrix.", "[eigenvalues_solver][makeUpperTriangular]") {
    // GIVEN a matrix in upper Hessenberg form
    // WHEN  hmeigens::makeUpperTriangular acts on it
    // THEN  the returned matrix is identical to what would be produced by hmeigens::makeUpperTriangularInPlace and the input is unchanged
    //
    // No other test is needed as this function only copies the matrix then calls the in-place function on it.
    //
    // Tolerance is 0 ULPs on both checks:
    // - the first is to ensure the input is completely unchanged;
    // - the second is to ensure the behaviour is identical.
    //
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    // This tolerance is the deflation one for the triangularization, not the one for the checks.
    const auto tolerance = hmeigens::getTolerance(testMatrix);
    const auto copyMatrix = testMatrix;
    const auto result = hmeigens::makeUpperTriangular(testMatrix, tolerance);
    // Check that the input is unchanged.
    checkMatrixULPs(testMatrix, copyMatrix, 0);
    // Now testMatrix can be changed, and recycling it spares a copy.
    hmeigens::makeUpperTriangularInPlace(testMatrix, tolerance);
    checkMatrixULPs(result, testMatrix, 0);
}

/* --------------------------------------------- */
/* ----- hmeigens::findEigenvaluesInPlace ------ */
/* --------------------------------------------- */
//
TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver returns the correct reference.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN an hmeigens::Eigenvalues
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it
    // THEN  the returned reference matches the one of the hmeigens::Eigenvalues it was called on
    hmeigens::Eigenvalues eigens;
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)},  {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},
         {HMS(3.), HMS(-1.)},  {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},
         {HMS(-4.), HMS(-2.)}, {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}}
    };
    CHECK(&eigens == &hmeigens::findEigenvaluesInPlace(testMatrix, eigens));
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver throws when stallLimit is invalid and alters its input as documented.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix and an hmeigens::Eigenvalues with non-empty .values and a generic .exponent
    // WHEN  hmeigens::findEigenvaluesInPlace is called with stallLimit = 0
    // THEN  it throws std::invalid_argument with the correct message, the matrix is unchanged, eigenvalues.values is empty and eigenvalues.exponent is unchanged
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    auto testMatrix = testMatrixExpected;
    hmeigens::Eigenvalues eigens;
    eigens.values = {{HMS(6.), HMS(7.)}, {HMS(4.), HMS(2.)}};
    eigens.exponent = 100;
    CHECK_THROWS_MATCHES(
        hmeigens::findEigenvaluesInPlace(testMatrix, eigens, HMS(1.), 0, 5),
        std::invalid_argument,
        Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("stallLimit cannot be 0."))
    );
    // 0 ULPs tolerance. The matrix has no work done on it.
    checkMatrixULPs(testMatrix, testMatrixExpected, 0);
    CHECK(eigens.values.empty());
    CHECK(eigens.exponent == 100);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver leaves already upper triangular matrices untouched.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN an upper triangular matrix
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it
    // THEN  the matrix is unchanged
    //
    // 0 ULPs tolerance. The matrix is only scaled by powers of 2. (exact).
    //
    // Null matrix.
    const hmeigens::SquareMatrix testMatrixExpected1{3};
    auto testMatrix1 = testMatrixExpected1;
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    checkMatrixULPs(testMatrix1, testMatrixExpected1, 0);
    // 1x1 matrix.
    const hmeigens::SquareMatrix testMatrixExpected2{{{HMS(6.7), HMS(4.2)}}};
    auto testMatrix2 = testMatrixExpected2;
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2);
    checkMatrixULPs(testMatrix2, testMatrixExpected2, 0);
    // Generic upper triangular matrix.
    const hmeigens::SquareMatrix testMatrixExpected3{
        {{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}, {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(0.), HMS(0.)}, {HMS(6.), HMS(6.)}, {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(16.), HMS(16.)}}
    };
    auto testMatrix3 = testMatrixExpected3;
    hmeigens::Eigenvalues eigens3;
    hmeigens::findEigenvaluesInPlace(testMatrix3, eigens3);
    checkMatrixULPs(testMatrix3, testMatrixExpected3, 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver takes the diagonal exactly as the eigenvalues for an already upper triangular matrix.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN an upper triangular matrix
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it
    // THEN  the values are exactly its diagonal, in order, and the exponent is 0
    //
    // 0 ULPs tolerance. The matrix is only scaled by powers of 2. (exact) and the diagonal is never changed.
    //
    // Null matrix.
    hmeigens::SquareMatrix testMatrix1{3};
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    REQUIRE(eigens1.values.size() == 3);
    for (std::size_t i = 0; i < eigens1.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(eigens1.values[i], hmeigens::Complex{}, 0);
    }
    CHECK(eigens1.exponent == 0);
    // 1x1 matrix.
    hmeigens::SquareMatrix testMatrix2{{{HMS(6.7), HMS(4.2)}}};
    const hmeigens::SquareMatrix::Container testValuesExpected2{{HMS(6.7), HMS(4.2)}};
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2);
    REQUIRE(eigens2.values.size() == testValuesExpected2.size());
    checkComplexULPs(eigens2.values[0], testValuesExpected2[0], 0);
    CHECK(eigens2.exponent == 0);
    // Generic upper triangular matrix.
    hmeigens::SquareMatrix testMatrix3{
        {{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}, {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(0.), HMS(0.)}, {HMS(6.), HMS(6.)}, {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)}, {HMS(0.), HMS(0.)},   {HMS(16.), HMS(16.)}}
    };
    const hmeigens::SquareMatrix::Container testValuesExpected3{{HMS(1.), HMS(1.)}, {HMS(6.), HMS(6.)}, {HMS(11.), HMS(11.)}, {HMS(16.), HMS(16.)}};
    hmeigens::Eigenvalues eigens3;
    hmeigens::findEigenvaluesInPlace(testMatrix3, eigens3);
    REQUIRE(eigens3.values.size() == testValuesExpected3.size());
    for (std::size_t i = 0; i < eigens3.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(eigens3.values[i], testValuesExpected3[i], 0);
    }
    CHECK(eigens3.exponent == 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver discards the contents of the hmeigens::Eigenvalues given as input.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN an hmeigens::Eigenvalues with non-empty .values and a generic .exponent
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it with a generic matrix that can be unscaled after the triangularization
    // THEN  .values has as many elements as the size of the matrix and the exponent is 0
    hmeigens::SquareMatrix testMatrix{
        {{HMS(1.), HMS(1.)},   {HMS(2.), HMS(2.)},   {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(5.), HMS(5.)},   {HMS(6.), HMS(6.)},   {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(9.), HMS(9.)},   {HMS(10.), HMS(10.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(13.), HMS(13.)}, {HMS(14.), HMS(14.)}, {HMS(15.), HMS(15.)}, {HMS(16.), HMS(16.)}}
    };
    hmeigens::Eigenvalues eigens;
    eigens.values = {{HMS(6.), HMS(7.)}, {HMS(-4.), HMS(-2.)}};
    eigens.exponent = 7000;
    hmeigens::findEigenvaluesInPlace(testMatrix, eigens);
    CHECK(eigens.values.size() == testMatrix.size());
    CHECK(eigens.exponent == 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver treats a negative tolerance factor as its absolute value.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it with two equal and opposite tolerance factors
    // THEN  the returned values and the produced matrices are identical
    //
    // 0 ULPs tolerance. The same operations are performed on both copies.
    //
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(1.), HMS(1.)},   {HMS(2.), HMS(2.)},   {HMS(3.), HMS(3.)},   {HMS(4.), HMS(4.)},
         {HMS(5.), HMS(5.)},   {HMS(6.), HMS(6.)},   {HMS(7.), HMS(7.)},   {HMS(8.), HMS(8.)},
         {HMS(9.), HMS(9.)},   {HMS(10.), HMS(10.)}, {HMS(11.), HMS(11.)}, {HMS(12.), HMS(12.)},
         {HMS(13.), HMS(13.)}, {HMS(14.), HMS(14.)}, {HMS(15.), HMS(15.)}, {HMS(16.), HMS(16.)}}
    };
    auto testMatrix2 = testMatrix1;
    hmeigens::Eigenvalues eigens1;
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1, HMS(.67));
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2, HMS(-.67));
    REQUIRE(eigens1.values.size() == eigens2.values.size());
    // Identical also means same order.
    for (std::size_t i = 0; i < eigens1.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(eigens2.values[i], eigens1.values[i], 0);
    }
    checkMatrixULPs(testMatrix2, testMatrix1, 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver transforms the matrix into an upper triangular matrix.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it
    // THEN  the matrix is transformed into an upper triangular one
    //
    // The tolerance is 0. on the check as hmeigens::makeUpperTriangularInPlace writes exact 0.s when a column is deflated. This loses no precision, as documented in its tests.
    //
    // Upper Hessenberg matrix.
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    CHECK(hmeigens::isUpperTriangular(testMatrix1, HMS(0.)));
    // Generic matrix.
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(1.), HMS(1.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(-3.), HMS(.5)}, {HMS(2.), HMS(0.)},    {HMS(0.), HMS(1.)},   {HMS(5.), HMS(0.)}}
    };
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2);
    CHECK(hmeigens::isUpperTriangular(testMatrix2, HMS(0.)));
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver correctly fills eigenvalues.values with the diagonal.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix and an hmeigens::Eigenvalues
    // WHEN  hmeigens::findEigenvaluesInPlace acts on them
    // THEN  after the triangularization the correct values are put into eigenvalues.values
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    REQUIRE(eigens1.values.size() == testMatrix1.size());
    for (std::size_t i = 0; i < eigens1.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(eigens1.values[i], testMatrix1(i, i), 0);
    }
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver finds correct eigenvalues for normal matrices within tolerance.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN normal matrices with known eigenvalues
    // WHEN  hmeigens::findEigenvaluesInPlace acts on them
    // THEN  the values match the known eigenvalues within tolerance (order-independent), and the exponent is 0
    //
    // Since this test checks the eigenvalues directly, it only makes sense on matrices that the theory grants can be checked this way.
    // Normal matrices, i.e. matrices that commute with their adjoint, have a cool theorem called Bauer-Fike theorem, quoted by Golub & Van Loan in the book used as a major reference for this project, that says that these matrices are well behaved.
    // The details here are not important, what matters is that these matrices can be checked using hmeigens::getTolerance as a bound for the error, while generics cannot, as the algorithm cannot give a bound on the error on the eigenvalues of a generic matrix. I know, it's sad, but I'm not the first one to have this problem, and I won't be the last.
    // All matrices below are normal, and this property as well as their eigenvalues have been verified on WolframAlpha.
    //
    // Upper Hessenberg matrix.
    // Here the eigenvalues are 1 and 4.
    hmeigens::SquareMatrix testMatrix1{
        {{HMS(2.), HMS(0.)}, {HMS(1.), HMS(-1.)},
         {HMS(1.), HMS(1.)}, {HMS(3.), HMS(0.)}}
    };
    const auto tolerance1 = kInverse*hmeigens::getTolerance(testMatrix1);
    const hmeigens::SquareMatrix::Container testValuesExpected1{{HMS(1.), HMS(0.)}, {HMS(4.), HMS(0.)}};
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    checkComplexSets(eigens1.values, testValuesExpected1, tolerance1);
    CHECK(eigens1.exponent == 0);
    // Circulant matrix (https://en.wikipedia.org/wiki/Circulant_matrix) with real elements.
    // For a size 4 circulant whose first row is (a, b, c, d) the eigenvalues are a+b*w+c*w^2+d*w^3, where for each eigenvalue w is respectively 1, i, -1, -i .
    // Here the eigenvalues are 10, -2-2i, -2, and -2+2i.
    hmeigens::SquareMatrix testMatrix2{
        {{HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}, {HMS(3.), HMS(0.)}, {HMS(4.), HMS(0.)},
         {HMS(4.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}, {HMS(3.), HMS(0.)},
         {HMS(3.), HMS(0.)}, {HMS(4.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)},
         {HMS(2.), HMS(0.)}, {HMS(3.), HMS(0.)}, {HMS(4.), HMS(0.)}, {HMS(1.), HMS(0.)}}
    };
    const auto tolerance2 = kInverse*hmeigens::getTolerance(testMatrix2);
    const hmeigens::SquareMatrix::Container testValuesExpected2{{HMS(10.), HMS(0.)}, {HMS(-2.), HMS(-2.)}, {HMS(-2.), HMS(0.)}, {HMS(-2.), HMS(2.)}};
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2);
    checkComplexSets(eigens2.values, testValuesExpected2, tolerance2);
    CHECK(eigens2.exponent == 0);
    // Circulant matrix with complex elements.
    // Same construction as above.
    // Here the eigenvalues are 7/2, 1+7/2i, -3/2, and -1+1/2i.
    hmeigens::SquareMatrix testMatrix3{
        {{HMS(1.), HMS(1.)},  {HMS(2.), HMS(0.)},  {HMS(0.), HMS(-1.)}, {HMS(.5), HMS(0.)},
         {HMS(.5), HMS(0.)},  {HMS(1.), HMS(1.)},  {HMS(2.), HMS(0.)},  {HMS(0.), HMS(-1.)},
         {HMS(0.), HMS(-1.)}, {HMS(.5), HMS(0.)},  {HMS(1.), HMS(1.)},  {HMS(2.), HMS(0.)},
         {HMS(2.), HMS(0.)},  {HMS(0.), HMS(-1.)}, {HMS(.5), HMS(0.)},  {HMS(1.), HMS(1.)}}
    };
    const auto tolerance3 = kInverse*hmeigens::getTolerance(testMatrix3);
    const hmeigens::SquareMatrix::Container testValuesExpected3{{HMS(3.5), HMS(0.)}, {HMS(1.), HMS(3.5)}, {HMS(-1.5), HMS(0.)}, {HMS(1.), HMS(.5)}};
    hmeigens::Eigenvalues eigens3;
    hmeigens::findEigenvaluesInPlace(testMatrix3, eigens3);
    checkComplexSets(eigens3.values, testValuesExpected3, tolerance3);
    CHECK(eigens3.exponent == 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver works independently of scale.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix and two scaled versions of it, one upscaled and one downscaled by 2. raised to a large exponent
    // WHEN  hmeigens::findEigenvaluesInPlace acts on them
    // THEN  the three sets of eigenvalues are the same up to the scaling factor
    //
    // This test verifies that the matrix is scaled, and that its tolerance is computed on the correct matrix. The work after the scaling is done on 3 identical matrices, so they must give identical eigenvalues up to the scaling.
    // Note that this holds as long as nothing becomes subnormal, as scaling those by powers of 2. is not exact.
    const hmeigens::SquareMatrix testMatrixReference{
        {{HMS(1.), HMS(-1.)},  {HMS(21.), HMS(-21.)},  {HMS(121.), HMS(-121.)},
         {HMS(41.), HMS(12.)}, {HMS(12.), HMS(141.)},  {HMS(17.), HMS(-1.3)},
         {HMS(1.), HMS(1.)},   {HMS(1.42), HMS(1.67)}, {HMS(19.), HMS(1.3)}}
    };
    auto testMatrix1 = testMatrixReference;
    hmeigens::Eigenvalues eigens1;
    hmeigens::findEigenvaluesInPlace(testMatrix1, eigens1);
    // Huge upscale. The largest component is 141.<2.^8 so the matrix is still finite.
    const int exponent2 = maxExp-8;
    auto testMatrix2 = testMatrixReference;
    hmeigens::scaleInPlace(testMatrix2, exponent2);
    hmeigens::Eigenvalues eigens2;
    hmeigens::findEigenvaluesInPlace(testMatrix2, eigens2);
    CHECK(eigens2.exponent == 0);
    REQUIRE(eigens1.values.size() == eigens2.values.size());
    for (std::size_t i = 0; i < eigens2.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(
            hmeigens::Complex{
                std::scalbn(eigens2.values[i].real(), -exponent2),
                std::scalbn(eigens2.values[i].imag(), -exponent2)
            },
            eigens1.values[i],
            0
        );
    }
    // Huge downscale (still above the subnormals). Here the 8 is large enough to prevent the values from becoming submormal.
    const int exponent3 = minExpNorm+8;
    auto testMatrix3 = testMatrixReference;
    hmeigens::scaleInPlace(testMatrix3, exponent3);
    hmeigens::Eigenvalues eigens3;
    hmeigens::findEigenvaluesInPlace(testMatrix3, eigens3);
    CHECK(eigens3.exponent == 0);
    REQUIRE(eigens1.values.size() == eigens3.values.size());
    for (std::size_t i = 0; i < eigens3.values.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(
            hmeigens::Complex{
                std::scalbn(eigens3.values[i].real(), -exponent3),
                std::scalbn(eigens3.values[i].imag(), -exponent3)
            },
            eigens1.values[i],
            0
        );
    }
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver uses toleranceFactor correctly.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix and a tolerance factor
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it with the factor
    // THEN  the output is identical to that of hmeigens::makeUpperTriangularInPlace with the factor times hmeigens::getTolerance
    //
    // The test is built such that the parts of the function that are not affected by toleranceFactor are skipped. The matrix is upper Hessenberg and the largest component is such that hmeigens::scaleByLargestInPlace returns 0 and effectively does no work.
    // This also means that the tolerance is 0 ULPs on the check.
    const hmeigens::Scalar factor = HMS(1e6);
    hmeigens::SquareMatrix testMatrixReference{
        {{HMS(-.5), HMS(.75)},  {HMS(.0625), HMS(-.125)}, {HMS(1.), HMS(.25)},    {HMS(1.75), HMS(0.)},
         {HMS(.75), HMS(-.25)}, {HMS(-.09375), HMS(.5)},  {HMS(.125), HMS(.1875)}, {HMS(.25), HMS(.25)},
         {HMS(0.), HMS(0.)},    {HMS(.21875), HMS(.25)},  {HMS(.5), HMS(-.0625)},  {HMS(-.25), HMS(.5)},
         {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},       {HMS(0.), HMS(0.)},      {HMS(1.25), HMS(0.)}}
    };
    auto testMatrix = testMatrixReference;
    hmeigens::Eigenvalues eigens;
    hmeigens::findEigenvaluesInPlace(testMatrix, eigens, factor);
    REQUIRE(eigens.exponent == 0);
    // Manually built reference.
    auto testMatrixExpected = testMatrixReference;
    hmeigens::makeUpperTriangularInPlace(
        testMatrixExpected,
        factor*hmeigens::getTolerance(testMatrixExpected)
    );
    hmeigens::Eigenvalues eigensDefault;
    // Using the reference for this check spares a copy.
    hmeigens::findEigenvaluesInPlace(testMatrixReference, eigensDefault);
    // The test's toleranceFactor must be large enough to change the result, or this case is meaningless.
    REQUIRE(testMatrixExpected.diagonal() != testMatrixReference.diagonal());
    checkMatrixULPs(testMatrix, testMatrixExpected, 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver returns the correct exponent when scaling back would overflow.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix whose eigenvalues overflow
    // WHEN  hmeigens::findEigenvaluesInPlace acts on it
    // THEN  the matrix is finite, eigenvalues.exponent is not 0, and the elements of eigenvalues.values multiplied by 2^exponent are the eigenvalues
    //
    // Here the eigenvalues are 0. and 2.*max.
    hmeigens::SquareMatrix testMatrix{
        {{max, HMS(0.)}, {max, HMS(0.)},
         {max, HMS(0.)}, {max, HMS(0.)}}
    };
    // The function works on a scaled version of the matrix to prevent overflows.
    auto testMatrixScaled = testMatrix;
    // The returned exponent here is not needed.
    static_cast<void>(hmeigens::scaleByLargestInPlace(testMatrixScaled));
    // This tolerance is needed to compare the values effectively, as it is the one the function uses internally (with K cancelled, see the definition of kInvers at the top of the file).
    const auto tolerance = kInverse*hmeigens::getTolerance(testMatrixScaled);
    //
    hmeigens::Eigenvalues eigens;
    hmeigens::findEigenvaluesInPlace(testMatrix, eigens);
    // The value of max was scaled by 2^-maxExp, so the exponent is maxExp.
    REQUIRE(eigens.exponent == maxExp);
    const hmeigens::SquareMatrix::Container testValuesExpected{
        {HMS(2.)*std::scalbn(max, -maxExp), HMS(0.)},
        {HMS(0.), HMS(0.)}};
    checkComplexSets(eigens.values, testValuesExpected, tolerance);
    CHECK(hmeigens::isFinite(testMatrix));
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver throws when it fails to triangularize and alters its input as documented.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix that can be unscaled and an hmeigens::Eigenvalues with non-empty .values and a generic .exponent
    // WHEN  hmeigens::findEigenvaluesInPlace fails to triangularize the matrix within attemptsLimit
    // THEN  it throws std::runtime_error with the correct message, eigenvalues.values is empty and eigenvalues.exponent is 0
    hmeigens::SquareMatrix testMatrix{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    hmeigens::Eigenvalues eigens;
    eigens.values = {{HMS(6.), HMS(7.)}, {HMS(-4.), HMS(-2.)}};
    eigens.exponent = 100;
    CHECK_THROWS_MATCHES(
        hmeigens::findEigenvaluesInPlace(
            testMatrix,
            eigens,
            // A tolerance of 0. ensures this reduction will not succeed as the matrix cannot deflate this quickly.
            HMS(0.),
            3,
            0
        ),
        std::runtime_error,
        Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("Number of eigenvalues found: 1."))
    );
    CHECK(eigens.values.empty());
    CHECK(eigens.exponent == 0);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver leaves the matrix similar to the input on a failed triangularization.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix
    // WHEN  hmeigens::findEigenvaluesInPlace fails to triangularize it within attemptsLimit
    // THEN  the matrix is left similar to the input
    const hmeigens::SquareMatrix testMatrixExpected{
        {{HMS(-2.), HMS(3.)}, {HMS(.25), HMS(-.5)},  {HMS(4.), HMS(1.)},   {HMS(7.), HMS(0.)},
         {HMS(3.), HMS(-1.)}, {HMS(-.375), HMS(2.)}, {HMS(.5), HMS(.75)},  {HMS(1.), HMS(1.)},
         {HMS(0.), HMS(0.)},  {HMS(.875), HMS(1.)},  {HMS(2.), HMS(-.25)}, {HMS(-1.), HMS(2.)},
         {HMS(0.), HMS(0.)},  {HMS(0.), HMS(0.)},    {HMS(0.), HMS(0.)},   {HMS(5.), HMS(0.)}}
    };
    auto testMatrix = testMatrixExpected;
    hmeigens::Eigenvalues eigens;
    // This check fails the test if the function does not throw and skips the checks below, which wouldn't make sense.
    REQUIRE_THROWS_AS(
        hmeigens::findEigenvaluesInPlace(
            testMatrix,
            eigens,
            // A tolerance of 0. ensures this reduction will not succeed as the matrix cannot deflate this quickly.
            HMS(0.),
            // A few passes to change it significantly enough.
            3,
            0
        ),
        std::runtime_error
    );
    checkRealAbs(
        testMatrix.norm(),
        testMatrixExpected.norm(),
        hmeigens::normPreservationTolerance(testMatrixExpected)
    );
    checkTracesIdentity(testMatrix, testMatrixExpected);
}

TEST_CASE("Eigenvalues solver test: the in-place eigenvalue solver keeps the exponent on a failed triangularization when the matrix cannot be scaled back.", "[eigenvalues_solver][findEigenvaluesInPlace]") {
    // GIVEN a matrix that cannot be unscaled
    // WHEN  hmeigens::findEigenvaluesInPlace fails to triangularize it within attemptsLimit
    // THEN  the matrix is finite and eigenvalues.exponent is not 0
    hmeigens::SquareMatrix testMatrix{
        {{HMS(0.), HMS(0.)},            {HMS(.6)*max, HMS(.8)*max},
         {HMS(.6)*max, -(HMS(.8)*max)}, {HMS(0.), HMS(0.)}}
    };
    hmeigens::Eigenvalues eigens;
    // This check fails the test if the function does not throw and skips the checks below, which wouldn't make sense.
    REQUIRE_THROWS_AS(
        hmeigens::findEigenvaluesInPlace(
            testMatrix,
            eigens,
            // A tolerance of 0. ensures this reduction will not succeed as the matrix cannot deflate this quickly.
            HMS(0.),
            // A single pass to transform it into a matrix that cannot be scaled back.
            1,
            0
        ),
        std::runtime_error
    );
    CHECK(eigens.exponent == maxExp);
    CHECK(hmeigens::isFinite(testMatrix));
}

/* --------------------------------------------- */
/* ------------- Helper test cases ------------- */
/* --------------------------------------------- */
//
/* --------------------------------------------- */
/* -------------- checkComplexSets ------------- */
/* --------------------------------------------- */
//
// This helper is elaborate enough to warrant some testing.
// For now it's here, as it's only ever used in this file.
// If needed later, these can be moved wherever.
//
TEST_CASE("Eigenvalues solver helper test: sets of complex numbers with the same elements match regardless of order.", "[eigenvalues_solver][helper][checkComplexSets]") {
    // GIVEN two sets of complex numbers with the same elements
    // WHEN  checkComplexSets compares them
    // THEN  they match within tolerance no matter the order of the elements
    //
    // The tolerance is not a value that is enforced in this test, but an arbitrary parameter.
    const hmeigens::Scalar tolerance = HMS(.1);
    // Same order.
    const hmeigens::SquareMatrix::Container testSet1{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(0.)}, {HMS(0.), HMS(-3.)}};
    const hmeigens::SquareMatrix::Container testSetExpected1{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(0.)}, {HMS(0.), HMS(-3.)}};
    checkComplexSets(testSet1, testSetExpected1, tolerance);
    // Different order.
    const hmeigens::SquareMatrix::Container testSet2{{HMS(0.), HMS(-3.)}, {HMS(1.), HMS(1.)}, {HMS(2.), HMS(0.)}};
    const hmeigens::SquareMatrix::Container testSetExpected2{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(0.)}, {HMS(0.), HMS(-3.)}};
    checkComplexSets(testSet2, testSetExpected2, tolerance);
    // Different order, with repeated elements.
    const hmeigens::SquareMatrix::Container testSet3{{HMS(6.7), HMS(6.7)}, {HMS(4.2), HMS(4.2)}, {HMS(6.7), HMS(6.7)}};
    const hmeigens::SquareMatrix::Container testSetExpected3{{HMS(6.7), HMS(6.7)}, {HMS(6.7), HMS(6.7)}, {HMS(4.2), HMS(4.2)}};
    checkComplexSets(testSet3, testSetExpected3, tolerance);
    // Different but still within tolerance of each other.
    const hmeigens::SquareMatrix::Container testSet4{{HMS(1.05), HMS(.95)}, {HMS(1.95), HMS(.05)}, {HMS(-.05), HMS(-3.05)}};
    const hmeigens::SquareMatrix::Container testSetExpected4{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(0.)}, {HMS(0.), HMS(-3.)}};
    checkComplexSets(testSet4, testSetExpected4, tolerance);
}

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The checks below MUST fail. They are tagged as [!shouldfail], so Catch2 reports them as passing if they fail.
// In these cases there can only be one comparison per test. Catch2 reports a case as failing if even a single comparison fails, so if another one passed when it shouldn't, it wouldn't be reported correctly.
//
TEST_CASE("Eigenvalues solver helper test: sets with a single element outside tolerance do not match.", "[eigenvalues_solver][helper][checkComplexSets][!shouldfail]") {
    // GIVEN two sets of complex numbers with the same elements within tolerance except for one
    // WHEN  checkComplexSets compares them
    // THEN  they do not match
    //
    const hmeigens::SquareMatrix::Container testSet{{HMS(6.), HMS(7.)}, {HMS(4.), HMS(2.)}, {HMS(1.), HMS(1.)}};
    const hmeigens::SquareMatrix::Container testSetExpected{{HMS(6.), HMS(7.)}, {HMS(4.), HMS(2.)}, {HMS(100.), HMS(1.)}};
    checkComplexSets(testSet, testSetExpected, HMS(1.));
}

TEST_CASE("Eigenvalues solver helper test: sets with the same elements but repeated a different number of times do not match.", "[eigenvalues_solver][helper][checkComplexSets][!shouldfail]") {
    // GIVEN two sets of complex numbers with the same elements but repeated a different number of times
    // WHEN  checkComplexSets compares them
    // THEN  they do not match
    //
    // This case is fundamental for sets of eigenvalues with different multiplicities.
    //
    const hmeigens::SquareMatrix::Container testSet{{HMS(1.), HMS(0.)}, {HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}};
    const hmeigens::SquareMatrix::Container testSetExpected{{HMS(1.), HMS(0.)}, {HMS(2.), HMS(0.)}, {HMS(2.), HMS(0.)}};
    checkComplexSets(testSet, testSetExpected, HMS(.1));
}

TEST_CASE("Eigenvalues solver helper test: sets with different sizes do not match.", "[eigenvalues_solver][helper][checkComplexSets][!shouldfail]") {
    // GIVEN two sets of complex numbers with different sizes
    // WHEN  checkComplexSets compares them
    // THEN  they do not match
    const hmeigens::SquareMatrix::Container testSet{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}};
    const hmeigens::SquareMatrix::Container testSetExpected{{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}, {HMS(3.), HMS(3.)}};
    checkComplexSets(testSet, testSetExpected, HMS(.1));
}

#undef HMS
