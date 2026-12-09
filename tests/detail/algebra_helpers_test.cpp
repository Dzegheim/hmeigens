// Test file for algebra_helpers.hpp/.cpp.
// Sections:
// - constants;
// - helpers;
// - test cases:
//      - hmeigens::detail::twoNorm;
//      - hmeigens::detail::complexUnitVector;
//      - hmeigens::detail::product;
//      - hmeigens::detail::largestComponent;
//      - hmeigens::detail::scaleComplex;
//      - hmeigens::detail::normalizeVectorInPlace.
#include "hmeigens/detail/algebra_helpers.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/tolerances.hpp"
#include "hmeigens/square_matrix.hpp"

#include "../comparison_helpers.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cstdint>       // For std::uint64_t
#include <cstddef>       // For std::size_t
#include <cmath>         // For std::sqrt, std::hypot, std::scalbn
#include <limits>        // For std::numeric_limits

// Readability of tests.
using hmeigens::test::checkRealULPs;
using hmeigens::test::checkComplexULPs;
#define HMS HMEIGENS_MAKE_SCALAR

/* --------------------------------------------- */
/* ----------------- Constants ----------------- */
/* --------------------------------------------- */
//
// Tolerance for the hmeigens::detail::complexUnitVector function.
// The function uses std::hypot, so it will have at least HMEIGENS_HYPOT_ULPS of tolerance. The division is another half ULP, as it is correctly rounded.
// Since the error is relative, they must all be doubled, as per the discussion in tolerances.hpp.
// This is kept local, and out of tolerances.hpp, as it is a simple computation and belongs to hmeigens::detail, which is not documented via Doxygen.
constexpr std::uint64_t CUVTol = 2*HMEIGENS_HYPOT_ULPS+1;

// Others.
constexpr hmeigens::Scalar max = std::numeric_limits<hmeigens::Scalar>::max();
constexpr hmeigens::Scalar lowest = std::numeric_limits<hmeigens::Scalar>::lowest();
constexpr hmeigens::Scalar min = std::numeric_limits<hmeigens::Scalar>::min();
constexpr hmeigens::Scalar denormMin = std::numeric_limits<hmeigens::Scalar>::denorm_min();

/* --------------------------------------------- */
/* ------------------ Helpers ------------------ */
/* --------------------------------------------- */
//
// This helper checks that all elements of an hmeigens::SquareMatrix::Container match the ones of a reference hmeigens::SquareMatrix::Container within toleranceULPs.
static void checkVector(const hmeigens::SquareMatrix::Container& toCheck, const hmeigens::SquareMatrix::Container& expected, std::uint64_t toleranceULPs) {
    // If the sizes don't match, this test makes no sense.
    REQUIRE(toCheck.size() == expected.size());
    for(std::size_t i = 0; i < toCheck.size(); ++i) {
        CAPTURE(i);
        checkComplexULPs(
            toCheck[i],
            expected[i],
            toleranceULPs
        );
    }
    return;
}

// Tolerance for the elements of vectors normalized by hmeigens::detail::normalizeVectorInPlace. The value is twice hmeigens::normTolerance for the relative errors (see CUVTol) and 1 extra for the division.
static std::uint64_t normalizeVectorTolerance(const std::size_t size) {
    return 2*hmeigens::normTolerance(size)+1;
}

/* ------------------------------------------------ */
/* ------------------ Test cases ------------------ */
/* ------------------------------------------------ */
//
/* ------------------------------------------------ */
/* ----------- hmeigens::detail::twoNorm ---------- */
/* ------------------------------------------------ */
//
/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The hmeigens::detail::twoNorm function was originally the hmeigens::SquareMatrix::norm function, its body was simply moved to allow it to be called on other ranges as well, and the norm function became a wrapper.
// Most of the behaviours expected by this function are therefore already tested in square_matrix_test.cpp, and have been left there during the move.
// The only behaviours tested here are those that are not specific to matrices.
// On test tolerance: the tolerance was discussed extensively in tolerances.hpp for hmeigens::normTolerance. The tests here use the same tolerance, even though it is larger, as it squares the size. The vectors used are small, so this does not alter the reliability in any meaningful way.
// Tests that require exactness are still exact.
//
// All tests are performed using hmeigens::SquareMatrix::Container as the data type, since this is the type that is used throughout the code.
TEST_CASE("2-norm test: empty containers.", "[algebra_helpers][detail][twoNorm]") {
    // GIVEN an empty container
    // WHEN  its 2-norm is computed
    // THEN  it is 0.
    checkRealULPs(
        hmeigens::detail::twoNorm(hmeigens::SquareMatrix::Container{}),
        HMS(0.),
        0
    );
}

TEST_CASE("2-norm test: containers whose length isn't a perfect square.", "[algebra_helpers][detail][twoNorm]") {
    // GIVEN a container whose length is not a perfect square holding hmeigens::Complex elements
    // WHEN  its 2-norm is computed
    // THEN  it is the expected value
    //
    // Zero-filled container. Must be exact.
    checkRealULPs(
        hmeigens::detail::twoNorm(hmeigens::SquareMatrix::Container(3)),
        HMS(0.),
        0
    );
    // Arbitrary container.
    checkRealULPs(
        hmeigens::detail::twoNorm(hmeigens::SquareMatrix::Container{
            {HMS(3.), HMS(0.)}, {HMS(0.), HMS(4.)}
        }),
        HMS(5.),
        hmeigens::normTolerance(2)
    );
}

TEST_CASE("2-norm test: non-null starting value.", "[algebra_helpers][detail][twoNorm]") {
    // GIVEN a non-null starting value for the norm
    // WHEN  the 2-norm of various kinds of vectors is computed
    // THEN  it is the expected value
    //
    // Empty container. Must be exactly unchanged.
    // Minimum value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{},
            denormMin
        ),
        denormMin,
        0
    );
    // Maximum value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{},
            max
        ),
        max,
        0
    );
    // Generic value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{},
            HMS(67.)
        ),
        HMS(67.),
        0
    );
    // Negative value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{},
            HMS(-67.)
        ),
        HMS(67.),
        0
    );
    // Zero-filled container. Must be exact.
    // Minimum value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container(4),
            denormMin
        ),
        denormMin,
        0
    );
    // Maximum value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container(4),
            max
        ),
        max,
        0
    );
    // Generic value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container(4),
            HMS(67.)
        ),
        HMS(67.),
        0
    );
    // Arbitrary container.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{
                {HMS(3.), HMS(0.)}, {HMS(0.), HMS(4.)}
            },
            HMS(12.)
        ),
        HMS(13.),
        hmeigens::normTolerance(3)
    );
    // Extremes. Tolerance has a +1 for the roundings in the expected value.
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{
                max/HMS(2.)
            },
            max/HMS(2.)
        ),
        max/HMS(2.)*std::sqrt(HMS(2.)),
        hmeigens::normTolerance(2)+1
    );
    checkRealULPs(
        hmeigens::detail::twoNorm(
            hmeigens::SquareMatrix::Container{
                min
            },
            min
        ),
        min*std::sqrt(HMS(2.)),
        hmeigens::normTolerance(2)+1
    );
    // No subnormal elements as they have reduced precision and checking with ULPs is basically meaningless. Where full precision is needed the "safe" norm is computed with hmeigens::detail::normalizeVectorInPlace, which scales the elements before calling this function.
}


/* ------------------------------------------------ */
/* ------ hmeigens::detail::complexUnitVector ----- */
/* ------------------------------------------------ */
//
TEST_CASE("Complex unit vector test: the direction is correct.", "[algebra_helpers][detail][complexUnitVector]") {
    // GIVEN a complex number
    // WHEN  its associated complex unit vector is computed
    // THEN  it is the expected vector with the correct length
    //
    // Special case: (0.; 0.).
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({HMS(0.), HMS(0.)}),
        {HMS(1.), HMS(0.)},
        // It must return exactly 1., so no tolerance allowed.
        0
    );
    // Notable directions.
    // Real, positive.
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({HMS(6.7), HMS(0.)}),
        {HMS(1.), HMS(0.)},
        CUVTol
    );
    // Real, negative.
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({HMS(-4.2), HMS(0.)}),
        {HMS(-1.), HMS(0.)},
        CUVTol
    );
    // Imaginary, positive.
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({HMS(0.), HMS(1000.)}),
        {HMS(0.), HMS(1.)},
        CUVTol
    );
    // Imaginary, negative.
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({HMS(0.), HMS(-3.141592653)}),
        {HMS(0.), HMS(-1.)},
        CUVTol
    );
    // Generic input.
    const hmeigens::Complex z{HMS(12.), HMS(-6.)};
    const hmeigens::Complex zCUV = hmeigens::detail::complexUnitVector(z);
    // The expected value is (2/sqrt(5); -1/sqrt(5)).
    // This check already verifies the vector is unitary, as the norm of the expected value is 1: sqrt(4/5+1/5) = 1.
    checkComplexULPs(
        zCUV,
        hmeigens::Complex{HMS(2.)/std::sqrt(HMS(5.)), HMS(-1.)/std::sqrt(HMS(5.))},
        // Tolerance is CUVTol+2, with 1 ULP being from the std::sqrt function, and 1 from the division, as both are correctly rounded.
        CUVTol+2
    );
    // Subnormal inputs. If the norm is computed in the unsafe manner the resulting number is not unit-length.
    const hmeigens::Complex expectedCUV{HMS(1.)/std::sqrt(HMS(2.)), HMS(1.)/std::sqrt(HMS(2.))};
    const auto subnorm = std::scalbn(min, -10);
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({subnorm, subnorm}),
        expectedCUV,
        CUVTol+2
    );
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({denormMin, denormMin}),
        expectedCUV,
        CUVTol+2
    );
    // Very large value. If the norm is computed in the unsafe manner this would become (0.; 0.).
    checkComplexULPs(
        hmeigens::detail::complexUnitVector({max, max}),
        expectedCUV,
        CUVTol+2
    );
}

/* ------------------------------------------------ */
/* ----------- hmeigens::detail::product ---------- */
/* ------------------------------------------------ */
//
TEST_CASE("Complex product test: the value is correct.", "[algebra_helpers][detail][product]") {
    // GIVEN two complex numbers
    // WHEN  their product is computed by hmeigens::detail::product
    // THEN  it is correct
    //
    // The tolerance is 0 ULPs, as all operations performed in the function are correctly rounded, and here they are performed on exactly representable values, and have exactly representable results.
    //
    // Trivial cases.
    checkComplexULPs(
        hmeigens::detail::product(
            hmeigens::Complex{HMS(0.), HMS(0.)},
            hmeigens::Complex{HMS(6.), HMS(7.)}
            ),
        hmeigens::Complex{HMS(0.), HMS(0.)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::product(
            hmeigens::Complex{HMS(6.), HMS(7.)},
            hmeigens::Complex{HMS(0.), HMS(0.)}
            ),
        hmeigens::Complex{HMS(0.), HMS(0.)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::product(
            hmeigens::Complex{HMS(1.), HMS(0.)},
            hmeigens::Complex{HMS(6.), HMS(7.)}
            ),
        hmeigens::Complex{HMS(6.), HMS(7.)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::product(
            hmeigens::Complex{HMS(6.), HMS(7.)},
            hmeigens::Complex{HMS(0.), HMS(-1.)}
            ),
        hmeigens::Complex{HMS(7.), HMS(-6.)},
        0
    );
    // Generic values.
    checkComplexULPs(
        hmeigens::detail::product(
            hmeigens::Complex{HMS(1.), HMS(2.)},
            hmeigens::Complex{HMS(3.), HMS(4.)}
            ),
        hmeigens::Complex{HMS(-5.), HMS(10.)},
        0
    );
}

/* ------------------------------------------------ */
/* ------ hmeigens::detail::largestComponent ------ */
/* ------------------------------------------------ */
//
TEST_CASE("Largest component test: the value is correct.", "[algebra_helpers][detail][largestComponent]") {
    // GIVEN a vector of complex numbers
    // WHEN  hmeigens::detail::largestComponent acts on it
    // THEN  it returns the expected value
    //
    // Tests are all exact. No operation is performed on the data.
    //
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{HMS(0.)}
        ),
        HMS(0.),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(-0.), HMS(-0.)},
                {HMS(-0.), HMS(-0.)},
                {HMS(-0.), HMS(-0.)}
            }
        ),
        HMS(0.),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(-3.), HMS(2.)}
            }
        ),
        HMS(3.),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(1.), HMS(1.)},
                {HMS(-.5), HMS(-70.)},
                {HMS(2.), HMS(0.)}
            }
        ),
        HMS(70.),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(1.e-6), HMS(1.e-6)},
                {HMS(1.e-6), HMS(1.e-6)},
                {HMS(6.7), HMS(1.e-6)}
            }
        ),
        HMS(6.7),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(6.7), HMS(1.e-6)},
                {HMS(1.e-6), HMS(1.e-6)},
                {HMS(1.e-6), HMS(1.e-6)}
            }
        ),
        HMS(6.7),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(-4.2), HMS(4.2)}
            }
        ),
        HMS(4.2),
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {lowest, HMS(0.)}
            }
        ),
        max,
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {max, HMS(0.)}
            }
        ),
        max,
        0
    );
    checkRealULPs(
        hmeigens::detail::largestComponent(
            hmeigens::SquareMatrix::Container{
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)},
                {HMS(0.), denormMin},
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)},
                {HMS(0.), HMS(0.)}
            }
        ),
        denormMin,
        0
    );
}

/* ------------------------------------------------ */
/* -------- hmeigens::detail::scaleComplex -------- */
/* ------------------------------------------------ */
//
// Tolerance is 0: scaling by a power of 2 is exact.
//
TEST_CASE("Complex scaling test: the value is correct.", "[algebra_helpers][detail][scaleComplex]") {
    // GIVEN a complex number z and an integer exponent m
    // WHEN  hmeigens::detail::scaleComplex is used on them
    // THEN  the value it returns is z*2^m
    //
    // z = 0.
    checkComplexULPs(
        hmeigens::detail::scaleComplex(hmeigens::Complex{}, 123456),
        hmeigens::Complex{},
        0
    );
    // Generic z, various exponents.
    const hmeigens::Complex z{HMS(-2.), HMS(3.)};
    checkComplexULPs(
        hmeigens::detail::scaleComplex(z, 0),
        z,
        0
    );
    checkComplexULPs(
        hmeigens::detail::scaleComplex(z, 1),
        hmeigens::Complex{HMS(-4.), HMS(6.)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::scaleComplex(z, -1),
        hmeigens::Complex{HMS(-1.), HMS(1.5)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::scaleComplex(z, 10),
        hmeigens::Complex{HMS(-2048.), HMS(3072.)},
        0
    );
    checkComplexULPs(
        hmeigens::detail::scaleComplex(z, -10),
        hmeigens::Complex{HMS(-0.001953125), HMS(0.0029296875)},
        0
    );
}

TEST_CASE("Complex scaling test: scaling a number by a value and then by its inverse does not alter it.", "[algebra_helpers][detail][scaleComplex]") {
    // GIVEN a complex number z
    // WHEN  hmeigens::detail::scaleComplex is used on it with two equal and opposite exponents
    // THEN  the value is unchanged
    const int m = 4;
    const hmeigens::Complex z{HMS(6.7), HMS(4.2)};
    auto z2 = hmeigens::detail::scaleComplex(z, m);
    z2 = hmeigens::detail::scaleComplex(z2, -m);
    checkComplexULPs(z, z2, 0);
}

/* ------------------------------------------------ */
/* --- hmeigens::detail::normalizeVectorInPlace --- */
/* ------------------------------------------------ */
//
// Tolerance on the norm is hmeigens::normTolerance. Tolerance on the vector elements is normalizeVectorTolerance, unless specified for that case.
//
TEST_CASE("Vector normalization test: the value is correct (normal norms).", "[algebra_helpers][detail][normalizeVectorInPlace]") {
    // GIVEN a vector with a normal norm
    // WHEN  it is normalized by hmeigens::detail::normalizeVectorInPlace
    // THEN  its norm is 1. within tolerance, and the returned norm is correct
    //
    using Container = hmeigens::SquareMatrix::Container;
    // Null vector. Tolerance is 0.
    const Container vectorExpected1{HMS(0.)};
    Container vector1 = vectorExpected1;
    const auto n1 = hmeigens::detail::normalizeVectorInPlace(vector1);
    checkRealULPs(n1, HMS(0.), 0);
    checkVector(vector1, vectorExpected1, 0);
    const Container vectorExpected2{HMS(0.), HMS(0.), HMS(0.)};
    Container vector2 = vectorExpected2;
    const auto n2 = hmeigens::detail::normalizeVectorInPlace(vector2);
    checkRealULPs(n2, HMS(0.), 0);
    checkVector(vector2, vectorExpected2, 0);
    // Non-null vectors.
    // Single element.
    const Container vectorExpected3{{HMS(.6), HMS(.8)}};
    Container vector3{{HMS(3.), HMS(4.)}};
    const auto n3 = hmeigens::detail::normalizeVectorInPlace(vector3);
    checkRealULPs(n3, HMS(5.), hmeigens::normTolerance(1));
    checkVector(vector3, vectorExpected3, normalizeVectorTolerance(1));
    // Purely real or imaginary elements.
    const Container vectorExpected4{{HMS(.6), HMS(0.)}, {HMS(0.), HMS(.8)}};
    Container vector4{{HMS(3.), HMS(0.)}, {HMS(0.), HMS(4.)}};
    const auto n4 = hmeigens::detail::normalizeVectorInPlace(vector4);
    checkRealULPs(n4, HMS(5.), hmeigens::normTolerance(2));
    checkVector(vector4, vectorExpected4, normalizeVectorTolerance(2));
    const Container vectorExpected5{{HMS(0.), HMS(.6)}, {HMS(-.8), HMS(0.)}};
    Container vector5{{HMS(0.), HMS(3.)}, {HMS(-4.), HMS(0.)}};
    const auto n5 = hmeigens::detail::normalizeVectorInPlace(vector5);
    checkRealULPs(n5, HMS(5.), hmeigens::normTolerance(2));
    checkVector(vector5, vectorExpected5, normalizeVectorTolerance(2));
    // Small normal norm. Same expected as before.
    Container vector6{{HMS(0.), HMS(3.)*min}, {HMS(-4.)*min, HMS(0.)}};
    const auto n6 = hmeigens::detail::normalizeVectorInPlace(vector6);
    checkRealULPs(n6, HMS(5.)*min, hmeigens::normTolerance(2));
    checkVector(vector6, vectorExpected5, normalizeVectorTolerance(2));
    // Large norm. The expected value here is vectorExpected4.
    // Here order of operations is important, as max needs to be divided first or this will overflow. Norm is 5/16*max.
    Container vector7{{max/HMS(16.)*HMS(3.), HMS(0.)}, {HMS(0.), max/HMS(4.)}};
    const auto n7 = hmeigens::detail::normalizeVectorInPlace(vector7);
    checkRealULPs(n7, max/HMS(16.)*HMS(5.), hmeigens::normTolerance(2));
    checkVector(vector7, vectorExpected4, normalizeVectorTolerance(2));
    // Large difference in scale among the elements. The second element becomes 0. after the scaling.
    Container vector8{{HMS(12.), HMS(0.)}, {denormMin, HMS(0.)}};
    const auto n8 = hmeigens::detail::normalizeVectorInPlace(vector8);
    checkRealULPs(n8, HMS(12.), hmeigens::normTolerance(2));
    checkVector(vector8, {HMS(1.), HMS(0.)}, normalizeVectorTolerance(2));
}

TEST_CASE("Vector normalization test: the value is correct (subnormal norms).", "[algebra_helpers][detail][normalizeVectorInPlace]") {
    // GIVEN a vector with a subnormal norm
    // WHEN  it is normalized by hmeigens::detail::normalizeVectorInPlace
    // THEN  its norm is 1. within tolerance, and the returned norm is correct
    //
    using Container = hmeigens::SquareMatrix::Container;
    // These cases are the reason why this function exists, as previously the norm was computed without scaling, and would produce vectors with the wrong norm.
    const Container vectorExpected{{HMS(.6), HMS(0.)}, {HMS(.8), HMS(0.)}};
    // Generic subnormal value.
    const auto subnorm = std::scalbn(min, -10);
    Container vector1{{HMS(3.)*subnorm, HMS(0.)}, {HMS(4.)*subnorm, HMS(0.)}};
    const auto n1 = hmeigens::detail::normalizeVectorInPlace(vector1);
    checkRealULPs(n1, HMS(5.)*subnorm, hmeigens::normTolerance(2));
    checkVector(vector1, vectorExpected, normalizeVectorTolerance(2));
    // Smallest subnormal.
    Container vector2{{HMS(3.)*denormMin, HMS(0.)}, {HMS(4.)*denormMin, HMS(0.)}};
    const auto n2 = hmeigens::detail::normalizeVectorInPlace(vector2);
    checkRealULPs(n2, HMS(5.)*denormMin, hmeigens::normTolerance(2));
    checkVector(vector2, vectorExpected, normalizeVectorTolerance(2));
}

#undef HMS

