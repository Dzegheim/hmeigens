// Source file for all functions in eigenvalues_solver.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens):
//     - scaleInPlace(SquareMatrix&, const int);
//     - scaleByLargestInPlace(SquareMatrix&);
//     - makeUpperHessenbergInPlace(SquareMatrix&);
//     - makeUpperHessenberg(SquareMatrix);
//     - makeUpperTriangularInPlace(SquareMatrix&, const Scalar, const std::uint64_t, const std::uint64_t);
//     - makeUpperTriangular(SquareMatrix, const Scalar, const std::uint64_t, const std::uint64_t).
#include "hmeigens/eigenvalues_solver.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/detail/algebra_helpers.hpp"
#include "hmeigens/detail/householder.hpp"
#include "hmeigens/detail/qrgivens.hpp"

#include <algorithm>      // For std::ranges::all_of, std::max
#include <span>
#include <cstddef>        // For std::size_t
#include <cstdint>        // For std::uint64_t
#include <cmath>          // For std::abs, std::ilogb, std::hypot
#include <stdexcept>      // For std::invalid_argument, std::runtime_error
#include <format>

hmeigens::SquareMatrix& hmeigens::scaleInPlace(hmeigens::SquareMatrix& matrix, const int exponent) {
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        for (std::size_t col = 0; col < matrix.size(); ++col) {
            const auto z = matrix(row, col);
            matrix(row, col) = hmeigens::detail::scaleComplex(z, exponent);
        }
    }
    return matrix;
}

int hmeigens::scaleByLargestInPlace(hmeigens::SquareMatrix& matrix) {
    hmeigens::Scalar largest{};
    // The check is component by component as hmeigens::isFinite only guarantees the components are finite, but their modulus could still overflow.
    // Unfortunately cannot use the same trick as hmeigens::detail::normalizeVectorInPlace to get the maximum as there is no view over the matrix.
    // If one is added at a later time, it could be done.
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        for (std::size_t col = 0; col < matrix.size(); ++col) {
            const auto z = matrix(row, col);
            largest = std::max({
                largest,
                std::abs(z.real()),
                std::abs(z.imag())
            });
        }
    }
    if (largest == hmeigens::Scalar{}) {
        // Here checking for exactly 0. is warranted, as std::ilogb is problematic for this value only, and if largest is 0. then matrix is the null matrix.
        return 0;
    }
    const int m = std::ilogb(largest);
    hmeigens::scaleInPlace(matrix, -m);
    return m;
}

hmeigens::SquareMatrix& hmeigens::makeUpperHessenbergInPlace(hmeigens::SquareMatrix& matrix) {
    const std::size_t size = matrix.size();
    // Here size-1 is the largest size the vector needs. Allocated once.
    hmeigens::SquareMatrix::Container storage(size-1);
    // Writing col < size-2 would wrap if size is 1.
    for (std::size_t col = 0; col+2 < size; ++col) {
        // Reflection involves size-col-1 elements.
        const std::size_t amount = size-col-1;
        // Get a view over storage, to avoid allocating memory multiple times.
        std::span vector = std::span{storage}.first(amount);
        // Store the first element outside of the loop, as the other elements will be rewritten as 0., so this will either be:
        // - kept as is, if the rest of the column is 0., as it is the correct value;
        // - rewritten later by hmeigens::detail::makeHouseholderInPlace.
        vector[0] = matrix(col+1, col);
        for (std::size_t i = 1; i < amount; ++i) {
            vector[i] = matrix(col+1+i, col);
            // All the elements besides the first will become 0. anyway, so this saves a step later.
            // If the column is already 0., this is harmless.
            matrix(col+1+i, col) = HMEIGENS_MAKE_SCALAR(0.);
        }
        // If all the elements of the column except the first are already 0., no operation needs to be performed, as the column is already ok.
        if (std::ranges::all_of(
                vector.subspan(1),
                [](const hmeigens::Complex& z) {
                    // Here checking for exactly 0. is warranted.
                    // The values in the matrix have already been changed to 0., so skipping small numbers here would lose them.
                    // Even a small number still requires being processed, as this will affect vector[0] and matrix.
                    return z == hmeigens::Complex{};
                }
            )
        ) {
            continue;
        }
        // Overwrite the subdiagonal element with the appropriate value.
        // The function also modifies vector, changing it into u/||u||.
        // This simplifies the computations for the application of the reflectors, and prevents overflows or underflows due to ||u||^2.
        matrix(col+1, col) = hmeigens::detail::makeHouseholderInPlace(vector);
        // The matrix is edited in place by the applications.
        hmeigens::detail::applyLeftHouseholderInPlace(matrix, vector, col);
        hmeigens::detail::applyRightHouseholderInPlace(matrix, vector, col);
    }
    return matrix;
}

hmeigens::SquareMatrix hmeigens::makeUpperHessenberg(hmeigens::SquareMatrix matrix) {
    // These lines are split to allow for the parameter to be returned by name, so the compiler can move it rather than copying it again.
    hmeigens::makeUpperHessenbergInPlace(matrix);
    return matrix;
}

// Defaults: stallLimit = 10, attemptsLimit = 5.
hmeigens::SquareMatrix& hmeigens::makeUpperTriangularInPlace(hmeigens::SquareMatrix& matrix, const hmeigens::Scalar tolerance, const std::uint64_t stallLimit, const std::uint64_t attemptsLimit) {
    if (stallLimit == 0) {
        throw std::invalid_argument{"The variable stallLimit cannot be 0."};
    }
    hmeigens::detail::Givens givensIMinusOne;
    hmeigens::detail::Givens givensI;
    // Here last is the index of the last row/column on which operations are being performed. It decreases as more and more of the matrix is triangularized.
    for (std::size_t last = matrix.size()-1; last > 0; --last) {
        bool done = false;
        hmeigens::Complex shift = hmeigens::detail::shiftWilkinson(matrix, last);
        std::uint64_t attempt = 0;
        // The case stall == 0 is the exceptional step, so it's not needed the first time.
        std::uint64_t stall = 1;
        // Both loops below have this structure to avoid wasting work computing shifts when not needed and to reduce the number of branches.
        // This loop breaks either when a deflation happens or when attempt reaches attemptsLimit.
        while (true) {
            // This loop breaks either when a deflation happens or when stall reaches stallLimit.
            while (true) {
                // Note: the order of application of the Givens rotations is important, as the computations are performed assuming zeroes in positions in which they are set by previous applications or deflations.
                hmeigens::detail::applyShiftInPlace(matrix, shift, last);
                givensIMinusOne = hmeigens::detail::getGivens(matrix(0, 0), matrix(1, 0));
                hmeigens::detail::applyLeftGivensInPlace(matrix, givensIMinusOne, 0);
                for (std::size_t i = 1; i < last; ++i) {
                    givensI = hmeigens::detail::getGivens(matrix(i, i), matrix(i+1, i));
                    hmeigens::detail::applyLeftGivensInPlace(matrix, givensI, i);
                    hmeigens::detail::applyRightGivensInPlace(matrix, givensIMinusOne, i-1);
                    givensIMinusOne = givensI;
                }
                hmeigens::detail::applyRightGivensInPlace(matrix, givensIMinusOne, last-1);
                hmeigens::detail::applyShiftInPlace(matrix, -shift, last);
                const auto subdiagonal = matrix(last, last-1);
                done = std::hypot(subdiagonal.real(), subdiagonal.imag()) <= tolerance;
                if (done or stall == stallLimit) {
                    break;
                }
                ++stall;
                shift = hmeigens::detail::shiftWilkinson(matrix, last);
            }
            if (done or attempt == attemptsLimit) {
                break;
            }
            ++attempt;
            stall = 0;
            shift = hmeigens::detail::shiftExceptional(matrix, last, attempt, attemptsLimit);
        }
        if (not done) {
            throw std::runtime_error{
                std::format(
                    "Could not transform the matrix into upper triangular form.\n---> Number of eigenvalues found: {0}.\n---> Number of exceptional shifts executed: {1}.\n---> The matrix was left in the partially solved state. Similarity was preserved.",
                    matrix.size()-last-1,
                    attemptsLimit
                )
            };
        }
        matrix(last, last-1) = hmeigens::Complex{};
    }
    return matrix;
}

// Defaults: stallLimit = 10, attemptsLimit = 5.
hmeigens::SquareMatrix hmeigens::makeUpperTriangular(hmeigens::SquareMatrix matrix, const hmeigens::Scalar tolerance, const std::uint64_t stallLimit, const std::uint64_t attemptsLimit) {
    // These lines are split to allow for the parameter to be returned by name, so the compiler can move it rather than copying it again.
    hmeigens::makeUpperTriangularInPlace(matrix, tolerance, stallLimit, attemptsLimit);
    return matrix;
}
