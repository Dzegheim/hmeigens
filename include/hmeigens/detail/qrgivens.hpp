// File for functions that perform various parts of the shifted QR iteration with Givens rotations.
// Declarations (hmeigens::detail):
//     - shiftWilkinson(const SquareMatrix&, const std::size_t);
//     - shiftExceptional(const SquareMatrix&, const std::size_t, const std::uint64_t, const std::uint64_t).
#ifndef HMEIGENS_DETAIL_QRGIVENS_HPP
#define HMEIGENS_DETAIL_QRGIVENS_HPP

#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"

#include <cstddef>        // For std::size_t
#include <cstdint>        // For std::uint64_t

/* ----------------------------- */
/* --------- IMPORTANT --------- */
/* ----------------------------- */
//
// The names of the values cited in the comments and the formulas that are referenced are those used in the documentation of hmeigens::makeUpperTriangularInPlace in eigenvalues_solver.hpp.
// Note: in the algebra notation indices start at 1, in the code at 0.

namespace hmeigens::detail {

    // This function computes the Wilkinson shift for a matrix taking the 2x2 block (last-1, last-1), (last-1, last), (last, last-1), (last, last).
    // Note: it must hold that 1 <= last < matrix.size().
    // Note: matrix must be finite as per hmeigens::isFinite().
    // Note: large matrix entries, i.e. about the square root of the largest hmeigens::Scalar in modulus or larger, may break the computation. This function assumes that matrix was handled by hmeigens::scaleByLargestInPlace.
    [[nodiscard]] Complex shiftWilkinson(const SquareMatrix& matrix, const std::size_t last);

    // This function computes the exceptional shift for the matrix. Here attempt is chi from the formula.
    // Note: it must hold that last < matrix.size().
    // Note: it must hold that 1 <= attempt <= attemptsLimit.
    // Note: matrix must be finite as per hmeigens::isFinite().
    [[nodiscard]] Complex shiftExceptional(const SquareMatrix& matrix, const std::size_t last, const std::uint64_t attempt, const std::uint64_t attemptsLimit);

}

#endif
