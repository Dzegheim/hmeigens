// File for functions that perform various parts of the shifted QR iteration with Givens rotations.
// Declarations (hmeigens::detail):
//     - shiftWilkinson(const SquareMatrix&, const std::size_t);
//     - shiftExceptional(const SquareMatrix&, const std::size_t, const std::uint64_t, const std::uint64_t);
//     - applyShiftInPlace(SquareMatrix&, const Complex, const std::size_t);
//     - Givens;
//     - getGivens(const Complex, const Complex);
//     - applyLeftGivensInPlace(SquareMatrix&, const Givens&, const std::size_t);
//     - applyRightGivensInPlace(SquareMatrix&, const Givens&, const std::size_t).
#ifndef HMEIGENS_DETAIL_QRGIVENS_HPP
#define HMEIGENS_DETAIL_QRGIVENS_HPP

#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"

#include <cstddef>        // For std::size_t
#include <cstdint>        // For std::uint64_t
#include <tuple>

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
    
    // This function applies the shift to the diagonal of the matrix by subtracting it in place from positions (0, 0) to (last, last).
    // Note: it must hold that last < matrix.size().
    // Note: matrix must be finite as per hmeigens::isFinite(), and both the real and imaginary parts of shift must be finite as per std::isfinite().
    void applyShiftInPlace(SquareMatrix& matrix, const Complex shift, const std::size_t last);

    // Alias for a tuple that holds (c, s, r) in this order. The first two uniquely characterize the rotation, the third is the element to be written in the matrix.
    using Givens = std::tuple<Scalar, Complex, Complex>;

    // This function computes the values c, s, r and returns a tuple holding them in this order.
    // Here m1 = M(i, i), m2 = M(i+1, i).
    // Note: both the real and imaginary parts of m1 and m2 must be finite as per std::isfinite().
    // Note: if rho = ||(m1; m2)|| overflows the computation breaks. This function assumes that the matrix from which the values m1 and m2 are taken was handled by hmeigens::scaleByLargestInPlace.
    [[nodiscard]] Givens getGivens(const Complex m1, const Complex m2);

    // This function applies a Givens rotation matrix constructed from givens to matrix in place from the left, i.e. it computes the relevant portion of G^{dagger}*M and changes all elements in rows index and index+1 from column index to matrix.size()-1 (inclusive).
    // Here index must be the same i used to compute the values c, s, r from hmeigens::detail::getGivens.
    // Note: matrix(index, index) and matrix(index+1, index) are manually written as r and 0. respectively, and not computed.
    // Note: all elements left of column index in the affected rows are assumed to be 0. already.
    // Note: it must hold that index+1 < matrix.size().
    // Note: matrix must be finite as per hmeigens::isFinite().
    void applyLeftGivensInPlace(SquareMatrix& matrix, const Givens& givens, const std::size_t index);

    // This function applies a Givens rotation matrix constructed from givens to matrix in place from the right, i.e. it computes the relevant portion of M*G and changes all elements in columns index and index+1 from row 0 to index+1 (inclusive).
    // Here index must be the same i used to compute the values c, s, r from hmeigens::detail::getGivens.
    // Note: all elements under row index+1 in the affected columns are assumed to be 0. already.
    // Note: it must hold that index+1 < matrix.size().
    // Note: matrix must be finite as per hmeigens::isFinite().
    void applyRightGivensInPlace(SquareMatrix& matrix, const Givens& givens, const std::size_t index);
}

#endif
