// Source file for all functions in householder.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens::detail):
//     - makeHouseholderInPlace(std::span<Complex>);
//     - applyLeftHouseholderInPlace(SquareMatrix&, std::span<const Complex>, const std::size_t);
//     - applyRightHouseholderInPlace(SquareMatrix&, std::span<const Complex>, const std::size_t).
#include "hmeigens/detail/householder.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/detail/algebra_helpers.hpp"

#include <cmath>      // For std::hypot, std::sqrt
#include <cstddef>    // For std::size_t
#include <complex>    // For std::conj

// The names in the comments (u, phi, ...) match those of the documentation of hmeigens::makeUpperHessenbergInPlace() from eigenvalues_solver.hpp.
// The variable vector is turned from v to v/||v||, to u/||v||, to u/||u||.
hmeigens::Complex hmeigens::detail::makeHouseholderInPlace(std::span<hmeigens::Complex> vector) {
    // Normalizing here prevents the sum below from overflowing, as opposed to normalizing at the end.
    const auto normV = hmeigens::detail::normalizeVectorInPlace(vector);
    // Now vector holds v/||v||.
    // Compute the unit complex number associated with the first element of vector, i.e. -phi.
    // Here phi having opposite phase to vector[0] is extremely important. See section 5.1.3 Computing the Householder Vector of Matrix Computations (Golub & Van Loan, 4th edition, 2013), about the severe cancellation issue.
    const auto minusPhi = hmeigens::detail::complexUnitVector(vector[0]);
    // Finish the computation of u/||v||.
    // This guarantees that vector[0] != (0.; 0.):
    // - if it was zero before, the value of minusPhi is (1.; 0.) (see the function's documentation in algebra_helpers.hpp);
    // - if it was not zero, the two numbers have the same phase by construction, so they cannot cancel out.
    vector[0] += minusPhi;
    // Now vector is not a unit vector, as its norm is sqrt(2*|vector[0]|).
    // Compute the normalization constant, then renormalize the vector.
    // This does not need the safe version, as by now the vector cannot have a subnormal norm.
    const auto normalization =
        HMEIGENS_MAKE_SCALAR(1.)/
        std::sqrt(
            HMEIGENS_MAKE_SCALAR(2.)*
            std::hypot(vector[0].real(), vector[0].imag())
        );
    for (auto& element : vector) {
        element *= normalization;
    }
    // Now vector holds u/||u||.
    // The value to be written in the matrix needs the sign change to be phi*||v||.
    return -minusPhi*normV;
}

void hmeigens::detail::applyLeftHouseholderInPlace(hmeigens::SquareMatrix& matrix, std::span<const hmeigens::Complex> vector, const std::size_t col) {
    for (std::size_t otherCol = col+1; otherCol < matrix.size(); ++otherCol) {
        hmeigens::Complex scalarProduct{};
        // Compute the scalar product of the conjugate of vector and the matrix's column.
        for (std::size_t i = 0; i < vector.size(); ++i) {
            scalarProduct += hmeigens::detail::product(std::conj(vector[i]), matrix(col+1+i, otherCol));
        }
        // Edit the matrix by subtracting twice the scalar product times u.
        scalarProduct *= HMEIGENS_MAKE_SCALAR(2.);
        for (std::size_t i = 0; i < vector.size(); ++i) {
            matrix(col+1+i, otherCol) -= hmeigens::detail::product(scalarProduct, vector[i]);
        }
    }
    return;
}

void hmeigens::detail::applyRightHouseholderInPlace(hmeigens::SquareMatrix& matrix, std::span<const hmeigens::Complex> vector, const std::size_t col) {
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        hmeigens::Complex scalarProduct{};
        // Compute the scalar product of vector and the matrix's row.
        for (std::size_t i = 0; i < vector.size(); ++i) {
            scalarProduct += hmeigens::detail::product(vector[i], matrix(row, col+1+i));
        }
        // Edit the matrix by subtracting twice the scalar product times conj(u).
        scalarProduct *= HMEIGENS_MAKE_SCALAR(2.);
        for (std::size_t i = 0; i < vector.size(); ++i) {
            matrix(row, col+1+i) -= hmeigens::detail::product(scalarProduct, std::conj(vector[i]));
        }
    }
    return;
}
