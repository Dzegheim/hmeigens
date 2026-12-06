// Source file for all functions in qrgivens.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens::detail):
//     - shiftWilkinson(const SquareMatrix&, const std::size_t);
//     - shiftExceptional(const SquareMatrix&, const std::size_t, const std::uint64_t, const std::uint64_t);
//     - applyShiftInPlace(SquareMatrix&, const Complex, const std::size_t);
//     - getGivens(const Complex, const Complex);
//     - applyLeftGivensInPlace(SquareMatrix&, const Givens&, const std::size_t);
//     - applyRightGivensInPlace(SquareMatrix&, const Givens&, const std::size_t).
#include "hmeigens/detail/qrgivens.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/scalar.hpp"
#include "hmeigens/detail/algebra_helpers.hpp"

#include <cstddef>        // For std::size_t
#include <cstdint>        // For std::uint64_t
#include <complex>        // For std::conj, std::sqrt
#include <cmath>          // For std::hypot
#include <array>
#include <tuple>          // For std::get

// The names of the values cited in the comments and the formulas that are referenced are those used in the documentation of hmeigens::makeUpperTriangularInPlace in eigenvalues_solver.hpp.

// This function basically has to solve a quadratic equation.
// To avoid severe cancellation the trick is not to apply the base formula z_1,2=(-b+/-sqrt(b^2-4ac))/(2a), but a version of it that avoids subtracting similar quantities.
// An example is in Numerical Recipes in C (Press & Teukolsky & Vetterling & Flannery, 2nd edition, 2002) section 5.6.
// Here the equation is solved not in terms of the eigenvalues but in terms of their distance from the element matrix(last, last) in the complex plane.
// Let the elements of the matrix be
// m_1 = matrix(last-1, last-1),
// m_2 = matrix(last-1, last),
// m_3 = matrix(last, last-1),
// m = matrix(last, last).
// The equation is z^2-2bz-c=0 where:
// - z = eigenvalue-m;
// - b = (m_1-m)/2;
// - c = m_2*m_3.
// The value of q is computed as b+s*delta, where delta is sqrt(b^2+c), and s is 1 if Re(conj(b)*delta) >= 0 and -1 otherwise, so the two quantities add together and the severe cancellation is avoided.
// Following this q is the "larger" root of the equation, i.e. the distance of the furthest eigenvalue, so the returned value is either m itself if q = 0 (the distance of m from the eigenvalue is 0, so it is the eigenvalue) or m-c/q which is the closest eigenvalue as -c/q is the "smaller" root of the equation.
hmeigens::Complex hmeigens::detail::shiftWilkinson(const hmeigens::SquareMatrix& matrix, const std::size_t last) {
    using hmeigens::detail::product;
    const auto m = matrix(last, last);
    const auto b = (matrix(last-1, last-1)-m)/HMEIGENS_MAKE_SCALAR(2.);
    const auto c = product(
        matrix(last-1, last),
        matrix(last, last-1)
    );
    const auto delta = std::sqrt(product(b,b)+c);
    const auto q = b + (product(std::conj(b), delta).real() < hmeigens::Scalar{} ? -delta : delta);
    // Here checking for exactly 0. is warranted as it is the only case that breaks the division.
    return q == hmeigens::Complex{} ? m : m-c/q;
}

hmeigens::Complex hmeigens::detail::shiftExceptional(const hmeigens::SquareMatrix& matrix, const std::size_t last, const std::uint64_t attempt, const std::uint64_t attemptsLimit) {
    const auto chi = static_cast<hmeigens::Scalar>(attempt);
    // In the formula this is chi/(attemptsLimit+1).
    // The addition is performed in floating point so attemptsLimit cannot wrap.
    const auto a = chi/(static_cast<hmeigens::Scalar>(attemptsLimit)+HMEIGENS_MAKE_SCALAR(1.));
    // Here last is at most size()-1, so last+1 can never wrap as size() is valid.
    return // For each element of the formula:
        matrix.norm(last+1)/               // ||M||;
        (
            static_cast<hmeigens::Scalar>(
                last+1                     // n.
            )+
            chi
        )*
        hmeigens::Complex{
            HMEIGENS_MAKE_SCALAR(1.)-a,
            a
        };
}

void hmeigens::detail::applyShiftInPlace(hmeigens::SquareMatrix& matrix, const hmeigens::Complex shift, const std::size_t last) {
    for (std::size_t i = 0; i <= last; ++i) {
        matrix(i, i) -= shift;
    }
    return;
}

hmeigens::detail::Givens hmeigens::detail::getGivens(const hmeigens::Complex m1, const hmeigens::Complex m2) {
    std::array<hmeigens::Complex, 2> v{m1, m2};
    const auto rho = hmeigens::detail::normalizeVectorInPlace(v);
    // It's important to use m1, as v[0] could underflow to 0. during normalization.
    const auto phi = hmeigens::detail::complexUnitVector(m1);
    // Here checking for exactly 0. is warranted as it is the only case that breaks the formula.
    // If rho is 0. the rotation is the identity.
    return
        rho == hmeigens::Scalar{} ?
        hmeigens::detail::Givens{
            HMEIGENS_MAKE_SCALAR(1.),
            hmeigens::Complex{HMEIGENS_MAKE_SCALAR(0.)},
            hmeigens::Complex{HMEIGENS_MAKE_SCALAR(0.)}
        } : // For each element of the formula:
        hmeigens::detail::Givens{
            std::hypot(v[0].real(), v[0].imag()), // c;
            hmeigens::detail::product(
                -phi,
                std::conj(v[1])
            ),                                    // s;
            phi*rho                               // r.
        };
}

void hmeigens::detail::applyLeftGivensInPlace(hmeigens::SquareMatrix& matrix, const hmeigens::detail::Givens& givens, const std::size_t index) {
    using hmeigens::detail::product;
    const auto& [c, s, r] = givens;
    // Computing this value again would lose precision.
    matrix(index, index) = r;
    // Exact assignment by construction.
    matrix(index+1, index) = hmeigens::Complex{HMEIGENS_MAKE_SCALAR(0.)};
    // All elements to the left of column index in rows index and index+1 are assumed to be 0. already.
    for (std::size_t col = index+1; col < matrix.size(); ++col) {
        const auto m1 = matrix(index, col);
        const auto m2 = matrix(index+1, col);
        matrix(index, col) = c*m1-product(s, m2);
        matrix(index+1, col) = product(std::conj(s), m1)+c*m2;
    }
    return;
}

void hmeigens::detail::applyRightGivensInPlace(hmeigens::SquareMatrix& matrix, const hmeigens::detail::Givens& givens, const std::size_t index) {
    using hmeigens::detail::product;
    // Unlike the left application, here the third element of the tuple is not needed.
    const auto& c = std::get<0>(givens);
    const auto& s = std::get<1>(givens);
    // All elements under row index+1 in columns index and index+1 are assumed to be 0. already.
    for (std::size_t row = 0; row <= index+1; ++row) {
        const auto m1 = matrix(row, index);
        const auto m2 = matrix(row, index+1);
        matrix(row, index) = c*m1-product(std::conj(s), m2);
        matrix(row, index+1) = product(s, m1)+c*m2;
    }
    return;
}
