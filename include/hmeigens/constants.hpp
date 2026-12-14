/// @file
/// @brief Constants used throughout the project.
// Declarations:
// - HMEIGENS_TOLERANCE_K.
// Declarations (hmeigens):
//     - epsilon;
//     - maxSquarableSize;
//     - toleranceK.
#ifndef HMEIGENS_CONSTANTS_HPP
#define HMEIGENS_CONSTANTS_HPP

#include "hmeigens/scalar.hpp"

#include <limits>   // For std::numeric_limits
#include <cstddef>  // For std::size_t

/// @brief Multiplicative constant for the function `hmeigens::getTolerance`.
///
/// This value is a multiplicative constant used to adjust the tolerance of deflation checks performed by `hmeigens::makeUpperTriangularInPlace` and of the checks enforced in the file `predicates.hpp`.
/// The current value of `0.01` was measured with `benchmarks/tolerance_k_bench.cpp`.
/// The benchmarks showed that reducing this value has basically no effect on the precision of the eigenvalues in the `double` build, and just makes it a bit slower, with no significant improvement.
/// This value is however very important in the `float` build. The current value of `0.01` is the largest at which the tested sizes (up to `200`) have errors compared to the norm of the matrix that remain almost constant as the value is reduced further. The tolerance grows with the size (squared), so this value most likely needs to be reduced for larger matrices. The tolerance can be modified at runtime with the parameter `toleranceFactor` (see `hmeigens::findEigenvaluesInPlace`).
/// See `hmeigens::getTolerance` for an extensive discussion on the shape of the tolerance.
/// @sa hmeigens::toleranceK
/// @sa hmeigens::getTolerance(const hmeigens::SquareMatrix &)
/// @sa hmeigens::makeUpperTriangularInPlace
/// @sa hmeigens::findEigenvaluesInPlace
#define HMEIGENS_TOLERANCE_K 0.01

namespace hmeigens {

    /// @brief The difference between `1.` and the next `hmeigens::Scalar`.
    ///
    /// [Values](https://en.cppreference.com/cpp/types/climits):
    /// - `1.19209e-07` for `float`;
    /// - `2.22045e-16` for `double`.
    inline constexpr Scalar epsilon = std::numeric_limits<Scalar>::epsilon();

    /// @brief The maximum squarable value within `std::size_t`.
    ///
    /// Let \f(b\f) be the number of bits of `std::size_t`, then the expression \f(2^{b/2}-1\f) is the largest (unsigned) integer that can be squared without overflowing.
    inline constexpr std::size_t maxSquarableSize = (std::size_t{1} << (std::numeric_limits<std::size_t>::digits/2))-1;
    // These two assertions verify that the operation above behaved properly.
    static_assert(maxSquarableSize <= std::numeric_limits<std::size_t>::max()/maxSquarableSize, "The variable hmeigens::maxSquarableSize cannot overflow when squared.");
    static_assert(maxSquarableSize+1 > std::numeric_limits<std::size_t>::max()/(maxSquarableSize+1), "The variable hmeigens::maxSquarableSize must be the largest possible value that does not overflow when squared.");

    /// @brief The variable `HMEIGENS_TOLERANCE_K` converted to `hmeigens::Scalar`.
    /// @sa HMEIGENS_TOLERANCE_K
    inline constexpr Scalar toleranceK = static_cast<Scalar>(HMEIGENS_TOLERANCE_K);
}

#endif
