/// @file
/// @brief A class for square matrices with complex elements.
// Declarations (hmeigens):
//     - <typename> CanBeSize.
// Class (hmeigens::SquareMatrix):
//     - Container;
//     - size_;
//     - body_;
//     - <CanBeSize> SquareMatrix(Size);
//     - SquareMatrix(Container&&);
//     - <typename> SquareMatrix(Rejected);
//     - size() const;
//     - <CanBeSize, CanBeSize> operator()(Row, Col) const;
//     - <CanBeSize, CanBeSize> operator()(Row, Col);
//     - <CanBeSize, CanBeSize> at(Row, Col) const;
//     - <CanBeSize, CanBeSize> at(Row, Col);
//     - static <CanBeSize> identity(Size);
//     - norm() const;
//     - norm(const std::size_t) const;
//     - adjointInPlace();
//     - adjoint() const;
//     - trace() const;
//     - diagonal() const;
//     - largestComponent() const;
//     - getIndex(std::size_t, std::size_t) const;
//     - <CanBeSize, CanBeSize> checkIndex(Row, Col) const.
// Declarations (hmeigens):
//     - maxMatrixSize;
//     - operator*(const SquareMatrix&, const SquareMatrix&).
// Definitions (hmeigens::SquareMatrix):
//     - getIndex(std::size_t, std::size_t) const;
//     - size() const;
//     - <CanBeSize> SquareMatrix(Size);
//     - <CanBeSize, CanBeSize> operator()(Row, Col) const;
//     - <CanBeSize, CanBeSize> operator()(Row, Col);
//     - <CanBeSize, CanBeSize> at(Row, Col) const;
//     - <CanBeSize, CanBeSize> at(Row, Col);
//     - <CanBeSize, CanBeSize> checkIndex(Row, Col) const;
//     - static <CanBeSize> identity(Size).
#ifndef HMEIGENS_SQUARE_MATRIX_HPP
#define HMEIGENS_SQUARE_MATRIX_HPP

#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/detail/isqrt.hpp"
#include "hmeigens/detail/square_matrix_helpers.hpp"

#include <vector>
#include <cstddef>      // For std::size_t
#include <type_traits>  // For std::is_arithmetic_v
#include <algorithm>    // For std::min
#include <utility>      // For std::cmp_less, std::cmp_greater_equal
#include <stdexcept>    // For std::out_of_range
#include <format>

namespace hmeigens {

    /// @brief A `concept` holding a list of types that are allowed to become a size.
    ///
    /// This is to avoid something like a `bool` or a `wchar_t` being interpreted as a size. If that is meant to be one, it must be explicitly converted, because hmeigens::SquareMatrix('w') is not meaningful.
    /// The types allowed to be sizes are:
    /// - `short int`;
    /// - `int`;
    /// - `long int`;
    /// - `long long int`;
    /// - `unsigned short int`;
    /// - `unsigned int`;
    /// - `unsigned long int`;
    /// - `unsigned long long int`.
    /// @note All the types defined in `<cstddef>`, `<cstdint>`, etc... work, as long as the compiler used maps them to any of the types above.
    template<typename Candidate>
    // A Candidate is checked against the allowlist by hmeigens::detail::IsItAllowed.
    concept CanBeSize = detail::IsItAllowed<
        Candidate,
        // Allowed types.
        short int,
        int,
        long int,
        long long int,
        unsigned short int,
        unsigned int,
        unsigned long int,
        unsigned long long int
        >;

    /// @brief Square matrix with complex elements.
    ///
    /// The size is fixed at construction and cannot be changed.
    /// The elements are stored in row-major order, so `hmeigens::SquareMatrix::Container` `{1., 2., 3., 4., 5., 6., 7., 8., 9.}` represents the matrix
    /// \f[
    /// \begin{pmatrix}
    ///    1 & 2 & 3
    /// \\ 4 & 5 & 6 
    /// \\ 7 & 8 & 9
    /// \end{pmatrix}
    /// \f]
    /// with a size of `3`.
    /// @note The size of a matrix is a **positive** number. A size `0` matrix **cannot** be constructed.
    class SquareMatrix {
        public:
        /// @brief Alias for the data container used to represent the matrix's elements.
        ///
        /// At the moment, it is `std::vector<hmeigens::Complex>`.
        using Container = std::vector<Complex>;

        private:
        // Size of the matrix.
        // A square matrix is a size_ * size_ table of numbers.
        std::size_t size_;
        // The content of the matrix, stored row-major.
        // IMPORTANT: This MUST live after size_ or:
        // - the constructor could try to allocate an invalid size;
        // - the constructor could try to read the size of a container after it has already been moved into body_.
        Container body_;

        public:
        /// @brief Constructor for a zero-filled `size * size` matrix.
        ///
        /// The size of the matrix is validated at creation, and cannot be altered afterwards. A matrix cannot have a size:
        /// - `<=0` (meaningless);
        /// - so large that `size * size` cannot be represented;
        /// - so large that it cannot be stored on the machine.
        ///
        /// Example:
        /// ```cpp
        /// #include "hmeigens/square_matrix.hpp"
        ///
        /// using hmeigens::SquareMatrix;
        ///
        /// int main() {
        ///     // A 1x1 zero-filled matrix.
        ///     // Note that this is different from SquareMatrix A{{1}}, as that is a 1x1 matrix with (1.; 0.) as its only element.
        ///     SquareMatrix A{1};
        ///     // A 3x3 zero-filled matrix.
        ///     SquareMatrix B{3};
        /// }
        /// ```
        /// @tparam Size Any type satisfying `CanBeSize`.
        /// @param size The size for the matrix.
        /// @throws std::invalid_argument if `size` is `<=0`.
        /// @throws std::length_error if `size > hmeigens::maxMatrixSize`.
        /// @throws std::bad_alloc if the memory could not be allocated on the machine.
        /// @sa SquareMatrix(Container&&)
        template<CanBeSize Size>
        explicit SquareMatrix(Size size);

        /// @brief Constructor for a matrix with an already known `body`.
        ///
        /// The size of the matrix is validated at creation, and cannot be altered afterwards. A matrix cannot be built from a `body` that:
        /// - is empty, as it would have `.size()` `0` (meaningless);
        /// - has a number of elements that is not a perfect square, as it cannot be interpreted as a square matrix.
        ///
        /// Example:
        /// ```cpp
        /// #include "hmeigens/square_matrix.hpp"
        /// #include "hmeigens/scalar.hpp"
        ///
        /// #define HMS HMEIGENS_MAKE_SCALAR
        ///
        /// using hmeigens::SquareMatrix;
        ///
        /// int main() {
        ///     // A 1x1 matrix with (4.2; 6.7) as its only element.
        ///     SquareMatrix A{{{HMS(4.2), HMS(6.7)}}};
        ///     // A 1x1 matrix with (1.; 0.) as its only element.
        ///     // Note that this is different from SquareMatrix B{1}, as that is a 1x1 zero-filled matrix.
        ///     SquareMatrix B{{1.}};
        ///     // A 3x3 matrix whose members are, in order, the pairs (1.; 1.) to (9.; 9.).
        ///     SquareMatrix C {
        ///         {{HMS(1.), HMS(1.)}, {HMS(2.), HMS(2.)}, {HMS(3.), HMS(3.)},
        ///          {HMS(4.), HMS(4.)}, {HMS(5.), HMS(5.)}, {HMS(6.), HMS(6.)},
        ///          {HMS(7.), HMS(7.)}, {HMS(8.), HMS(8.)}, {HMS(9.), HMS(9.)}}
        ///     };
        /// }
        /// ```
        /// @param body The elements of the matrix, row-major. The parameter must be able to represent a square matrix, i.e. the number of its elements must be a perfect square. The square root of the number of elements will be the `size` of the matrix.
        /// @throws std::invalid_argument if `body` is empty or not a perfect square.
        /// @note The parameter `body` is moved into the matrix. It must be an rvalue, and it will not be valid after the operation.
        /// @sa SquareMatrix(Size)
        explicit SquareMatrix(Container&& body);

        /// @brief Family of deleted constructors.
        ///
        /// Any type that satisfies `std::is_arithmetic_v`, i.e. integers and floating-points, but is not a type belonging to `hmeigens::CanBeSize`, is not valid as a size.
        /// @sa SquareMatrix(Size)
        template<typename Rejected>
        requires(
            std::is_arithmetic_v<Rejected> and not CanBeSize<Rejected>
        )
        explicit SquareMatrix(Rejected) = delete;

        /// @brief A getter for the size of the matrix.
        ///
        /// The size is the number of rows/columns of the matrix.
        /// @return The size of the matrix.
        [[nodiscard]] std::size_t size() const;

        /// @brief Read access operator for the element in position (`row`, `col`), `0`-indexed.
        ///
        /// @tparam Row Any type satisfying `CanBeSize`.
        /// @tparam Col Any type satisfying `CanBeSize`.
        /// @param row The row of the element to access.
        /// @param col The column of the element to access.
        /// @return A read-only reference to the element in position (`row`, `col`).
        /// @warning The returned reference is only valid as long as the matrix also is.
        /// @pre `0 <= row < size()` and `0 <= col < size()`.
        /// @warning This operator does not perform out-of-bound checks in release mode. For a range safe version, see `hmeigens::SquareMatrix::at()`.
        /// In debug mode (i.e. if `NDEBUG` is not defined) the operator behaves and throws exactly like `hmeigens::SquareMatrix::at()`.
        /// @sa operator()(Row, Col)
        /// @sa at(Row, Col) const
        /// @sa at(Row, Col)
        template<CanBeSize Row, CanBeSize Col>
        [[nodiscard]] const Complex& operator()(Row row, Col col) const;

        /// @brief Write access operator for the element in position (`row`, `col`), `0`-indexed.
        ///
        /// @tparam Row Any type satisfying `CanBeSize`.
        /// @tparam Col Any type satisfying `CanBeSize`.
        /// @param row The row of the element to access.
        /// @param col The column of the element to access.
        /// @return A reference to the element in position (`row`, `col`).
        /// @warning The returned reference is only valid as long as the matrix also is.
        /// @pre `0 <= row < size()` and `0 <= col < size()`.
        /// @warning This operator does not perform out-of-bound checks in release mode. For a range safe version, see `hmeigens::SquareMatrix::at()`.
        /// In debug mode (i.e. if `NDEBUG` is not defined) the operator behaves and throws exactly like `hmeigens::SquareMatrix::at()`.
        /// @sa operator()(Row, Col) const
        /// @sa at(Row, Col) const
        /// @sa at(Row, Col)
        template<CanBeSize Row, CanBeSize Col>
        [[nodiscard]] Complex& operator()(Row row, Col col);

        /// @brief Out-of-bound safe read access for the element in position (`row`, `col`), `0`-indexed.
        ///
        /// @tparam Row Any type satisfying `CanBeSize`.
        /// @tparam Col Any type satisfying `CanBeSize`.
        /// @param row The row of the element to access.
        /// @param col The column of the element to access.
        /// @return A read-only reference to the element in position (`row`, `col`).
        /// @warning The returned reference is only valid as long as the matrix also is.
        /// @throws std::out_of_range if `row < 0`, `col < 0`, `row >= size()` or `col >= size()`.
        /// @sa operator()(Row, Col) const
        /// @sa operator()(Row, Col)
        /// @sa at(Row, Col)
        template<CanBeSize Row, CanBeSize Col>
        [[nodiscard]] const Complex& at(Row row, Col col) const;

        /// @brief Out-of-bound safe write access for the element in position (`row`, `col`), `0`-indexed.
        ///
        /// @tparam Row Any type satisfying `CanBeSize`.
        /// @tparam Col Any type satisfying `CanBeSize`.
        /// @param row The row of the element to access.
        /// @param col The column of the element to access.
        /// @return A reference to the element in position (`row`, `col`).
        /// @warning The returned reference is only valid as long as the matrix also is.
        /// @throws std::out_of_range if `row < 0`, `col < 0`, `row >= size()` or `col >= size()`.
        /// @sa operator()(Row, Col) const
        /// @sa operator()(Row, Col)
        /// @sa at(Row, Col) const
        template<CanBeSize Row, CanBeSize Col>
        [[nodiscard]] Complex& at(Row row, Col col);

        /// @brief Static member function that constructs an identity matrix of the given `size`.
        ///
        /// @tparam Size Any type satisfying `CanBeSize`.
        /// @param size The size of the requested identity matrix.
        /// @return An `hmeigens::SquareMatrix` object of the requested `size` whose body is the corresponding identity matrix.
        /// @throws std::invalid_argument if `size` is `<=0`.
        /// @throws std::length_error if `size > hmeigens::maxMatrixSize`.
        /// @throws std::bad_alloc if the memory could not be allocated on the machine.
        /// @sa SquareMatrix(Size)
        template<CanBeSize Size>
        [[nodiscard]] static SquareMatrix identity(Size size);

        /// @brief Frobenius norm of the matrix.
        ///
        /// The Frobenius norm of a size \f(n\f) square matrix \f(\mathbf{M}\f) with elements \f(m_{ij}\f) is defined as
        /// \f[
        /// \left\|\mathbf{M}\right\|_F=\sqrt{\sum_{i=1}^{n}\sum_{j=1}^{n}\left|m_{ij}\right|^2}\ ,
        /// \f]
        /// where \f(\left|m_{ij}\right|^2\f) is the squared modulus of the element.
        /// The Frobenius norm is used in this project because it is invariant under unitary operations.
        /// @return The Frobenius norm of the matrix as an `hmeigens::Scalar`.
        /// @pre All elements of the matrix must be finite.
        /// @sa norm(std::size_t)
        [[nodiscard]] Scalar norm() const;

        /// @brief Frobenius norm of the first `amount` rows and columns of the matrix.
        ///
        /// The result is identical to calling `hmeigens::SquareMatrix::norm()` on an `amount`-sized matrix constructed by taking the first `amount` elements from the first `amount` rows of the matrix.
        /// @param amount The size of the sub-block to compute the norm of.
        /// @return The Frobenius norm of the \f([0, \text{amount})\times[0, \text{amount})\f) sub-block of the matrix.
        /// @pre All elements of the matrix must be finite.
        /// @pre `amount <= size()`.
        /// @sa norm()
        [[nodiscard]] Scalar norm(const std::size_t amount) const;

        /// @brief Transforms a matrix into its adjoint.
        ///
        /// The given matrix is turned into its adjoint (i.e. the transpose complex-conjugate).
        /// @return A reference to the given `hmeigens::SquareMatrix`, modified to be the adjoint.
        SquareMatrix& adjointInPlace();

        /// @brief Adjoint of the matrix.
        ///
        /// Computes the adjoint (i.e. the transpose complex-conjugate) of the given matrix.
        /// @return An `hmeigens::SquareMatrix` that is the adjoint of the given matrix.
        /// @throws std::bad_alloc if the memory could not be allocated on the machine.
        [[nodiscard]] SquareMatrix adjoint() const;

        /// @brief Trace of the matrix.
        ///
        /// For a matrix \f(\mathbf{M}\f) of size \f(n\f) with elements \f(m_{ij}\f) the trace is
        /// \f[
        /// \text{Tr}\left(\mathbf{M}\right)=\sum_{i=1}^{n}m_{ii}\ ,
        /// \f]
        /// i.e. the sum of the diagonal elements.
        /// @return The trace of the matrix.
        /// @pre All elements of the matrix must be finite.
        [[nodiscard]] Complex trace() const;

        /// @brief Diagonal of the matrix.
        /// @return An `hmeigens::SquareMatrix::Container` holding the diagonal elements of the matrix, from top left to bottom right.
        /// @throws std::bad_alloc if the memory could not be allocated on the machine.
        [[nodiscard]] Container diagonal() const;

        /// @brief Finds the real or imaginary component with the largest absolute value among the elements of the matrix.
        /// @return The largest absolute value among the real or imaginary components of the elements of the matrix.
        /// @pre All elements of the matrix must be finite.
        [[nodiscard]] Scalar largestComponent() const;

        private:
        // Member function for computing the index of an element given the row and col (column).
        // All in a single place, so it doesn't need to be repeated every time an index is needed.
        // The values passed to it must be valid. Giving out of range values is undefined behaviour.
        [[nodiscard]] std::size_t getIndex(std::size_t row, std::size_t col) const;

        // Member function to verify that an index is within the confines of the matrix.
        // If either coordinate is greater or equal to size or negative, it throws an std::out_of_range exception.
        template<CanBeSize Row, CanBeSize Col>
        void checkIndex(Row row, Col col) const;
    };

    /// @brief The maximum size that a square matrix can have.
    ///
    /// The maximum size must account for the fact that a matrix contains `size * size` elements. The value `size` is verified against this constant, so if `size > hmeigens::maxMatrixSize` either:
    /// - its square would overflow `std::size_t`;
    /// - the number of elements cannot be held within `hmeigens::SquareMatrix::Container`.
    /// @note This is the only upper bound on the matrix size enforced by this code. If a `1'000'000`x`1'000'000` matrix is created, the user is expected to know what they're doing by creating such a large table of numbers. Who even needs such a large matrix? (:
    inline constexpr std::size_t maxMatrixSize = std::min(
        maxSquarableSize,
        detail::isqrt(
            SquareMatrix::Container{}.max_size()
        )
    );
    // These two assertions verify that the operation above behaved properly.
    static_assert(maxMatrixSize <= maxSquarableSize, "The variable hmeigens::maxMatrixSize cannot overflow when squared.");
    static_assert(maxMatrixSize * maxMatrixSize <= SquareMatrix::Container{}.max_size(), "The variable hmeigens::maxMatrixSize squared must represent a valid number of elements for hmeigens::SquareMatrix::Container.");

    /// @brief Matrix multiplication between two square matrices.
    ///
    /// Given two size \f(n\f) matrices \f(\mathbf{L}\f), \f(\mathbf{R}\f), their product \f(\mathbf{P}=\mathbf{L}\mathbf{R}\f) has elements
    /// \f[
    /// p_{ij}=\sum_{k=1}^{n}l_{ik}r_{kj}\ ,
    /// \f]
    /// where \f(p\f), \f(l\f), and \f(r\f) are the elements of the correspondingly named matrix.
    /// @param leftHand The left-hand side of the multiplication.
    /// @param rightHand The right-hand side of the multiplication.
    /// @return The standard matrix multiplication `leftHand*rightHand`.
    /// @throws std::invalid_argument if the two matrices are of different sizes.
    /// @throws std::bad_alloc if the memory could not be allocated on the machine.
    /// @pre The elements of \f(\mathbf{L}\f) and \f(\mathbf{R}\f) must be finite.
    /// @note For details on the implementation also see the following files:
    /// - `benchmarks/complex_multiplication_bench.cpp`;
    /// - `benchmarks/matrix_multiplication_bench.cpp`.
    [[nodiscard]] SquareMatrix operator*(const SquareMatrix& leftHand, const SquareMatrix& rightHand);

}

/* ----------------------------- */
/* -------- Definitions -------- */
/* ----------------------------- */
//
// All functions are fully documented at their declarations.
//
inline std::size_t hmeigens::SquareMatrix::getIndex(std::size_t row, std::size_t col) const {
    return row * size_ + col;
}

inline std::size_t hmeigens::SquareMatrix::size() const {
    return size_;
}

template<hmeigens::CanBeSize Size>
hmeigens::SquareMatrix::SquareMatrix(Size size) :
    // Validating HERE is important, because if it's done later, there could be an attempt to make an hmeigens::SquareMatrix::Container with an invalid size.
    size_(hmeigens::detail::validateSize(size)),
    // Using size_ for initialization makes it so that if the members are somehow swapped in the header, -Wuninitialized (i.e. -Wall) would complain.
    // The container may generate an std::bad_alloc. That is deliberately not handled here.
    body_(size_*size_) {}

/// @cond
// Doxygen 1.18.0 (used to write the documentation for this project) sometimes has issues with template member functions defined outside of their namespace.
// Issue opened at https://github.com/doxygen/doxygen/issues/12379 as no relevant duplicate was found.
// It thinks this is another function. This conditional prevents it from showing up as an undocumented duplicate.
//
// Note: The operators are index safe in DEBUG MODE ONLY.
// Note: The casts are either:
// - always safe if the index is checked by checkIndex, as the value cannot overflow if checkIndex didn't throw;
// - deliberately not safe in release mode for the operator()s.
template<hmeigens::CanBeSize Row, hmeigens::CanBeSize Col>
const hmeigens::Complex& hmeigens::SquareMatrix::operator()(Row row, Col col) const {
    #ifndef NDEBUG
    hmeigens::SquareMatrix::checkIndex(row, col);
    #endif
    return body_[hmeigens::SquareMatrix::getIndex(
        static_cast<std::size_t>(row),
        static_cast<std::size_t>(col)
    )];
}

template<hmeigens::CanBeSize Row, hmeigens::CanBeSize Col>
hmeigens::Complex& hmeigens::SquareMatrix::operator()(Row row, Col col) {
    #ifndef NDEBUG
    hmeigens::SquareMatrix::checkIndex(row, col);
    #endif
    return body_[hmeigens::SquareMatrix::getIndex(
        static_cast<std::size_t>(row),
        static_cast<std::size_t>(col)
    )];
}

template<hmeigens::CanBeSize Row, hmeigens::CanBeSize Col>
const hmeigens::Complex& hmeigens::SquareMatrix::at(Row row, Col col) const {
    hmeigens::SquareMatrix::checkIndex(row, col);
    return body_[hmeigens::SquareMatrix::getIndex(
        static_cast<std::size_t>(row),
        static_cast<std::size_t>(col)
    )];
}

template<hmeigens::CanBeSize Row, hmeigens::CanBeSize Col>
hmeigens::Complex& hmeigens::SquareMatrix::at(Row row, Col col) {
    hmeigens::SquareMatrix::checkIndex(row, col);
    return body_[hmeigens::SquareMatrix::getIndex(
        static_cast<std::size_t>(row),
        static_cast<std::size_t>(col)
    )];
}

// For non-negative values checking for just the expression row * size_ + col < body_.size() could result in wrong indexing being accepted.
// Something like (0,8) for a 3x3 matrix would give the element in position (2,2), which is not what was asked, as what was asked makes no sense.
// Not that anyone writing this code would make that mistake and write a comment about it...
template<hmeigens::CanBeSize Row, hmeigens::CanBeSize Col>
void hmeigens::SquareMatrix::checkIndex(Row row, Col col) const {
    if (
        std::cmp_less(row, 0) or
        std::cmp_less(col, 0) or
        std::cmp_greater_equal(row, size_) or
        std::cmp_greater_equal(col, size_)
    ) {
        throw std::out_of_range{std::format("Invalid index ({0},{1}) for {2}x{2} matrix. Please note matrices are 0-indexed.", row, col, size_)};
    }
    return;
}

template<hmeigens::CanBeSize Size>
hmeigens::SquareMatrix hmeigens::SquareMatrix::identity(Size size) {
    hmeigens::SquareMatrix id{size};
    // The value of size could be signed or a different unsigned type.
    // The loop must be checked against id.size().
    for (std::size_t row = 0; row < id.size(); ++row) {
        id(row, row) = {
            HMEIGENS_MAKE_SCALAR(1.),
            HMEIGENS_MAKE_SCALAR(0.)
        };
    }
    return id;
}
/// @endcond

#endif
