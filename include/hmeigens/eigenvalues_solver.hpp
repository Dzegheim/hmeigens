/// @file
/// @brief The main eigenvalue solver.
// Declarations (hmeigens):
//     - scaleInPlace(SquareMatrix&, const int);
//     - scaleByLargestInPlace(SquareMatrix&);
//     - makeUpperHessenbergInPlace(SquareMatrix&);
//     - makeUpperHessenberg(SquareMatrix);
//     - makeUpperTriangularInPlace(SquareMatrix&, const Scalar, const std::uint64_t, const std::uint64_t);
//     - makeUpperTriangular(SquareMatrix, const Scalar, const std::uint64_t, const std::uint64_t);
//     - Eigenvalues;
//     - findEigenvaluesInPlace(SquareMatrix&, Eigenvalues&, const Scalar, const std::uint64_t, const std::uint64_t).
#ifndef HMEIGENS_EIGENVALUES_SOLVER_HPP
#define HMEIGENS_EIGENVALUES_SOLVER_HPP

#include "hmeigens/square_matrix.hpp"

#include <cstdint>    // For std::uint64_t

namespace hmeigens {

    /// @brief Multiplies all elements of `matrix` by \f(2^m\f).
    /// @param matrix The matrix to be scaled.
    /// @param exponent The value of \f(m\f).
    /// @return A reference to the given `hmeigens::SquareMatrix`, modified so that all of its elements were multiplied by \f(2\f) raised to `exponent`.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()`.
    /// @warning This function performs no boundary checks. Values can overflow or underflow.
    /// @sa scaleByLargestInPlace
    SquareMatrix& scaleInPlace(SquareMatrix& matrix, const int exponent);

    /// @brief Multiplies all elements of `matrix` by \f(2^{-m}\f) so that the largest absolute value among all real and imaginary parts lies in \f(\left[1; 2\right)\f), then returns \f(m\f).
    ///
    /// Scaling by powers of \f(2\f) is exact for all cases that matter to this code. Elements whose real or imaginary parts fall in the subnormals or become `0.` would be lost anyway by the transformation process, as they are far below the documented errors. See `hmeigens::getTolerance()` for more details on the errors involved in the process.
    /// @param matrix The matrix to be scaled.
    /// @return The exponent \f(m\f) such that multiplying the elements of the matrix by \f(2^m\f) returns them to their original state, or \f(0\f) if the matrix was null.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()`.
    /// @sa scaleInPlace
    /// @sa getTolerance
    [[nodiscard]] int scaleByLargestInPlace(SquareMatrix& matrix);

    /// @brief Transforms a matrix into a similar matrix in upper Hessenberg form via Householder reflections.
    ///
    /// @anchor householder
    /// Given a matrix \f(\mathbf{M}\f) of size \f(n\f), it is always possible to transform it into a similar matrix \f(\mathbf{M}_H\f) in upper Hessenberg form. This transformation is done via a unitary matrix \f(\mathbf{U}\f) that is the product of \f(n-2\f) Householder matrices
    /// \f[
    /// \mathbf{U} = \prod_{i=1}^{n-2} \mathbf{H}_i\ ,
    /// \f]
    /// so that
    /// \f[
    /// \mathbf{M}_H = \mathbf{U}^\dagger \mathbf{M} \mathbf{U}\ .
    /// \f]
    /// Let \f(\mathbf{v}_i\f) be a column vector (i.e. an \f((n-i)\times 1\f) matrix) holding all the elements below the diagonal for the \f(i\f)-th column of \f(\mathbf{M}\f). Let \f(\mathbf{u}_i=\mathbf{v}_i-\phi\left\|\mathbf{v}_i\right\|\mathbf{e}_{1i}\f), with \f(\mathbf{e}_{1i}\f) the first canonical basis unit vector of \f(\mathbb{C}^{n-i}\f), and \f(\left|\phi\right|=1\f). The number \f(\phi\f) is chosen to have the phase opposite to that of the first element of \f(\mathbf{v}_i\f). The Householder reflector for \f(\mathbf{v}_i\f) will be
    /// \f[
    /// \mathbf{H}_i = \mathbf{I} - 2\frac{\mathbf{u}_i\mathbf{u}^{\dagger}_i}{\left\|\mathbf{u}_i\right\|^2}\ ,
    /// \f]
    /// and applying it to \f(\mathbf{M}\f) as \f(\mathbf{H}_i\mathbf{M}\mathbf{H}_i\f) makes it so that the elements below the diagonal for the \f(i\f)-th column of \f(\mathbf{M}\f) become \f((\phi\left\|\mathbf{v}_i\right\|, 0, \dots, 0)\f). Repeating this process for all the first \f(n-2\f) columns of \f(\mathbf{M}\f) transforms it into \f(\mathbf{M}_H\f).
    ///
    /// See *Matrix Computations* (Golub & Van Loan, 4th edition, 2013) for a much more elaborate discussion of this process, in particular section 7.4.3 **The Hessenberg Reduction**.
    /// @param matrix The matrix to be transformed into upper Hessenberg form.
    /// @return A reference to the given `hmeigens::SquareMatrix`, modified to be in upper Hessenberg form.
    /// @throws std::bad_alloc if memory cannot be allocated to construct an `hmeigens::SquareMatrix::Container` that is at least `matrix.size()-1` long.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()`.
    /// @sa hmeigens::makeUpperHessenberg
    /// @sa hmeigens::makeUpperTriangularInPlace
    /// @sa hmeigens::makeUpperTriangular
    SquareMatrix& makeUpperHessenbergInPlace(SquareMatrix& matrix);

    /// @brief Computes an upper Hessenberg matrix similar to the input, via Householder reflections.
    ///
    /// See `hmeigens::makeUpperHessenbergInPlace` for information on the algebra. The only difference is that this function returns a copy and does not alter the input.
    /// @param matrix The matrix whose upper Hessenberg matrix form is computed.
    /// @return A matrix in upper Hessenberg form that is similar to the input.
    /// @throws std::bad_alloc if memory cannot be allocated to construct an `hmeigens::SquareMatrix::Container` that is at least `matrix.size()-1` long.
    /// @throws std::bad_alloc if memory to construct `matrix` cannot be allocated on the machine.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()`.
    /// @sa hmeigens::makeUpperHessenbergInPlace
    /// @sa hmeigens::makeUpperTriangularInPlace
    /// @sa hmeigens::makeUpperTriangular
    [[nodiscard]] SquareMatrix makeUpperHessenberg(SquareMatrix matrix);

    /// @brief Transforms an upper Hessenberg matrix into a similar matrix in upper triangular form via the shifted QR algorithm, within tolerance.
    ///
    /// @anchor qrgivens
    /// Given a matrix \f(\mathbf{M}\f) of size \f(n\f), it is always possible to transform it into a similar matrix in upper Hessenberg form (see `hmeigens::makeUpperHessenbergInPlace`), therefore without loss of generality \f(\mathbf{M}\f) can be assumed to be already in that form for this discussion. It is also always possible to transform this matrix into a similar upper triangular matrix, which necessarily has the eigenvalues on the diagonal. This can be achieved via the shifted QR algorithm, which will be briefly described here.
    ///
    /// One can always write \f(\mathbf{M}=\mathbf{Q}\mathbf{R}\f), with \f(\mathbf{Q}\f) unitary and \f(\mathbf{R}\f) upper triangular. Since \f(\mathbf{Q}\f) is unitary, it also holds that \f(\mathbf{Q}^{\dagger}\mathbf{M}=\mathbf{Q}^{\dagger}\mathbf{Q}\mathbf{R}=\mathbf{R}\f). The algorithm builds a matrix \f(\mathbf{M}'=\mathbf{R}\mathbf{Q}=\mathbf{Q}^\dagger\mathbf{M}\mathbf{Q}\f) which is by construction similar to \f(\mathbf{M}\f), and the unitary similarity transformation also preserves the Frobenius norm. One important property of the transformation is that every \f(\mathbf{M}'\f) will be in upper Hessenberg form if the starting matrix is. The matrix \f(\mathbf{Q}\f) is the product of \f(n-1\f) rotation matrices
    /// \f[
    /// \mathbf{Q}=\prod_{i=1}^{n-1}\mathbf{G}_i\ ,
    /// \f]
    /// where each \f(\mathbf{G}_i\f) is a Givens rotation matrix that acts on the rows/columns \f(i\f) and \f(i+1\f). In practice the \f(i\f)-th Givens matrix can only be built after the previous \f(i-1\f) ones have been applied to the left already, as it needs the elements of \f(\mathbf{M}\f) to already have been modified by the previous applications. This modified matrix will be referred to as \f(\overline{\mathbf{M}}\f). Each Givens matrix is the identity save for four elements in positions \f(\left(i,i\right)\f), \f(\left(i,i+1\right)\f), \f(\left(i+1,i\right)\f), and \f(\left(i+1,i+1\right)\f). For simplicity the rotations will be written as \f(2\times2\f).
    ///
    /// After \f(i-1\f) rotations have already been built and applied, the \f(i\f)-th rotation is built from \f(\overline{\mathbf{M}}_{i,i}=\phi_i\left|\overline{\mathbf{M}}_{i,i}\right|\f) (with \f(\left|\phi_i\right|=1\f)) and \f(\overline{\mathbf{M}}_{i+1,i}\f). If both are already \f(0\f) the Givens rotation is the identity. If at least one is not \f(0\f) its general form is
    /// \f[
    /// \mathbf{G}_i=\begin{pmatrix}
    /// c & s
    /// \\ -s^{\dagger} & c
    /// \end{pmatrix}\ ,
    /// \f]
    /// where \f(c\f) is a real number, while \f(s\f) is a complex one. Let \f(\rho_i=\sqrt{\left|\overline{\mathbf{M}}_{i,i}\right|^2+\left|\overline{\mathbf{M}}_{i+1,i}\right|^2}\f) for \f(i=1,\dots,n-1\f) and \f(\rho_n=\left|\overline{\mathbf{M}}_{n,n}\right|\f), then the two values are
    /// \f[
    /// \begin{align*}
    /// c=\frac{\left|\overline{\mathbf{M}}_{i,i}\right|}{\rho_i}\ ,&&s=\frac{-\phi_i\cdot \overline{\mathbf{M}}_{i+1,i}^{\dagger}}{\rho_i}\ .
    /// \end{align*}
    /// \f]
    /// The transformation to be applied to the left is
    /// \f[
    /// \mathbf{Q}^{\dagger}=\prod_{i=n-1}^{1}\mathbf{G}_i^{\dagger}\ ,
    /// \f]
    /// where the descending index denotes the reversal of the order of the products. Each left application of a Givens matrix \f(\mathbf{G}_i^{\dagger}\f) transforms \f(\overline{\mathbf{M}}_{i,i}\f) into \f(r_i=\phi_i\rho_i\f) and zeroes the corresponding \f(\overline{\mathbf{M}}_{i+1,i}\f), while the right application of \f(\mathbf{G}_i\f) then often makes the element non-zero again. Let \f(\lambda_1,\dots,\lambda_n\f) be the eigenvalues of \f(\mathbf{M}\f), ordered by decreasing modulus. It holds that
    /// \f[
    /// \left|\mathbf{M}_{i+1,i}'\right|=\left|\mathbf{M}_{i+1,i}\right|\frac{\rho_{i+1}}{\rho_{i}}\ ,
    /// \f]
    /// and in most cases this factor eventually converges to \f(\left|\lambda_{i+1}\right|/\left|\lambda_i\right|\f), therefore iterating this process usually produces an upper triangular matrix. If any eigenvalue of \f(\mathbf{M}\f) is \f(0\f) then the matrix is singular. By the way the iteration is set up it will be that \f(\overline{\mathbf{M}}_{n,n}=0\f), i.e. \f(\rho_n=0\f), thus making \f(\mathbf{M}_{n,n-1}'=0\f) in a single iteration.
    ///
    /// The more the moduli differ, the faster the matrix converges to upper triangular form in that portion. Should the eigenvalues be equal in modulus the factor converges to \f(1\f), thus making it impossible to triangularize the matrix with this method. To solve this it is necessary to introduce a shift. Rather than working on \f(\mathbf{M}\f), the iterations can be built from and performed on \f(\mathbf{M}-\sigma\mathbf{I}\f), where \f(\sigma\in\mathbb{C}\f) can be an arbitrary value, but in practice must be chosen intelligently to prevent the process from stalling. In this case \f(\mathbf{M}-\sigma\mathbf{I}=\mathbf{Q}\mathbf{R}\f), and thus \f(\mathbf{M}'=\mathbf{R}\mathbf{Q}+\sigma\mathbf{I}=\mathbf{Q}^{\dagger}\left(\mathbf{M}-\sigma\mathbf{I}\right)\mathbf{Q}+\sigma\mathbf{I}\f), which becomes \f(\mathbf{M}'=\mathbf{Q}^{\dagger}\mathbf{M}\mathbf{Q}-\sigma\mathbf{I}+\sigma\mathbf{I}\f), so that \f(\mathbf{M}'=\mathbf{Q}^{\dagger}\mathbf{M}\mathbf{Q}\f) is still similar to the starting matrix (and it being in upper Hessenberg form also persists).
    ///
    /// The advantage of the shift is that the matrix the rotations are applied to has eigenvalues \f(\lambda_i-\sigma\f), thus changing the value of the ratio by which the modulus of the subdiagonal element changes. Let \f(\tilde{\lambda}_1,\dots,\tilde{\lambda}_n\f) be the eigenvalues of \f(\mathbf{M}\f) ordered by decreasing distance from \f(\sigma\f). The closer \f(\sigma\f) is to \f(\tilde{\lambda}_n\f), the faster \f(\mathbf{M}_{n,n-1}\f) converges to \f(0\f), thus making the convergence faster if \f(\tilde{\lambda}_{n-1}\f) and \f(\tilde{\lambda}_{n}\f) were close in modulus, and possible at all if they were equal in modulus, as the new ratio \f(\left|\tilde{\lambda}_n-\sigma\right|/\left|\tilde{\lambda}_{n-1}-\sigma\right|\f) now checks their distance from \f(\sigma\f) instead. If the two eigenvalues were exactly equal choosing a generic \f(\sigma\f) does not alter the ratio, and this is why it is important to choose the shift intelligently.
    ///
    /// @anchor Wilkinson_shifts
    /// A good way to compute \f(\sigma\f) is with the Wilkinson shift. This takes the bottom \f(2\times2\f) block of \f(\mathbf{M}\f) and computes its eigenvalues, then takes the one closer to \f(\mathbf{M}_{n,n}\f) in the complex plane as the value of \f(\sigma\f). If they are equally distant, either works. The eigenvalues of a \f(2\times2\f) matrix are computed with the quadratic formula. The value of \f(\sigma\f) is computed after each iteration, and the closer it gets to an eigenvalue of the matrix, the faster the convergence. By choosing this shift the new matrix \f(\mathbf{M}-\sigma\mathbf{I}\f) is increasingly close to a singular matrix, making the convergence of the subdiagonal element to \f(0\f) faster, and ideally in a single iteration, as discussed above, if it is exactly singular.
    ///
    /// Once \f(\left|\mathbf{M}_{n,n-1}\right|\leq\text{tolerance}\f), then \f(\mathbf{M}_{n,n}\f) is taken as an eigenvalue, the rightmost column and bottom row are dropped, and the process is repeated on the remaining non-triangular part of the matrix, so that each iteration works on a smaller block. The new \f(\sigma\f) is then computed using the bottom right corner of the remaining portion of the matrix.
    ///
    /// @anchor exceptional_shifts
    /// Some matrices stall the Wilkinson shift, e.g. if they produce continuously null shifts. To prevent this the algorithm allows for a limited number of tries on each reduction via the parameter `stallLimit`, defaulted to `10`. After this many iterations, if the reduction was not successful, an exceptional shift is applied. This shift is a complex number computed as
    /// \f[
    /// \sigma_{\chi}=\frac{\left\|\mathbf{M}\right\|}{n+\chi}\left(1-\frac{\chi}{\text{attemptsLimit}+1};\frac{\chi}{\text{attemptsLimit}+1}\right)\ ,
    /// \f]
    /// where \f(\chi=1,\dots,\text{attemptsLimit}\f) and `attemptsLimit` (defaulted to `5`) is per eigenvalue, and the norm and size are those of the current block being worked on. There exists no proof that the exceptional shift always works in breaking the stall, but in most cases it should. The shift must be of the order of the matrix norm, and is built to be unlikely to coincide with the Wilkinson shifts. After each exceptional shift the Wilkinson shift is applied again up to `stallLimit` times, and this is repeated up to `attemptsLimit` times. If the exceptional shift fails every time, the function throws and the matrix is left in the state reached after the right applications, to keep it similar to the starting one.
    ///
    /// See *Matrix Computations* (Golub & Van Loan, 4th edition, 2013) for a much more elaborate discussion of this process, in particular section 7.5 **The Practical QR Algorithm**.
    /// @param matrix The matrix to be transformed into upper triangular form.
    /// @param tolerance The value of the modulus under which a complex number is considered to be `0.`. It is recommended to use the one computed in `hmeigens::getTolerance`.
    /// @anchor stall_limit
    /// @param stallLimit The number of iterations the Wilkinson shift is applied before an exceptional shift. Defaulted to `10`.
    /// @anchor attempts_limit
    /// @param attemptsLimit The number of exceptional shifts that are attempted per eigenvalue before giving up. Defaulted to `5`.
    /// @return A reference to the given `hmeigens::SquareMatrix`, modified to be in upper triangular form within tolerance.
    /// @throws std::runtime_error if the reduction still fails after `attemptsLimit` exceptional shifts.
    /// @throws std::invalid_argument if `stallLimit == 0`, as this causes an infinite loop.
    /// @warning If the triangularization fails, the matrix is left in the state it is in after the last shift is undone, therefore similarity to the input is preserved.
    /// @note The values of `stallLimit` and `attemptsLimit` should be small numbers. Increasing them too much gives increasingly diminishing returns.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()` and in upper Hessenberg form.
    /// @pre `tolerance` must be finite as per `std::isfinite()`. It must also be non-negative, as the function performs no checks on it. The recommended value is the one computed from `hmeigens::getTolerance()`.
    /// @sa hmeigens::makeUpperHessenberg
    /// @sa hmeigens::makeUpperHessenbergInPlace
    /// @sa hmeigens::makeUpperTriangular
    SquareMatrix& makeUpperTriangularInPlace(SquareMatrix& matrix, const Scalar tolerance, const std::uint64_t stallLimit = 10, const std::uint64_t attemptsLimit = 5);

    /// @brief Computes an upper triangular matrix similar to the upper Hessenberg input, via the shifted QR algorithm, within tolerance.
    ///
    /// See `hmeigens::makeUpperTriangularInPlace` for information on the algebra. The only difference is that this function returns a copy and does not alter the input.
    /// @param matrix The upper Hessenberg matrix whose upper triangular matrix form is computed.
    /// @param tolerance The value of the modulus under which a complex number is considered to be `0.`. It is recommended to use the one computed in `hmeigens::getTolerance`.
    /// @param stallLimit The number of iterations the Wilkinson shift is applied before an exceptional shift. Defaulted to `10`.
    /// @param attemptsLimit The number of exceptional shifts that are attempted per eigenvalue before giving up. Defaulted to `5`.
    /// @return A matrix in upper triangular form that is similar to the input.
    /// @throws std::runtime_error if the reduction still fails after `attemptsLimit` exceptional shifts.
    /// @throws std::invalid_argument if `stallLimit == 0`, as this causes an infinite loop.
    /// @throws std::bad_alloc if memory to construct `matrix` cannot be allocated on the machine.
    /// @warning This function simply calls `hmeigens::makeUpperTriangularInPlace` on the copied input. If the triangularization fails, the exception thrown by the in-place function propagates, and the partially solved matrix is lost. If it is important for it to be preserved, use the in-place version on a copy instead.
    /// @note The values of `stallLimit` and `attemptsLimit` should be small numbers. Increasing them too much gives increasingly diminishing returns.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()` and in upper Hessenberg form.
    /// @pre `tolerance` must be finite as per `std::isfinite()`. It must also be non-negative, as the function performs no checks on it. The recommended value is the one computed from `hmeigens::getTolerance()`.
    /// @sa hmeigens::makeUpperHessenberg
    /// @sa hmeigens::makeUpperHessenbergInPlace
    /// @sa hmeigens::makeUpperTriangularInPlace
    [[nodiscard]] SquareMatrix makeUpperTriangular(SquareMatrix matrix, const Scalar tolerance, const std::uint64_t stallLimit = 10, const std::uint64_t attemptsLimit = 5);

    /// @brief The eigenvalues of a matrix, stored as values \f(\tilde{\lambda}_1, \dots, \tilde{\lambda}_n\f) and an exponent \f(m\f), so that the true eigenvalues of the matrix are \f(\tilde{\lambda}_1\cdot2^m, \dots, \tilde{\lambda}_n\cdot2^m\f).
    ///
    /// Since values could overflow during the search process, the matrices are scaled by a power of \f(2\f) so that the largest real or imaginary part of their elements is between \f(1\f) and \f(2\f). See `hmeigens::scaleByLargestInPlace` for more details.
    /// @sa hmeigens::scaleByLargestInPlace
    /// @sa hmeigens::findEigenvaluesInPlace
    struct Eigenvalues {
        /// The eigenvalues \f(\tilde{\lambda}_1, \dots, \tilde{\lambda}_n\f).
        SquareMatrix::Container values;
        /// The exponent \f(m\f). It is \f(0\f) unless scaling the matrix back would overflow. See `hmeigens::findEigenvaluesInPlace` for more details.
        int exponent{};
    };

    /// @brief Transforms the input matrix into upper triangular form and writes its eigenvalues in `eigenvalues`.
    /// @param matrix The matrix to triangularize.
    /// @param eigenvalues An `hmeigens::Eigenvalues`. Its previous content, if any, is discarded.
    /// @anchor tolerance_factor
    /// @param toleranceFactor Multiplicative factor for the tolerance, i.e. the value under which a number is considered `0.` with respect to the matrix. The function computes it with `hmeigens::getTolerance` after scaling the matrix down. This factor multiplies it if a different value is needed. If a negative value is passed, its absolute value is taken instead. Defaulted to `1.`.
    /// @param stallLimit The number of iterations the Wilkinson shift is applied before an exceptional shift. Defaulted to `10`. Described more in detail in `hmeigens::makeUpperTriangularInPlace`.
    /// @param attemptsLimit The number of exceptional shifts that are attempted per eigenvalue before giving up. Defaulted to `5`. Described more in detail in `hmeigens::makeUpperTriangularInPlace`.
    /// @return A reference to `eigenvalues` where `eigenvalues.values` multiplied by \f(2\f) raised to `eigenvalues.exponent` are the eigenvalues of the matrix. Unless one or more elements of `matrix` would overflow when scaled back after the triangularization, the exponent will be `0`.
    /// @throws std::invalid_argument if `stallLimit == 0`, as this causes an infinite loop. In this case `eigenvalues.values` is empty, and `eigenvalues.exponent` is unchanged from the input value.
    /// @throws std::runtime_error if the reduction still fails after `attemptsLimit` exceptional shifts. In this case `eigenvalues.values` is empty, and `eigenvalues.exponent` is in the same state as if the function returned correctly.
    /// @warning If the triangularization fails, the matrix is left in the state it is in after the last shift is undone, therefore similarity to the input is preserved.
    /// @warning To avoid overflow issues the function works on a scaled matrix so that its largest real or imaginary part's absolute value is about `1.` (see `hmeigens::scaleByLargestInPlace`). Whether the triangularization succeeds or not, the function will attempt to scale the matrix back, but there is a possibility the new matrix could overflow. In this case the returned value has the member `eigenvalues.exponent` not equal to `0`, and the eigenvalues need to be rescaled by `std::scalbn()` or equivalent method.
    /// @note The values of `stallLimit` and `attemptsLimit` should be small numbers. Increasing them too much gives increasingly diminishing returns. Described more in detail in `hmeigens::makeUpperTriangularInPlace`.
    /// @note The value of `toleranceFactor` should neither be `0.` nor too large, as it could either be too stringent to ever deflate the matrix, or so large that almost anything is considered `0.` relative to the matrix, thus giving inaccurate results.
    /// @pre `matrix` must be finite as per `hmeigens::isFinite()`.
    /// @pre `toleranceFactor` must be finite as per `std::isfinite()`.
    /// @sa hmeigens::makeUpperHessenbergInPlace
    /// @sa hmeigens::makeUpperTriangularInPlace
    /// @sa hmeigens::scaleByLargestInPlace
    Eigenvalues& findEigenvaluesInPlace(SquareMatrix& matrix, Eigenvalues& eigenvalues, const Scalar toleranceFactor = HMEIGENS_MAKE_SCALAR(1.), const std::uint64_t stallLimit = 10, const std::uint64_t attemptsLimit = 5);

}

#endif
