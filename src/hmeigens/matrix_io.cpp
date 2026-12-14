// Source file for all functions in matrix_io.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens):
//     - readMatrix(std::istream&);
//     - writeMatrix(std::ostream&, const SquareMatrix&, const int);
//     - writeEigenvalues(std::ostream&, const Eigenvalues&).
#include "hmeigens/matrix_io.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/detail/matrix_io_helpers.hpp"
#include "hmeigens/eigenvalues_solver.hpp"
#include "hmeigens/scalar.hpp"

#include <istream>
#include <ostream>
#include <stdexcept>      // For std::invalid_argument, std::runtime_error
#include <format>
#include <cstddef>        // For std::size_t

hmeigens::SquareMatrix hmeigens::readMatrix(std::istream& input) {
    // A Matrix Market file always starts with %%MatrixMarket. If the first character is not '%' the function attempts the plain read.
    // The two reader functions throw either std::invalid_argument or std::length_error if they fail, and those are handled in main.
    // This function only handles the input.bad() case, and no matter if the function returned or not, the read matrix cannot be trusted.
    try {
        hmeigens::SquareMatrix matrix = 
            (input.peek() == '%') ?
            hmeigens::detail::readMatrixMarketMatrix(input) :
            hmeigens::detail::readPlainMatrix(input);
        if (not input.bad()) {
            return matrix;
        }
    }
    catch (const std::invalid_argument&) {
        if (not input.bad()) {
            throw;
        }
    }
    throw std::runtime_error{"Could not read input."};
}

// Defaults: exponent = 0.
void hmeigens::writeMatrix(std::ostream& output, const hmeigens::SquareMatrix& matrix, const int exponent) {
    output << "%%MatrixMarket matrix array complex general\n";
    if (exponent != 0) {
        output << std::format("%%%%%%%% IMPORTANT %%%%%%%%\n% All elements of the matrix must be multiplied by 2^{0}.\n%%%%%%%% IMPORTANT %%%%%%%%\n", exponent);
    }
    output << std::format("{0} {0}\n", matrix.size());
    // The file is in column-major order.
    // Luckily by default std::format writes the shortest text that reads back to the same value (C++ is amazing sometimes).
    for (std::size_t col = 0; col < matrix.size(); ++col) {
        for (std::size_t row = 0; row < matrix.size(); ++row) {
            output << std::format("{0} {1}\n", matrix(row, col).real(), matrix(row, col).imag());
        }
    }
    return;
}

void hmeigens::writeEigenvalues(std::ostream& output, const hmeigens::Eigenvalues& eigenvalues) {
    if (eigenvalues.values.empty()) {
        throw std::invalid_argument{"No eigenvalues provided."};
    }
    output << std::format("IMPORTANT: all values below must be multiplied by 2^{0}.\n", eigenvalues.exponent);
    // Just like in hmeigens::writeMatrix, std::format writes the shortest text that reads back to the same value.
    for (const auto& value : eigenvalues.values) {
        const auto real = value.real();
        const auto imag = value.imag();
        const bool hasReal = (real != hmeigens::Scalar{});
        const bool hasImag = (imag != hmeigens::Scalar{});
        // The real part must always be written unless the number is purely imaginary.
        if (hasReal or not hasImag) {
            output << std::format("{0}", real);
        }
        if (hasImag) {
            output << (
                // If there is a real part and the imaginary part is positive it needs a "+".
                hasReal and imag > hmeigens::Scalar{} ?
                std::format("+{0}i", imag) :
                std::format("{0}i", imag)
            );
        }
        output << "\n";
    }
    return;
}
