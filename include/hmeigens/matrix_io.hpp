/// @file
/// @brief Input and output for matrices.
// Declarations (hmeigens):
//     - readMatrix(std::istream&);
//     - writeMatrix(std::ostream&, const SquareMatrix&, const int);
//     - writeEigenvalues(std::ostream&, const Eigenvalues&).
#ifndef HMEIGENS_MATRIX_IO_HPP
#define HMEIGENS_MATRIX_IO_HPP

#include "hmeigens/square_matrix.hpp"
#include "hmeigens/eigenvalues_solver.hpp"

#include <istream>
#include <ostream>

namespace hmeigens {

    /// @brief Reads a square matrix from a text stream, in [Matrix Market](https://math.nist.gov/MatrixMarket/formats.html) dense format or in plain format.
    ///
    /// @anchor matrix_formats
    /// The format is selected by the first character of the text. If it's `%` the file is read as Matrix Market, otherwise as plain.
    /// - **Plain format:** one row of the matrix per line, with the entries separated by whitespace. Each entry can be in any form accepted by `hmeigens::parseComplex`. Lines that are empty or only hold whitespace are skipped.
    /// - **Matrix Market format:**
    ///     - the first line must be `%%MatrixMarket matrix array complex general` or `%%MatrixMarket matrix array real general`, where everything except `%%MatrixMarket` is case-insensitive;
    ///     - empty lines or comments starting with `%` may follow the first line, and are ignored;
    ///     - after the comments there must be a line that holds the number of rows and columns, and non-square matrices are rejected;
    ///     - after these there must be the entries of the matrix **in column-major order**, separated by any amount of whitespace. Each entry is one real number for real matrices, and two (real part, then imaginary part) for complex matrices.
    /// @param input The stream to read from. Any is valid, e.g. `std::ifstream` or `std::istringstream`.
    /// @return An `hmeigens::SquareMatrix` holding the input values **in row-major order**.
    /// @throws std::invalid_argument if `input` does not hold a square matrix in either format.
    /// @throws std::length_error if `input` is in the Matrix Market format, the size in it is a valid one that fits into `std::size_t`, but it exceeds `hmeigens::maxMatrixSize`.
    /// @throws std::runtime_error if `input.bad()`.
    /// @note Real matrices are read as complex ones with zero imaginary part.
    [[nodiscard]] SquareMatrix readMatrix(std::istream& input);

    /// @brief Writes a square matrix to a text stream, in the Matrix Market format `array complex general`.
    ///
    /// Each number is written with the shortest representation that reads back to the same value, so `hmeigens::readMatrix` recovers the matrix exactly.
    /// @param output The stream to write to. Any is valid, e.g. `std::ofstream` or `std::ostringstream`.
    /// @param matrix The matrix to write.
    /// @param exponent If not `0` a comment is added immediately after the header stating that all values in the matrix must be multiplied by \f(2^\text{exponent}\f). See `hmeigens::findEigenvaluesInPlace` for more details. Defaulted to `0`.
    /// @sa hmeigens::findEigenvaluesInPlace
    void writeMatrix(std::ostream& output, const SquareMatrix& matrix, const int exponent = 0);

    /// @brief Writes the eigenvalues of a square matrix in algebraic form (one per line) to a text stream and records the exponent in the first line (even if it is `0`).
    ///
    /// Each number is written with the shortest representation that reads back to the same value.
    /// @param output The stream to write to. Any is valid, e.g. `std::ofstream` or `std::ostringstream`.
    /// @param eigenvalues The eigenvalues to write.
    /// @throws std::invalid_argument if `eigenvalues.values` is empty.
    void writeEigenvalues(std::ostream& output, const Eigenvalues& eigenvalues);

}

#endif
