// Source file for all functions in matrix_io.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens):
//     - readMatrix(std::istream&).
#include "hmeigens/matrix_io.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/detail/matrix_io_helpers.hpp"

#include <istream>
#include <stdexcept>      // For std::invalid_argument, std::runtime_error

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
