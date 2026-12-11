// File for the functions used in input and output.
// The accepted formats for input are described at hmeigens::readMatrix.
// Declarations (hmeigens::detail):
//     - toLower(std::string);
//     - parseDimension(std::string_view).
#ifndef HMEIGENS_DETAIL_MATRIX_IO_HELPERS_HPP
#define HMEIGENS_DETAIL_MATRIX_IO_HELPERS_HPP

#include <string>
#include <cstddef>      // For std::size_t
#include <string_view>

namespace hmeigens::detail {

    // This function returns a copy of its input with any uppercase ASCII A-Z turned into lowercase. Every other character is unchanged.
    [[nodiscard]] std::string toLower(std::string text);

    // This function reads one dimension of a Matrix Market text, i.e. a non-negative integer written in decimal digits only.
    // Throws std::invalid_argument if text does not fit into std::size_t, has a leading sign, is empty, or contains anything but a valid number.
    [[nodiscard]] std::size_t parseDimension(std::string_view text);

}

#endif
