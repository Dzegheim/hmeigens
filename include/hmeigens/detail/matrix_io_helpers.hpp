// File for the functions used in input and output.
// The accepted formats for input are described at hmeigens::readMatrix.
// Declarations (hmeigens::detail):
//     - toLower(std::string).
#ifndef HMEIGENS_DETAIL_MATRIX_IO_HELPERS_HPP
#define HMEIGENS_DETAIL_MATRIX_IO_HELPERS_HPP

#include <string>

namespace hmeigens::detail {

    // This function returns a copy of its input with any uppercase ASCII A-Z turned into lowercase. Every other character is unchanged.
    [[nodiscard]] std::string toLower(std::string text);

}

#endif
