// Source file for all functions in detail/matrix_io_helpers.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens::detail):
//     - toLower(std::string).
#include "hmeigens/detail/matrix_io_helpers.hpp"

#include <string>
#include <algorithm>      // For std::ranges::transform
#include <cctype>         // For std::tolower

std::string hmeigens::detail::toLower(std::string text) {
    // The parameter must be unsigned. Quoting from my favourite website (https://en.cppreference.com/cpp/string/byte/tolower):
    // > Like all other functions from <cctype>, the behavior of std::tolower is undefined if the argument's value is neither representable as unsigned char nor equal to EOF. To use these functions safely with plain chars (or signed chars), the argument should first be converted to unsigned char:
    // > [...]
    // > Similarly, they should not be directly used with standard algorithms when the iterator's value type is char or signed char. Instead, convert the value to unsigned char first:
    std::ranges::transform(
        text,
        text.begin(),
        [] (const unsigned char c) {
            return std::tolower(c);
        }
    );
    return text;
}
