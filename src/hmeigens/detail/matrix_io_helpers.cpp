// Source file for all functions in detail/matrix_io_helpers.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens::detail):
//     - toLower(std::string);
//     - parseDimension(std::string_view).
#include "hmeigens/detail/matrix_io_helpers.hpp"
#include "hmeigens/detail/text_escape.hpp"

#include <string>
#include <algorithm>      // For std::ranges::transform
#include <cctype>         // For std::tolower
#include <charconv>       // For std::from_chars
#include <string_view>
#include <format>
#include <system_error>   // For std::errc
#include <stdexcept>      // For std::invalid_argument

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

// Here std::from_chars refusing leading + (see hmeigens::detail::toScalar in to_scalar.cpp) is useful: one less character to worry about.
std::size_t hmeigens::detail::parseDimension(std::string_view text) {
    // Another cool thing is that std::from_chars on unsigned types rejects the "-" automatically. Sometimes C++ is unironically amazing...
    const char* first = text.data();
    const char* last  = text.data()+text.size();
    std::size_t value{};
    // The names ptr and ec are kept from the standard.
    const auto [ptr, ec] = std::from_chars(first, last, value);
    if (ec != std::errc{} or ptr != last) {
        throw std::invalid_argument{std::format("Matrix Market format error: invalid size.\n---> Provided value: \"{0}\"", hmeigens::detail::escape(text))};
    }
    return value;
}
