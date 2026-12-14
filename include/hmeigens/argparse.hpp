/// @file
/// @brief Parsers of the command-line arguments of the program. Header only.
// Declarations (hmeigens):
//     - parseTolerance(std::string_view);
//     - parseLimit(std::string_view, std::string_view).
#ifndef HMEIGENS_ARGPARSE_HPP
#define HMEIGENS_ARGPARSE_HPP

#include "hmeigens/scalar.hpp"

#include <charconv>       // For std::from_chars
#include <system_error>   // For std::errc
#include <cmath>          // For std::isfinite, std::abs
#include <cstdint>        // For std::uint64_t
#include <stdexcept>      // For std::invalid_argument
#include <format>
#include <string_view>

namespace hmeigens {

    /// @brief This function reads an `hmeigens::Scalar` from the command-line to be used as `toleranceFactor` (see `hmeigens::makeUpperTriangularInPlace`).
    /// @param text The text to be read.
    /// @return An `hmeigens::Scalar` holding the absolute value of the number in `text`.
    /// @throws std::invalid_argument if the given text cannot be read as an `hmeigens::Scalar` or is not finite as per `std::isfinite()`.
    /// @sa hmeigens::makeUpperTriangularInPlace
    [[nodiscard]] Scalar parseTolerance(const std::string_view text);

    /// @brief This function reads an `std::uint64_t` from the command-line to be used as either `attemptsLimit` or `stallLimit` (see `hmeigens::makeUpperTriangularInPlace`).
    /// @param text The text to be read.
    /// @param name The name of the variable being read (used only if an error occurs).
    /// @return An `std::uint64_t` holding the number in `text`.
    /// @throws std::invalid_argument if the given text cannot be read as an `std::uint64_t`.
    /// @sa hmeigens::makeUpperTriangularInPlace
    [[nodiscard]] std::uint64_t parseLimit(const std::string_view text, const std::string_view name);

}

/* ----------------------------- */
/* -------- Definitions -------- */
/* ----------------------------- */
//
inline hmeigens::Scalar hmeigens::parseTolerance(const std::string_view text) {
    hmeigens::Scalar value{};
    const char* first = text.data();
    const char* last  = text.data()+text.size();
    // The names for ptr and ec are the ones from the standard.
    const auto [ptr, ec] = std::from_chars(first, last, value);
    if (ec != std::errc{} or ptr != last) {
        throw std::invalid_argument{std::format("Invalid tolerance factor.\n---> Provided value: \"{0}\".", text)};
    }
    if (not std::isfinite(value)) {
        throw std::invalid_argument{std::format("Invalid tolerance factor: the value is not finite.\n---> Provided value: \"{0}\".", text)};
    }
    return std::abs(value);
}

inline std::uint64_t hmeigens::parseLimit(const std::string_view text, const std::string_view name) {
    std::uint64_t value{};
    const char* first = text.data();
    const char* last  = text.data()+text.size();
    // The names for ptr and ec are the ones from the standard.
    const auto [ptr, ec] = std::from_chars(first, last, value);
    if (ec != std::errc{} or ptr != last) {
        throw std::invalid_argument{std::format("Invalid {0}.\n---> Provided value: \"{1}\".", name, text)};
    }
    return value;
}

#endif
