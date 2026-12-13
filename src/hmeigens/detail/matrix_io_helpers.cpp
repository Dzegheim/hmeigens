// Source file for all functions in detail/matrix_io_helpers.hpp.
// All functions are fully documented at their declarations.
// Definitions (hmeigens::detail):
//     - toLower(std::string);
//     - parseDimension(std::string_view);
//     - readMatrixMarketMatrix(std::istream&);
//     - readPlainMatrix(std::istream&).
#include "hmeigens/detail/matrix_io_helpers.hpp"
#include "hmeigens/detail/text_escape.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/detail/square_matrix_helpers.hpp"
#include "hmeigens/complex_parse.hpp"

#include <string>
#include <algorithm>      // For std::ranges::transform
#include <cctype>         // For std::tolower
#include <charconv>       // For std::from_chars
#include <string_view>
#include <format>
#include <system_error>   // For std::errc
#include <stdexcept>      // For std::invalid_argument
#include <cstddef>        // For std::size_t
#include <istream>
#include <sstream>
#include <utility>        // For std::move, std::swap
#include <array>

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
        throw std::invalid_argument{std::format("Matrix Market format error: invalid size.\n---> Provided value: \"{0}\".", hmeigens::detail::escape(text))};
    }
    return value;
}

// The Matrix Market format's IO has a reference at https://math.nist.gov/MatrixMarket/mmio/c/mmio.c. This version only reads a specific file format, so it is way less complex, and simply linearly reads the file top to bottom, validating the expected entries as it goes.
hmeigens::SquareMatrix hmeigens::detail::readMatrixMarketMatrix(std::istream& input) {
    std::string line;
    // First part: process the header.
    // Information is given in this order:
    // - the first word must be "%%MatrixMarket";
    // - the second must be "matrix" (qualifies the entity);
    // - the third must be "array", as the other formats have a different layout;
    // - the fourth is the field and determines whether a matrix is "real" or "complex";
    // - the fifth must be "general", as the other types of matrices have a different layout;
    // - the sixth string must be empty, as any content there means the file is not correctly formatted.
    std::getline(input, line);
    std::istringstream headerStream{line};
    std::array<std::string, 6> header;
    headerStream >> header[0] >> header[1] >> header[2] >> header[3] >> header[4] >> header[5];
    // The first element is case-sensitive, the next ones are not.
    // The value of header[5] is not transformed as it is either empty or a symptom of an ill-formatted file.
    for (std::size_t i = 1; i < 5; ++i) {
        header[i] = hmeigens::detail::toLower(header[i]);
    }
    const bool isComplex = (header[3] == "complex");
    if (
        header[0] != "%%MatrixMarket" or
        header[1] != "matrix" or
        header[2] != "array" or
        (not isComplex and header[3] != "real") or
        header[4] != "general" or
        not header[5].empty()
    ) {
        throw std::invalid_argument{std::format("Matrix Market format error: failed to parse header.\n---> The supported headers are \"%%MatrixMarket matrix array complex general\" and \"%%MatrixMarket matrix array real general\".\n---> Provided header: \"{0}\".", hmeigens::detail::escape(line))};
    }
    // Second part: there may be several lines that must be skipped.
    do {
        std::getline(input, line);
    } while (
        input and
        // Skips comment.
        (line.starts_with("%") or
        // Skips blank line.
        line.find_first_not_of(" \t\n\v\f\r") == std::string::npos)
    );
    if (not input) {
        throw std::invalid_argument{"Matrix Market format error: failed to find the matrix size."};
    }
    // Third part: the array format must have only 2 numbers in the size line.
    // In this code they must also be the same, as non-square matrices are not handled.
    // The first number is the number of rows, the second is the number of columns, and any extra text means the file is not correctly formatted.
    std::istringstream sizeStream{line};
    std::array<std::string, 3> sizes;
    sizeStream >> sizes[0] >> sizes[1] >> sizes[2];
    if (
        sizes[0].empty() or
        sizes[1].empty() or
        not sizes[2].empty()
    ) {
        throw std::invalid_argument{std::format("Matrix Market format error: the size line must hold exactly two numbers.\n---> Provided line: \"{0}\".", hmeigens::detail::escape(line))};
    }
    const std::size_t rows = hmeigens::detail::parseDimension(sizes[0]);
    const std::size_t columns = hmeigens::detail::parseDimension(sizes[1]);
    if (rows != columns) {
        throw std::invalid_argument{std::format("Matrix Market format error: HMEigenS can only handle square matrices.\n---> The provided matrix is {0}x{1}.", rows, columns)};
    }
    // The size must also be validated by the library. This rejects 0 (std::invalid_argument) and sizes that are too large to be squared into std::size_t or to be stored in the container (std::length_error).
    const std::size_t size = hmeigens::detail::validateSize(rows);
    // Fourth part: reading the elements one by one.
    // Memory is not reserved in advance to prevent a file that reports a wrong size from requiring too much memory, as there is no way of knowing in advance whether the size correctly describes the number of elements in the matrix, or if they'll all be correctly formatted.
    hmeigens::SquareMatrix::Container body;
    // The first string is the real part, the second is the imaginary part.
    std::array<std::string, 2> number;
    for (std::size_t i = 0; i < size*size; ++i) {
        // The matrix is provided in column-major order, so as the loop goes the row is i%size+1, while the column is i/size+1.
        if (
            not (input >> number[0]) or
            // The check MUST be in this order, as a real matrix must NOT read the next token or a number would be swallowed by mistake.
            (isComplex and not (input >> number[1]))
        ) {
            throw std::invalid_argument{std::format("Matrix Market format error: incomplete or missing entry.\n---> The matrix is {0}x{0}.\n---> Issue: entry number {1} at row {2}, column {3}.", size, i+1, i%size+1, i/size+1)};
        }
        // If everything checks out, the number is parsed by hmeigens::parseComplex. In the event the matrix is real, all imaginary parts are given as 0.
        // This format of the string forces the text to go in as an ordered pair, so a complex number in a real file is correctly rejected.
        try {
            body.push_back(hmeigens::parseComplex(
                number[0] + "," + (isComplex ? number[1] : "0")
            ));
        }
        catch (const hmeigens::ParseError& error) {
            throw std::invalid_argument{std::format("Matrix Market format error: incorrectly formatted entry.\n---> Issue: entry number {0} at row {1}, column {2}.\n---> {3}", i+1, i%size+1, i/size+1, error.what())};
        }
    }
    // Fifth part: if there is still text after the expected number of elements has been read, then the file is not correctly formatted.
    std::string garbage;
    if (input >> garbage) {
        throw std::invalid_argument{std::format("Matrix Market format error: trailing text.\n---> The matrix is {0}x{0}.\n---> Unexpected text after last entry: \"{1}\".", size, hmeigens::detail::escape(garbage))};
    }
    // Sixth part: Matrix Market is column-major, while this code is row-major, so the body must be transposed.
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t col = row+1; col < size; ++col) {
            std::swap(body[row*size + col], body[col*size + row]);
        }
    }
    return hmeigens::SquareMatrix{std::move(body)};
}

hmeigens::SquareMatrix hmeigens::detail::readPlainMatrix(std::istream& input) {
    hmeigens::SquareMatrix::Container body;
    std::size_t readRows = 0;
    std::size_t readColumns = 0;
    std::size_t lineNumber = 0;
    std::string line;
    while (std::getline(input, line)) {
        ++lineNumber;
        std::istringstream lineStream{line};
        std::string element;
        std::size_t elementsOnCurrentLine = 0;
        while (lineStream >> element) {
            ++elementsOnCurrentLine;
            try {
                body.push_back(hmeigens::parseComplex(element));
            }
            catch (const hmeigens::ParseError& error) {
                throw std::invalid_argument{std::format("Plain format error: incorrectly formatted entry.\n---> Issue: entry number {0} at line {1}.\n---> {2}", elementsOnCurrentLine, lineNumber, error.what())};
            }
        }
        // Skips blank line.
        if (elementsOnCurrentLine == 0) {
            continue;
        }
        // The first line with content sets the number of elements per row...
        if (readRows == 0) {
            readColumns = elementsOnCurrentLine;
        }
        // ...that will be checked against at every subsequent line.
        if (elementsOnCurrentLine != readColumns) {
            throw std::invalid_argument{std::format("Plain format error: invalid matrix shape.\n---> Entries in the first row: {0}.\n---> Entries in line {1}: {2}.", readColumns, lineNumber, elementsOnCurrentLine)};
        }
        ++readRows;
    }
    if (readRows == 0) {
        throw std::invalid_argument{"Plain format error: the input is blank."};
    }
    if (readRows != readColumns) {
        throw std::invalid_argument{std::format("Plain format error: HMEigenS can only handle square matrices.\n---> The provided matrix is {0}x{1}.", readRows, readColumns)};
    }
    return hmeigens::SquareMatrix{std::move(body)};
}
