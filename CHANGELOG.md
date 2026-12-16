# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/).

Versions before 0.3.0 were not tagged.

Version 0.2.0 is recorded from git history.

## [1.0.0] - 2026-12-16
### Added
- **CI workflows.** One for each major OS family: Linux, Windows, macOS. The README's *[Platforms](README.md#platforms)* section has all the information on supported platforms.
- **A new file pair `predicates.hpp`/`.cpp`.** It is meant to host functions that verify whether a matrix satisfies certain properties. It contains:
    - `hmeigens::isFinite`, which checks whether a given matrix is finite in both the real and imaginary parts for all its elements;
    - `hmeigens::getTolerance`, which computes the tolerance above which an element cannot safely be considered `0.` with respect to the matrix at hand;
    - `hmeigens::isUpperHessenberg`, which checks whether a given matrix is in [upper Hessenberg](https://en.wikipedia.org/wiki/Hessenberg_matrix#Upper_Hessenberg_matrix) form within a given tolerance;
    - `hmeigens::isUpperTriangular`, which checks whether a given matrix is in [upper triangular](https://en.wikipedia.org/wiki/Triangular_matrix#Description) form within a given tolerance;
    - `hmeigens::isScalableBy`, which checks whether the largest real or imaginary part (in absolute value) of a matrix stays finite when scaled by `2^m`.
- **A new file pair `algebra_helpers.hpp`/`.cpp` in `detail/`.** It is meant to host functions that perform algebraic operations on complex numbers. It contains:
    - `hmeigens::detail::twoNorm`, which computes the `2`-norm of a vector of complex numbers;
    - `hmeigens::detail::complexUnitVector`, which computes a unit vector in the same direction as the input (except for `(0.; 0.)`, for which it returns `(1.; 0)`);
    - `hmeigens::detail::product`, which computes the product of complex numbers explicitly, but does not perform the safety checks that `std::operator*` may, to be faster;
    - `hmeigens::detail::largestComponent`, which finds the real or imaginary part with the largest absolute value in a set of complex numbers;
    - `hmeigens::detail::scaleComplex`, which multiplies a complex number by `2^m`;
    - `hmeigens::detail::normalizeVectorInPlace`, which normalizes a vector and returns its norm.
- **A new file pair `householder.hpp`/`.cpp` in `detail/`.** It is meant to host the functions that perform the Householder reflections to transform a matrix into upper Hessenberg form. It contains:
    - `hmeigens::detail::makeHouseholderInPlace`, which takes all the elements below the diagonal in a column and transforms the container holding them into the unit Householder vector, then returns the element to be put into the subdiagonal position in the matrix;
    - `hmeigens::detail::applyLeftHouseholderInPlace`, which uses a Householder vector to apply the reflector from the left to the input matrix without actually building it, by editing the elements in the columns after the given one (yes, it's complicated, read the documentation);
    - `hmeigens::detail::applyRightHouseholderInPlace`, which is the same as the one above but from the right.
- **A new file pair `eigenvalues_solver.hpp`/`.cpp`.** It is meant to host the functions of the main solver. It contains:
    - `hmeigens::scaleInPlace`, which multiplies every element of a matrix by `2^m`;
    - `hmeigens::scaleByLargestInPlace`, which scales a matrix so that the real or imaginary part with the largest absolute value falls within `[1.; 2.)`, and returns the exponent to use to scale the matrix back to its original entries;
    - `hmeigens::makeUpperHessenbergInPlace`, which transforms a matrix into a similar matrix in upper Hessenberg form;
    - `hmeigens::makeUpperHessenberg`, same as above, but does not alter the input;
    - `hmeigens::makeUpperTriangularInPlace`, which transforms a matrix in upper Hessenberg form into a similar matrix in upper triangular form with shifted QR steps (using Wilkinson shifts and exceptional shifts);
    - `hmeigens::makeUpperTriangular`, same as above, but does not alter the input;
    - `hmeigens::Eigenvalues`, which holds the eigenvalues and the exponent `m` (they must be multiplied by `2^m`);
    - `hmeigens::findEigenvaluesInPlace`, which scales, transforms into upper Hessenberg form, transforms into upper triangular form, then scales back.
- **New `hmeigens::SquareMatrix` member functions.** Specifically:
    - `trace()`, which computes the trace;
    - `diagonal()`, which returns the diagonal;
    - `largestComponent()`, which finds the real or imaginary part with the largest absolute value among the elements;
    - an overload of `norm()` that computes the Frobenius norm of the top-left block of a given size.
- **The codebase now enforces the IEC 559 standard at compile time.** This is likely unnecessary, but better safe than sorry.
- **New helpers in `tolerances.hpp`.** Specifically:
    - `hmeigens::toleranceTolerance`, used to test `hmeigens::getTolerance`;
    - `hmeigens::normPreservationTolerance` and `hmeigens::eigenPreservationTolerance`, used to test `hmeigens::makeUpperHessenbergInPlace`.
- **New pair of constants `HMEIGENS_TOLERANCE_K` and `hmeigens::toleranceK`.** The first is a benchmarked value that multiplies the tolerance to correctly detect deflation. The second is just a cast of the other to `hmeigens::Scalar`. See documentation for details on what they represent.
- **A new file pair `qrgivens.hpp`/`.cpp` in `detail/`.** It is meant to host the functions of the shifted QR steps. It contains:
    - `hmeigens::detail::shiftWilkinson`, which computes the Wilkinson shift of the active block;
    - `hmeigens::detail::shiftExceptional`, which computes the exceptional shift;
    - `hmeigens::detail::applyShiftInPlace`, which subtracts a shift from the diagonal of the active block;
    - `hmeigens::detail::Givens`, which holds the numbers necessary to represent a Givens rotation;
    - `hmeigens::detail::getGivens`, which computes a Givens rotation without overflow or underflow;
    - `hmeigens::detail::applyLeftGivensInPlace`, which applies a Givens rotation from the left;
    - `hmeigens::detail::applyRightGivensInPlace`, same as above, but from the right.
- **A new file pair `matrix_io.hpp`/`.cpp`.** It is meant to host functions that read and write matrices. It contains:
    - `hmeigens::readMatrix`, which reads a square matrix in plain or Matrix Market format and reports the first bad entry it finds;
    - `hmeigens::writeMatrix`, which writes a matrix in Matrix Market format, with a comment if it must be multiplied by `2^m`;
    - `hmeigens::writeEigenvalues`, which writes the exponent and then one eigenvalue per line.
- **A new file pair `matrix_io_helpers.hpp`/`.cpp` in `detail/`.** It contains:
    - `hmeigens::detail::toLower`, which makes a string lowercase;
    - `hmeigens::detail::parseDimension`, which validates a dimension read from a Matrix Market input;
    - `hmeigens::detail::readMatrixMarketMatrix`, which reads a Matrix Market input;
    - `hmeigens::detail::readPlainMatrix`, which reads a matrix written in plain form from input.
- **A new header-only `argparse.hpp`.** It is meant to hold helpers that `main` uses to parse its arguments. It contains:
    - `hmeigens::parseTolerance`, which validates a floating-point value;
    - `hmeigens::parseLimit`, which validates an unsigned integer.
- **The command-line program `hmeigens`** (`src/app/hmeigens.cpp`). It reads a matrix from a file, finds its eigenvalues, and writes the triangular matrix and the eigenvalues to two files. If the triangularization fails, it writes the partially solved matrix to a `_failed_partial.mtx` file instead. See the README's *[Usage](README.md#usage)* section.
- **An `examples/` folder.** It holds a 6x6 example matrix in both formats and a file with input errors.
- **Two new benchmarks**, built as standalone programs by the `benchmark` presets:
    - `tolerance_k_bench.cpp`, which measures the eigenvalue error and the time spent in the solver for several values of `HMEIGENS_TOLERANCE_K`;
    - `precision_bench.cpp`, which measures the eigenvalue error on normal, non-normal and defective matrices;
    - `known_eigenvalues.hpp`, which holds their helpers.
- **A new comparison helper `hmeigens::test::checkMatrixAbs`** in `comparison_helpers.hpp`.
- **New tests.** Specifically:
    - `hmeigens::isFinite` thoroughly tested;
    - `hmeigens::normTolerance` and `hmeigens::toleranceTolerance` return the expected values;
    - `hmeigens::getTolerance` thoroughly tested;
    - `hmeigens::isUpperHessenberg` thoroughly tested;
    - `hmeigens::isUpperTriangular` thoroughly tested;
    - `hmeigens::detail::twoNorm` thoroughly tested, though most of its tests are done via `hmeigens::SquareMatrix::norm`;
    - `hmeigens::detail::complexUnitVector` thoroughly tested;
    - `hmeigens::detail::makeHouseholderInPlace` thoroughly tested;
    - `hmeigens::detail::product` thoroughly tested;
    - `hmeigens::detail::applyLeftHouseholderInPlace` and `hmeigens::detail::applyRightHouseholderInPlace` thoroughly tested;
    - `hmeigens::SquareMatrix::trace` thoroughly tested;
    - `hmeigens::SquareMatrix::norm`'s trace identity is now tested;
    - `hmeigens::normPreservationTolerance` and `hmeigens::eigenPreservationTolerance` thoroughly tested;
    - `hmeigens::makeUpperHessenbergInPlace` thoroughly tested;
    - `hmeigens::makeUpperHessenberg`'s behaviour with respect to `hmeigens::makeUpperHessenbergInPlace` is correct;
    - `hmeigens::scaleInPlace` thoroughly tested;
    - `hmeigens::scaleByLargestInPlace` thoroughly tested;
    - `hmeigens::isScalableBy` thoroughly tested;
    - `hmeigens::detail::largestComponent` thoroughly tested;
    - `hmeigens::detail::scaleComplex` thoroughly tested;
    - `hmeigens::detail::normalizeVectorInPlace` thoroughly tested;
    - `hmeigens::SquareMatrix::diagonal` thoroughly tested;
    - `hmeigens::SquareMatrix::largestComponent` thoroughly tested;
    - `hmeigens::SquareMatrix::norm`'s new overload thoroughly tested;
    - `shiftWilkinson` thoroughly tested;
    - `shiftExceptional` thoroughly tested;
    - `applyShiftInPlace` thoroughly tested;
    - `getGivens` thoroughly tested;
    - `applyLeftGivensInPlace` thoroughly tested;
    - `applyRightGivensInPlace` thoroughly tested;
    - `hmeigens::makeUpperTriangularInPlace` thoroughly tested;
    - `hmeigens::makeUpperTriangular` thoroughly tested;
    - `hmeigens::findEigenvaluesInPlace` thoroughly tested;
    -  all functions in `matrix_io.hpp` and `matrix_io_helpers.hpp` thoroughly tested;
    - `hmeigens::parseTolerance` thoroughly tested;
    - `hmeigens::parseLimit` thoroughly tested;
    - the program itself is tested via CTest (good calls, bad calls, bad input, both formats, failed triangularization).

### Changed
- **Improved README.** Several fixes, clarifications, and new sections.
- **The online documentation is now built with Doxygen 1.18.0**.

### Fixed
- **The project now compiles with Clang.** Some cases of double braces were resolved by Clang as ambiguous. This was found out during the CI workflow jobs. All instances were fixed.

## [0.6.0] - 2026-10-19
### Added
- **A proper [README.md](README.md).**
- **Documentation is now on GitHub Pages!** Find it [here](https://dzegheim.github.io/hmeigens/). Automatically updated via Workflow.
- **New CMake presets.** The `benchmark` preset builds the benchmarks only. The `release-nt` preset builds the codebase without the tests. All presets are in `double` by default, and have a matching `float` version with the `-f` suffix (e.g. `release-f`).
- **New `CMAKE_EXPORT_COMPILE_COMMANDS` flag in `CMakePresets.json`.** Without it clangd was finding fake problems in the editor, as it could not find files.
- **Several `hmeigens::SquareMatrix` class features.** Specifically:
    - a new constructor that takes as parameter a body containing numbers (row-major), creating a matrix with the corresponding contents;
    - both read and write accessor `operator()` (does NOT check that the indexes are safe in release mode, and checks and behaves like `at()` in debug mode when `NDEBUG` is not defined);
    - both read and write safe accessor `at()` (checks the indexes and throws `std::out_of_range` if out of bounds);
    - a static `identity` member function that takes a size as parameter and builds the corresponding identity matrix;
    - a `norm()` member that computes the Frobenius norm of a matrix;
    - two member functions `adjoint()` and `adjointInPlace()` that compute the transpose complex-conjugate of a given matrix, the first returning a copy, the second working directly on the original matrix and returning a reference to it.
- **Matrix multiplication `hmeigens::operator*`.** It throws `std::invalid_argument` for mismatching sizes. All elements of matrices passed to it must be finite.
- **A new macro `HMEIGENS_MAKE_SCALAR`.** It appends an `f` suffix to numeric literals when building with `-DHMEIGENS_SCALAR=float` and leaves the value unchanged otherwise. This is to avoid implicit value conversions of literals throughout the code.
- **Tests for `scalar.hpp`.** Specifically:
    - `hmeigens::scalarType`, which names the scalar type, matches the type of `hmeigens::Scalar` (seems tautological, it's not);
    - `HMEIGENS_MAKE_SCALAR` produces a value that the compiler interprets as the expected type, and the value it produces matches the expected one exactly.
- **An integer square root function `hmeigens::detail::isqrt()`.** With tests.
- **A new constant `hmeigens::maxSquarableSize`.** It represents the maximum value squarable without wrapping `std::size_t`.
- **A concept `hmeigens::CanBeSize` that holds a list of types allowed to be interpreted as sizes.** The accepted native types are `short int`, `int`, `long int`, `long long int`, and their `unsigned` versions. Standard-defined types, such as `std::size_t`, work as long as the compiler maps them to one of the eight supported native types. All the accepted types also allow for `const` qualification (or even `volatile` if you're feeling spicy).
- **A new file `tolerances.hpp`.** It holds parameters that are used in testing and that the tests enforce.
- **Tolerance for norm tests.** The new function `hmeigens::normTolerance` and the CMake cache variable `HMEIGENS_HYPOT_ULPS` allow for testing the norm of a matrix with variable tolerance due to implementation-defined limitations.
- **A new file `comparison_helpers.hpp` in `tests/`.** It houses helpers that multiple tests use to compare values.
- **Benchmarks.** They can be built and run via `HMEIGENS_BUILD_BENCHMARKS`. Specifically:
    - `complex_multiplication_bench.cpp` compares the standard `operator*` from `<complex>` against an explicitly written complex multiplication;
    - `matrix_multiplication_bench.cpp` compares three different ways of implementing matrix multiplication, all `O(n^3)`: classic definition, rearranged inner loop, transposition and parallel walking (see the file for details on each).
- **Tests for `hmeigens::parseComplex`.** Specifically:
    - values that underflow `hmeigens::Scalar`, as previous testing for out-of-range only would test for overflow;
    - specific tests for `hmeigens::ParseError`.
- **Tests for `hmeigens::detail`.** Specifically:
    - `hmeigens::detail::toScalar` thoroughly tested;
    - `hmeigens::detail::isDisplayable` and `hmeigens::detail::escape` thoroughly tested, i.e. control characters, backslash, and quotes in rejected input are escaped;
    - `hmeigens::detail::validateSize` and `hmeigens::detail::sizeFromBodyLength` thoroughly tested;
    - `hmeigens::detail::IsItAllowed` thoroughly tested;
    - `hmeigens::detail::checkSizeMatch` thoroughly tested.
- **Tests for `hmeigens::SquareMatrix`.** Specifically:
    - a `SquareMatrix` built with a valid size reports it correctly with `size()`;
    - invalid sizes are rejected, including negative ones;
    - the accessors accept any and only `hmeigens::CanBeSize`;
    - the accessors allow reading the element at the requested position;
    - the write accessors also allow editing the elements;
    - `at()` is index safe;
    - `operator()` is index safe **in debug mode only**;
    - a `SquareMatrix` constructed with the size parameter constructor is zero-filled;
    - a `SquareMatrix` constructed with the body parameter constructor is filled with the correct elements in row-major order;
    - `type_traits` tests to assert return types for accessors and their constness (or lack of it);
    - `type_traits` test to check for the explicitness of the constructors;
    - `hmeigens::CanBeSize` and the size parameter constructor correctly allow intended sizes and refuse undesirable ones;
    - `hmeigens::SquareMatrix::identity` constructs a valid identity matrix for valid sizes, and throws for invalid ones;
    - `hmeigens::SquareMatrix::norm()` returns the expected values, satisfies the axioms to be considered a norm, is submultiplicative, and is invariant under unitary similarity transformations. One last test case is as of now planned, and gets skipped: trace identity. This will be implemented once the missing member is added to the class;
    - `hmeigens::SquareMatrix::adjointInPlace()` provides a reference to the matrix it was called on, with the expected updated value, and is involutory;
    - `hmeigens::SquareMatrix::adjoint()` provides the expected matrix and does not alter the original matrix.
- **Tests for `hmeigens::operator*`.** Specifically:
    - it provides the expected values;
    - the identity is its neutral element;
    - it throws as expected.

### Changed
- **`hmeigens::SquareMatrix` construction now reports out-of-memory errors as `std::bad_alloc`.** An `std::bad_alloc` exception was previously caught and rethrown as an `std::runtime_error` with the original nested in it. Callers catching `std::runtime_error` must now catch `std::bad_alloc` instead. The constructor does not handle any exception now.
- **Manual string concatenation replaced with `std::format` in the exception constructors all around the code.**
- **The alias `hmeigens::detail::Container` is now `hmeigens::SquareMatrix::Container`.**
- **The `hmeigens::maxMatrixSize` constant moved and changed in value.** It was moved from `constants.hpp` to `square_matrix.hpp`. Its value is no longer the maximum squarable `std::size_t`, but now the minimum of that value and the integer square root of the maximum amount of elements that can be stored in an `hmeigens::SquareMatrix::Container`.
- **The `hmeigens::SquareMatrix` constructor taking size as a parameter now accepts only meaningful integers.** The accepted types are those mentioned in `hmeigens::CanBeSize`. Expressions that previously compiled due to indirect conversions, such as `hmeigens::SquareMatrix('A')` or `hmeigens::SquareMatrix(4.2)`, no longer do. Negative values which were previously a narrowing conversion, such as `hmeigens::SquareMatrix{-1}`, now compile and throw `std::invalid_argument`.
- **Constructors taking floating-points or integers that are not in `hmeigens::CanBeSize` are now deleted.**
- **The `hmeigens::parseTolerance` constant was moved to the new file `tolerances.hpp` and now measures ULPs.** Before it was in `constants.hpp` and was an `hmeigens::Scalar`. It is now a `std::uint64_t` that measures `1` ULP.
- **The Catch2 dependency was moved from the tests only to the top-level `CMakeLists.txt`.** The benchmarks share the dependency, so this makes it possible to enforce the same one uniformly across the whole project.
- **The coverage build now also instruments the tests.** Previously inlines, templates, and constexprs would not be correctly reported in coverage, because they are instantiated locally in each file.

### Fixed
- **Control characters in input text no longer break error messages.** Before a `\0` or `\n` would not be escaped and, when properly rejected by the parser, would be printed literally in the diagnostics messages, breaking them. Printable control characters are rendered as `\n` or `\t`, unprintable ones as three digit octals. Non-ASCII text is still handled like before, so that someone passing an emoji or another special character will still see it in the output.
- **`hmeigens::ParseError`'s two argument constructor now escapes the correct parameter.**
- **Added missing `#include <cstddef>` in various files that needed it.**
- **`hmeigens::SquareMatrix{{1}}` is now a `1x1` matrix whose only element is `(1,0)`.** Before it became a `1x1` zero-filled matrix, as the parameter was interpreted as a size.

## [0.5.0] - 2026-08-27
### Added
- **SquareMatrix class.** Features:
    - constructor with safety check to ensure a matrix has a reasonable size (no `0`, no absurdly large numbers).
    - getter for the size.
- **maxMatrixSize constant.** Used to check that a requested matrix does not break `std::size_t` boundaries.

## [0.4.0] - 2026-08-26
### Added
- **Comprehensive testing for the parser.**
- **Coverage build.** New flag `-DHMEIGENS_COVERAGE=ON` to compile with [gcov](https://gcc.gnu.org/onlinedocs/gcc/Gcov.html). GCC and Clang only.
- **String holding the selected type.** In `scalar.hpp` the new variable `hmeigens::scalarType` now allows for runtime naming of the selected Scalar type.

### Fixed
- **Parser: numbers with a trailing decimal point are now accepted.** The form `6.` is valid in C++ and was rejected by the parser. It is now accepted.
- **Parser: out of range values are now correctly reported as such.** A number too large or too small for the chosen `Scalar` is now properly handled, a message names the part that caused the issue and the type.
    - Added a second constructor to `hmeigens::ParseError` with an error message as a parameter.

## [0.3.0] - 2026-08-22
### Removed
- **Support for `long double`.** The flag `-DHMEIGENS_SCALAR` now accepts `float` or `double` only. Reasoning: its size and precision are implementation defined, so it was more trouble than it was worth. Specifically:
    - [`std::from_chars`](https://en.cppreference.com/cpp/utility/from_chars) does not read them with the required accuracy of 1 ULP:
    >  In any case, the resulting value is one of at most two floating-point values closest to the value of the string matching the pattern, after rounding according to `std::round_to_nearest`.
    [libstdc++](https://github.com/gcc-mirror/gcc/blob/releases/gcc-15.2.0/libstdc%2B%2B-v3/src/c%2B%2B17/floating_from_chars.cc) verbatim says:
    >  // Either long double is the same as double, or we can't use strtold.
    >  // In the latter case, this might give an incorrect result (e.g. values
    >  // out of range of double give an error, even if they fit in long double).
    - the type is not supported by Catch2's floating-point matchers `WithinRel`, `WithinAbs`.

## [0.2.0] - 2026-08-02
### Added
- CMake build with Ninja, presets, and warnings enabled.
- [Catch2](https://github.com/catchorg/Catch2.git) (test framework).
- Compile-time selection of the floating-point type via `-DHMEIGENS_SCALAR` (float, double, long double).
- Parser for complex numbers written as text.
