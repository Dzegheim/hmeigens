# HMEigenS
[HMEigenS](https://github.com/Dzegheim/hmeigens) (Householder Matrix Eigenvalues Solver) is a program aimed at finding the eigenvalues of matrices with arbitrary complex elements.

The solver uses Householder reflections to transform a matrix into upper Hessenberg form, then uses shifted QR steps to transform it into upper triangular form.

## What HMEigenS does
The program reads a matrix from a file (see [Usage](#usage)), then verifies all its elements are finite, and then scales it by a factor `2^(-m)` (see [Exponents](#exponents)).

After the matrix is scaled, it is transformed into a similar upper Hessenberg matrix via Householder reflections. The reduction is described in much more detail [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#householder). It is always possible to reduce a matrix in this form.

Once the matrix is in upper Hessenberg form, it is transformed into a similar upper triangular matrix via shifted QR steps. See [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#qrgivens) for more details on the process. The program uses both [Wilkinson shifts](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#Wilkinson_shifts) and [exceptional shifts](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#exceptional_shifts), which can be controlled with command-line parameters. The reduction deflates the matrix once each eigenvalue is found, i.e. when the modulus of the bottom-right sub-diagonal entry falls below the [tolerance](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#tolerance).

If successful, the triangularized matrix is written to a file and its eigenvalues (the diagonal) to another one. The program attempts to scale back the values by `2^m`, and this is possible most of the time. If any part of any element of the matrix would overflow however, the exponent is written to the files.

On success the program returns `0`, on failure it returns `1`.

## Limitations
- The triangularization can fail. See [Errors](#errors) for more details.
- Calling `n` the size of a matrix, memory usage is `O(n^2)` and time is `O(n^3)`.
- Precision depends on the matrix. See [Precision](#precision) for more details.
- Matrix Market format is supported for input only in `array` format. See [Usage](#usage) for more details.
- Eigenvectors are not computed.

## Documentation
Documentation for HMEigenS can be found in two places:
- all public interfaces are documented with Doxygen [here](https://dzegheim.github.io/hmeigens);
- all `.cpp` files, all `.hpp` files in `include/hmeigens/detail/`, all files in `tests/` and all files in `benchmarks/` have extensive documentation, so if someone wishes to review the code it shouldn't be a madness-inducing experience.

The repository is organized as such:
- `.github/workflows/`: `.yml` scripts for documentation and testing on various platforms, see [Platforms](#platforms);
- `benchmarks/`: various benchmark files, see [Benchmarks](#benchmarks);
- `docs/`: auxiliary files for Doxygen;
- `examples/`: some example input matrices used in this document for tutorials;
- `include/hmeigens/`: `.hpp` files;
- `src/app/`: the `main` function;
- `src/hmeigens/`: `.cpp` files;
- `tests/`: test files and data, as well as some helper functions in a header.

## Usage
Assuming the default name of `hmeigens`(`.exe`) is kept, the program is a command-line tool that can be run as follows:
```bash
hmeigens <input_file> <output> [<t> <s> <a>]
```
where the arguments in square brackets are optional, but **if one is given then all must be given**. Running the program without any argument or with the incorrect number of them simply prints usage information.

The arguments are:
- `<input_file>`: path to an input file in either accepted format. A matrix can be written in either of the two [supported formats](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#matrix_formats): plain and Matrix Market.
    - A **plain** matrix has one row per line with entries separated by whitespace (see [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#parser_formats) for the accepted forms of a complex number) **in row-major order**. An example of such a file can be found in `examples/plain_example.txt`;
    - A **Matrix Market** matrix follows the format's rules laid out [here](https://math.nist.gov/MatrixMarket/formats.html) and the reference given [here](https://math.nist.gov/MatrixMarket/mmio/c/mmio.c). In the first line it needs a header in the form `%%MatrixMarket matrix array complex general` (or `real` instead of `complex`). No other format is supported. There may then be any number of blank lines or comment lines starting with `%`. After these optional lines there must be a line holding the size as **two integer numbers** that **must be equal**, then the entries in **column-major order**. The entries must be real numbers separated by whitespace, distributed freely among lines. For a `real` matrix each value is a single number, for a `complex` one the values are taken two at a time as real and imaginary part (in this order). An example of such a file can be found in `examples/mm_example.mtx`. These files are usually saved as `.mtx`, but any extension works (even `.pdf` if you really want to).
- `<output>`: either a path to an output folder or to an output file name. **If any file already exists it will be overwritten.** The program writes:
    - (on success) if a folder is given as `path/to/output/`, and the given input was `path/to/input/input_name.txt`, the program will create the two new files `path/to/output/input_name_triangularized.mtx` holding the triangularized matrix in Matrix Market format and `path/to/output/input_name_eigenvalues.txt` holding the exponent on the first line and then one eigenvalue in algebraic form per subsequent line;
    - (on success) if an output file name is given as `path/to/output/output_name.txt` the program will create two files with the same contents, named `path/to/output/output_name_triangularized.mtx` and `path/to/output/output_name_eigenvalues.txt`;
    - (on failure) if the matrix is not triangularized successfully, the partially solved (and still similar to the input) matrix is written to `path/to/output/output_name_failed_partial.mtx`, and no eigenvalue file is created.
- `<t>`: a floating-point value to override the default value (`1.`) passed to the eigenvalue solver if the default tolerance is either too tight or too loose. See [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#tolerance_factor) for more details. **It is recommended to avoid passing `0.`.**
- `<s>`: an unsigned integer that overrides the default maximum number (`10`) of [Wilkinson shifts](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#Wilkinson_shifts) attempted before an exceptional shift. See [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#stall_limit) for more details. **This value must NOT be `0`.**
- `<a>`: an unsigned integer that overrides the default maximum number (`5`) of [exceptional shifts](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#exceptional_shifts) attempted before giving up. See [here](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#attempts_limit) for more details. **It is recommended to avoid passing `0`.**

Input matrices **must** have finite elements. Values that fall out of range for the selected floating-point type are not valid entries.

### Usage example with output
After a fresh build is completed, or if the pre-compiled version is downloaded, the program is run as:
```bash
# Build: double.
# Input: Matrix Market.
# Parameters: default.
./build/release/hmeigens ./examples/mm_example.mtx ./examples/double
# Build: float.
# Input: plain.
# Parameters: given.
./build/release-f/hmeigens ./examples/plain_example.txt ./examples/float 1. 10 5
```
The parameters given for the float example are the same as the default ones, so that the results can be compared below. Any valid number is ok and may produce different results.

The output for the first command will be
```
Eigenvalues found! Your files are:
---> upper triangular matrix: "./examples/double_triangularized.mtx";
---> eigenvalues: "./examples/double_eigenvalues.txt".
Thank you for using HMEigenS!
```
whereas for the second
```
Eigenvalues found! Your files are:
---> upper triangular matrix: "./examples/float_triangularized.mtx";
---> eigenvalues: "./examples/float_eigenvalues.txt".
Thank you for using HMEigenS!
```
The following table compares the output of HMEigenS in both release builds with default parameters against that of Wolfram Alpha on the same matrix. The error column holds the absolute value of the eigenvalue computed by Wolfram Alpha minus the one computed by HMEigenS.
| Wolfram Alpha | double | float | error (double) | error (float) |
|---|---|---|---|---|
| 26.08152789482121+24.98325891410046i | 26.08152789482125+24.983258914100425i | 26.081472+24.983244i | 5.8e-14 | 5.8e-05 |
| 30.82383103566332-9.358686403771124i | 30.82383103566332-9.35868640377114i | 30.823757-9.358629i | 1.6e-14 | 9.4e-05 |
| -14.89516834987441-13.95754823485080i | -14.895168349874467-13.957548234850718i | -14.895419-13.957337i | 1.0e-13 | 3.3e-04 |
| -7.574936264578447-1.769428056662268i | -7.574936264578365-1.7694280566622522i | -7.57478-1.769384i | 8.4e-14 | 1.6e-04 |
| -0.3352543160316674+0.1024037811837306i | -0.33525431603167594+0.10240378118334997i | -0.33542675+0.10197397i | 3.8e-13 | 4.6e-04 |
| 0 | -3.1290872871070214e-14+2.763456428815497e-13i | 0.00036266982+0.00013257458i | 2.8e-13 | 3.9e-04 |

To verify the results by Wolfram Alpha either go [here](https://www.wolframalpha.com/input?i=eigenvalues+of+%7B%7B1%2C2%2C3%2C4%2C5%2C6%7D%2C%7B-9%2C-8%2C-7%2C-6%2C-5%2C-4%7D%2C%7B1%2Bi%2C2i%2C3%2C4-5i%2C6.7%2C+8i-9%7D%2C%7B0%2C+0%2C+0%2C0%2C0%2C0%7D%2C+%7B21%2C+22%2C+42i%2C+1000%2C.1%2C+2i%7D%2C%7B22%2C23%2C31%2C30%2C33%2C38%7D%7D) or paste the following input yourself:
```
eigenvalues of {{1,2,3,4,5,6},{-9,-8,-7,-6,-5,-4},{1+i,2i,3,4-5i,6.7, 8i-9},{0, 0, 0,0,0,0}, {21, 22, 42i, 1000,.1, 2i},{22,23,31,30,33,38}}
```
### Exponents
The first line of any `_eigenvalues.txt` file will always say that the values following it must be multiplied by `2^a`, with `a` an integer value. Most of the time that value will be `0`, such as in the example above.

This is due to the fact that even a finite matrix, i.e. one in which both parts (real and imaginary) fit inside the chosen floating-point type and are finite, may still produce values that overflow during the triangularization process, or their Frobenius norm could overflow. To allow the program to work on such matrices, any input is first scaled by a factor `2^(-m)` so that the real or imaginary part with the largest absolute value falls within `[1.; 2.)`.

After the eigenvalues are found (or even if the triangularization fails) the program attempts to scale back the matrix to its original "order of magnitude" by multiplying the entries by `2^m`. Should that be possible the exponent will be `a = 0`, and the values written are the true eigenvalues of the input matrix. Should that not be possible, the exponent will be `a = m`, and the true eigenvalues will be those multiplied by `2^a`.

Should it be that `a != 0` the file `_triangularized.mtx` (or `_failed_partial.mtx` on a failed triangularization) will have a comment after the header stating the same fact.

### Errors
The program reports input reading failures by identifying the first "bad" part of the input file it can. Running the code on a file that has an error, such as the one in `examples/` as
```bash
# The file has a bad entry at its 15th line, which is the 11th entry of the matrix, which would end up in position (5, 2).
# The file also has a bad entry on its 25th line, which will not be reported, as the code stops at the first input error.
./build/release/hmeigens ./examples/bad_mm_example.mtx ./examples/double_bad
```
produces
```
Matrix Market format error: incorrectly formatted entry.
---> Issue: entry number 11 at row 5, column 2.
---> Unable to parse a complex number from "2a2,0".
```
In the event that the matrix is correct, but it cannot be triangularized successfully, such as by running
```bash
# A tolerance of 0. and a couple of reductions without exceptional shifts are not enough to find the eigenvalues.
./build/release/hmeigens ./examples/mm_example.mtx ./examples/double_failure 0. 2 0
```
will produce
```
The triangularization was not successful.
Could not transform the matrix into upper triangular form.
---> Number of eigenvalues found: 0.
---> Number of exceptional shifts executed: 0.
---> The matrix was left in the partially solved state. Similarity was preserved.
The partially triangularized matrix was written at "./examples/double_failure_failed_partial.mtx".
Retrying with a different tolerance or higher limits may give better results.
```
In this case it is better to try with more exceptional shifts, as each one is computed slightly differently and its value is tied to the input parameters, as well as the matrix. You may have simply been unlucky! But if you find a matrix whose eigenvalues truly cannot be found, opening an issue on GitHub about it is truly appreciated! Just please remember to also include the used parameters.

## Status
Current version: 1.0.0.

### Implemented
- Parsing of complex numbers [in various forms](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#parser_formats).
- Square matrix class and multiplication.
- Eigenvalue search.
- Input/Output.

### Planned
- Eigenvectors.
- Italian translation.

## Requirements
- A C++ compiler that supports `C++20`, plus `std::format` and `std::from_chars` for floating-point numbers (the code was developed using GCC 15.2.0 via MinGW-w64 11.0.1).
- [CMake](https://cmake.org/) [3.21](https://cmake.org/cmake/help/v3.21/index.html) or newer (tested with 4.4.0).
- [Ninja](https://ninja-build.org/) (tested with [1.13.2](https://github.com/ninja-build/ninja/releases/tag/v1.13.2)). This is necessary to use the existing presets. If the code is built without them, this is not necessary.
- [Catch2](https://github.com/catchorg/Catch2) [3.15.3](https://github.com/catchorg/Catch2/releases/tag/v3.15.3) (note: fetched automatically via CMake, no previous download required).
- [OPTIONAL] [Doxygen](https://www.doxygen.nl) [1.18.0](https://github.com/doxygen/doxygen/releases/tag/Release_1_18_0) for building the documentation locally. Note that formulas are rendered with [MathJax](https://www.mathjax.org/) 3, so they are only visible with an active internet connection. To render them offline a local copy of MathJax is needed to set `MATHJAX_RELPATH` to.

## Compiling with CMake

### Configuration presets

HMEigenS comes with 10 presets. It is always possible to run
```bash
cmake --list-presets
```
to see all available presets.

### Configuration
HMEigenS can be built in `release` or `debug` mode.

A base configuration with default options can be done by running either one of the following commands
```bash
cmake --preset release
```
```bash
cmake --preset debug
```
by choosing the mode the project is to be built in.

The project can be built by selecting either `double` or `float` as the base floating-point number type. The default build is in `double`, but appending `-f` to any preset switches to the float build, e.g. the two previous commands would be
```bash
cmake --preset release-f
```
```bash
cmake --preset debug-f
```
and would create their own directories in `hmeigens/build/`. There are also other modes that can be selected, each available in both `double` and `float`:
- `release-nt`/`release-nt-f` (`nt` meaning *no tests*) prevents tests from being built;
- `coverage`/`coverage-f` builds in `debug` mode with GCOV coverage (GCC/Clang only);
- `benchmark`/`benchmark-f` builds the benchmarks, but not the tests.

### Building and Testing
Once a configuration is performed successfully, it can be built as
```bash
# Name of the configured preset: release.
cmake --build --preset release 
```
while tests can be run, if built, using `ctest` as
```bash
# Name of the built preset: release.
ctest --preset release
```
Note that:
- some tests are platform dependent, as they can only be performed on 32-bit architectures (or any other in which `std::size_t` has fewer digits than `std::uintmax_t`);
- some tests are build dependent, as they can only be performed in debug mode.

### Without presets
Should presets not be used, it is also possible to run CMake without them. These are all the available options:
- `CMAKE_BUILD_TYPE` (no default);
- [`HMEIGENS_SCALAR`](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#scalar_types) (default: `double`) can be either `double` or `float`, and changes the selected floating-point type;
- `HMEIGENS_BUILD_TESTS` (default: `ON`) enables testing;
- `HMEIGENS_BUILD_BENCHMARKS` (default: `OFF`) enables benchmarks (this is only meaningful in release mode);
- `HMEIGENS_COVERAGE` (default: `OFF`, GCC/Clang only) enables coverage (this is only meaningful in debug mode);
- [`HMEIGENS_HYPOT_ULPS`](https://dzegheim.github.io/hmeigens/tolerances_8hpp.html#hypot_ulps) (default: `2`) is a parameter that increases tolerance for tests on the computation of a matrix norm. It is recommended to check the documentation before changing this value.

```bash
# This builds the release project with float as the selected scalar type.
cmake -S . -B build/manual -G Ninja -DCMAKE_BUILD_TYPE=Release -DHMEIGENS_SCALAR=float
cmake --build build/manual
ctest --test-dir build/manual --output-on-failure
```

The previous example assumes a single-configuration generator. For multi-configuration ones (like Visual Studio) use `--config Release|Debug` when building and `-C Release|Debug` when running tests.

### Benchmarks
Benchmarks are performed with Catch2, except for two standalone programs that measure the solver.

The available Catch2 benchmarks are (by Catch2 tag):
- `complex_mult` to bench the standard `operator*` from `<complex>` versus an explicit multiplication at matrix sizes `10`, `50`, and `200`;
- `matrix_mult` to bench three different approaches to matrix multiplication at matrix sizes `10`, `50`, and `200`;
- `matrix_mult_l` (hidden) same as before, but with size `1000`;
- `matrix_mult_xl` (hidden) same as before, but with size `2000`.

Below is an example of usage for some benchmarks in this project.
```bash
# Configure and build.
# This is the standard double build. To build in float use benchmark-f.
cmake --preset benchmark
cmake --build --preset benchmark
# Go in the benchmark folder.
cd ./build/benchmark/benchmarks/
# See all non-hidden benchmarks.
./hmeigens_benchmarks --list-tests
# See all available benchmarks.
./hmeigens_benchmarks --list-tests "[benchmark]"
# Run all non-hidden benchmarks.
# Note: by default Catch2 has --benchmark-samples 100.
./hmeigens_benchmarks
# Run a specific one, e.g. the matrix multiplication one.
# It is also possible to change the number of samples, e.g. 200.
./hmeigens_benchmarks "[matrix_mult]" --benchmark-samples 200
# Run a hidden case.
# It is not recommended to use a large number of samples here.
# These executions are long and hidden for a reason.
./hmeigens_benchmarks "[matrix_mult_xl]" --benchmark-samples 20
```

The benchmark preset also builds two standalone programs in the same folder, which take no arguments and print their results as tables to standard output. They are:
- `hmeigens_tolerance_k` builds random normal matrices and finds their eigenvalues with various values of `HMEIGENS_TOLERANCE_K`. It then prints the worst eigenvalue error and the time spent in the solver for each. It was used to choose the current value of `0.01`;
- `hmeigens_precision` prints the worst eigenvalue error on randomly built normal, non-normal and defective matrices (see [Precision](#precision)).

```bash
# Assuming to already be in the benchmark folder.
# If not run:
# cd ./build/benchmark/benchmarks/
./hmeigens_tolerance_k
./hmeigens_precision
```
Note that all the benchmarks have fixed random seeds.

### Coverage
Coverage is performed with gcov. It is included in GCC by default, and is available in Clang with `llvm-cov gcov`.
Below is an example of usage.
```bash
# Configure and build.
# This is the standard double build. To build in float use coverage-f.
cmake --preset coverage
cmake --build --preset coverage
# Run the tests.
ctest --preset coverage
```
Coverage files can be found in `./build/coverage/CMakeFiles/hmeigens_core.dir/` and from there by following the structure of the repository, so by default in `src/hmeigens` and `src/hmeigens/detail`.

Note that coverage is additive, so if the `.gcda` files are already present and the tests are run again, the amount of times each line was run will not reset but increase from where it was already. Simply delete them to reset the count.

## Precision

The error on the eigenvalues (measured with `benchmarks/precision_bench.cpp`) is absolute, and depends on the norm of the matrix, not on the individual eigenvalues.

Since all transformations performed by HMEigenS are unitary, the theory, as shown in *Matrix Computations* (Golub & Van Loan, 4th edition, 2013), says that the given eigenvalues are exact for a matrix that is *close* to the input. The [tolerance](https://dzegheim.github.io/hmeigens/namespacehmeigens.html#tolerance) used for the deflation is based on this precision as well, and describes it a bit more in detail. Here *close* means that it is within a *small* multiple of `hmeigens::epsilon` times the norm of the matrix.

The problem is that the eigenvalues have no fixed bound on their error for general matrices (as they depend on the matrix itself), as how *close* the matrix is to the input does not translate to how *close* the eigenvalues of the two matrices are in the same way. This is also particularly evident for eigenvalues with a multiplicity higher than 1 in defective matrices, or that are small in modulus relative to the Frobenius norm of the matrix.

The program `precision_bench.cpp` builds matrices from known eigenvalues in three classes. Both builds are precise on normal matrices, the best behaved that exist.

On non-normal matrices the `double` build is (expectedly) more precise, but precision falls as the size grows, spanning several orders of magnitude. The defective matrices look more stable, but that is just a matter of how the code builds them. They are diagonal save for a Jordan block (2x2), which means the repeated eigenvalue deviates by about the square root of `hmeigens::epsilon`, and the others keep the same precision as the normal matrices.

The `float` build gives the same trends, but with less precision overall, given its type has fewer significant digits.

In double one can reliably expect 14 correct digits relative to the norm of the matrix for normals, and fewer on non-normal ones (down to a couple at size `100`). Eigenvalues with a multiplicity higher than 1 in defeective matrices are less precise and have about 8 correct digits. In `float` the correct digits start from 6 and fall to a couple for large generic matrices, and the precision of the repeated eigenvalues in a defective matrix is not more than 4 digits.

- `double` (`hmeigens::epsilon = 2.2e-16`, `sqrt(hmeigens::epsilon) = 1.5e-8`):

| n | normal | non-normal | defective |
|---|---|---|---|
| 4 | 7.86e-16 | 5.23e-16 | 1.11e-08 |
| 10 | 1.06e-15 | 4.00e-14 | 4.69e-09 |
| 20 | 9.33e-16 | 1.01e-12 | 6.86e-09 |
| 50 | 1.75e-15 | 1.27e-06 | 1.55e-09 |
| 100 | 4.45e-15 | 1.06e-02 | 1.99e-08 |
| 200 | 5.43e-15 | 6.07e-03 | 7.09e-09 |

- `float` (`hmeigens::epsilon = 1.2e-7`, `sqrt(hmeigens::epsilon) = 3.5e-4`):

| n | normal | non-normal | defective |
|---|---|---|---|
| 4 | 2.72e-07 | 4.26e-07 | 2.55e-04 |
| 10 | 2.99e-07 | 4.26e-05 | 1.57e-04 |
| 20 | 5.44e-07 | 6.68e-04 | 6.74e-05 |
| 50 | 7.06e-07 | 3.51e-02 | 4.09e-04 |
| 100 | 1.08e-06 | 1.40e-02 | 2.86e-04 |
| 200 | 1.51e-06 | 1.02e-02 | 1.87e-04 |

Note that these tables have the worst error found, computed as the absolute value of the exact eigenvalue minus the found one, relative to the Frobenius norm of the matrix. The matrices are randomized, but the seed is fixed, so the same build of the program can be re-run always producing the same output.

To run the check yourself see [Benchmarks](#benchmarks).

## Platforms
[![CI-Windows](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-windows.yml/badge.svg)](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-windows.yml)
[![CI-Linux](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-linux.yml/badge.svg)](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-linux.yml)
[![CI-macOS](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-macos.yml/badge.svg)](https://github.com/Dzegheim/hmeigens/actions/workflows/ci-macos.yml)

In addition to the setup already listed in *Requirements*, the codebase is built, run, and tested on all the systems listed in the workflow files.

The four main presets (`release`, `debug`, `release-f`, `debug-f`) are run on each major family of OSs. The table below lists the tested combinations. For more details check the files. OSs with a * below only run `release` and `debug-f`.

| **Operating System** | **Architecture(s)** | **Compiler(s)** | **Notes** |
|---|---|---|---|
| **Ubuntu** | | | |
| Ubuntu 24.04 | x86-64 | GCC 13, 14; Clang 17, 18 | |
| Ubuntu 24.04 | x86 (`-m32`) | GCC 14 | Build is 32-bit. |
| Ubuntu 26.04 | x86-64 | GCC 15; Clang 22 | |
| Ubuntu 26.04 | ARM64 | GCC 15 | |
| **Other Linux** | | | |
| Debian 13* | x86-64 | GCC 14 | Container, not native. |
| Fedora 44* | x86-64 | GCC 16 | Container, not native. |
| Alpine 3.24* | x86-64 | GCC 15 | Container, not native. Uses `musl` C library. |
| **Windows Server** | | | |
| Windows Server 2022 | x64, x86 | MSVC (VS 2022) | The x86 build is 32-bit. |
| Windows Server 2025 | x64, x86 | MSVC (VS 2026) | The x86 build is 32-bit. |
| Windows Server 2025 | x64 | clang-cl (default) | Default preinstalled clang-cl version. |
| Windows Server 2025, MSYS2 UCRT64 | x64 | GCC `latest` | Due to MSYS2, GCC is `latest`. |
| Windows Server 2025, MSYS2 CLANG64 | x64 | Clang `latest` | Uses `libc++`. Due to MSYS2, Clang is `latest`. |
| Windows Server 2025, MSYS2 MINGW32 | x86 | GCC `latest` | Due to MSYS2, GCC is `latest`. Build is 32-bit. |
| **Windows 11** | | | |
| Windows 11 | ARM64 | MSVC (VS 2026) |  |
| **macOS** | | | |
| macOS 15 | ARM64 | GCC 15 | |
| macOS 26 | ARM64 | Apple Clang (default) | Default preinstalled Apple Clang version. |
| macOS 26 | x86-64 | Apple Clang (default) | Default preinstalled Apple Clang version. |

Note that the major version is fixed where possible or convenient. Minor versions may vary between runs.

## A Personal Note
This code is developed as a project for a university exam. It is also an excuse for picking C++ back up and catching up on some more modern programming concepts (such as `<concepts>`, if you excuse the joke).
The original version of this code was developed in C++14 for an introductory C++ course in 2017/2018. This is a modernised and improved version that introduces:
- code split in various files, rather than a single monolith;
- testing (the original had none);
- version control (the original had `(n)` stapled to the file name once an update was *big enough*);
- fixes for several uncaught bugs and unoptimized portions.

While there may be some parts of this project that look over-engineered (see the aforementioned `<concepts>`), this was a deliberate choice made to try and use more advanced parts of C++20.

## AI Usage Disclosure
This project's development was aided with the use of generative AI, in particular Claude *Opus 5* and *Opus 5.5*. AI was used for the following:
- mutation testing;
- grammar and spelling review;
- formatting the input for the tests (e.g. writing variations of the same matrix with small alterations, or copying multiple times the testing assertions for the correctness of the exceptions' error messages);
- reviewing clarity of the description of the theory (i.e. comparing my explanations to those available in literature, to see if some critical parts were missing);
- helping with fixing CMake issues (can you blame me?);
- helping with fixing `CMakePresets.json`;
- helping with understanding the harder parts of the theory;
- getting examples of advanced C++ concepts.

Almost everything in this project was written by me. AI was used to write the following files:
- the `.yml` scripts for CI (the comments are mine);
- `benchmarks/known_eigenvalues.hpp`;
- `benchmarks/precision_bench.cpp`;
- `benchmarks/tolerance_k_bench.cpp`.

The last three files in particular were written by *Claude Code Opus 5.5*. The files have been extensively reviewed before they were added to the repository. Their results are used and documented in the appropriate sections above.

Every other line of code and comment (Doxygen included) was written by me and then only reviewed by *Opus 5* and *Opus 5.5*.

## References
The current version of this code is based on the algorithm described in *Matrix Computations* (Golub & Van Loan, 4th edition, 2013). The documentation of the functions cites chapters and sections.

The original reference for this code was *Autovalori* (G. Servizi).

The Matrix Market format parser follows the reference laid out [here](https://math.nist.gov/MatrixMarket/mmio/c/mmio.c).

## Changelog
See [the changelog](CHANGELOG.md).

## License and Attribution
This code is released under the [GNU Affero General Public License v3.0](LICENSE).
