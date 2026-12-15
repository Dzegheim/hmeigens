/* ----------------------------- */
/* -------- READ ME!!! --------- */
/* ----------------------------- */
// This is HMEigenS, a command-line program that finds the eigenvalues of a complex square matrix.
// Usage: hmeigens <input file> <output> [<tolerance factor> <stall limit> <attempts limit>].
// Running the program without arguments prints more details and input examples.
// A more detailed version of the usage can be found in the README.md that should be shipped with this code.
// The program uses Householder reflections and shifted QR steps with Givens rotations.
// Steps:
// 1. reads the matrix and validates the input with hmeigens::readMatrix;
// 2. verifies the finiteness of the entries with hmeigens::isFinite;
// 3. transforms the matrix into an upper triangular matrix that is similar to the input one (up to a factor of 2^m, see below) with hmeigens::findEigenvaluesInPlace;
// 4. creates two files, one holding the matrix in upper triangular form, and one holding the eigenvalues with hmeigens::writeMatrix and hmeigens::writeEigenvalues;
// 5. returns EXIT_SUCCESS.
// NOTE: The triangularization process happens on a scaled matrix, i.e. the input is transformed so that the largest real or imaginary part among its entries has its absolute value in [1.; 2.). After the eigenvalues are found the program attempts to scale the matrix back to its original "order of magnitude", but if a matrix's elements would overflow after the triangularization it instead writes the scaled version and the exponent m such that its elements (and thus its eigenvalues) multiplied by 2^m are the correct ones.
// Every failure prints to std::cerr and returns EXIT_FAILURE.
// If the triangularization fails, the program attempts to write the partially solved matrix to a file in the given output path.
// Enjoy!
#include "hmeigens/scalar.hpp"
#include "hmeigens/argparse.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/predicates.hpp"
#include "hmeigens/eigenvalues_solver.hpp"
#include "hmeigens/matrix_io.hpp"

#include <cstdlib>      // For EXIT_SUCCESS, EXIT_FAILURE

#include <exception>    // For std::exception
#include <stdexcept>    // For std::runtime_error

#include <fstream>      // For std::ifstream, std::ofstream
#include <iostream>     // For std::cerr, std::cout
#include <filesystem>   // For std::filesystem::path, std::filesystem::is_directory

#include <cstdint>        // For std::uint64_t

#include <format>
#include <string>
#include <string_view>

constexpr std::string_view usage{"Welcome to HMEigenS!\nThis program finds the eigenvalues of complex matrices.\nFor an in-depth explanation see https://dzegheim.github.io/hmeigens and the README that is shipped with this code.\nUsage (arguments in square brackets are optional, but if one is given, all must be given): {0} <input file> <output> [<tolerance factor> <stall limit> <attempts limit>]\n---> <input file>: path to an input file in either accepted format.\n---> <output>: either a path to an output folder or to an output file. On success, if a folder is given the program will create the two new files \"<input file without extension>_triangularized.mtx\" holding the triangularized matrix in Matrix Market format and \"<input file without extension>_eigenvalues.txt\" holding the exponent on the first line and then one eigenvalue in algebraic form per subsequent line. If an output file is given the program will create the same two files with the output's name (again, without its extension) instead. If the triangularization fails, the partially triangularized matrix is written with the suffix \"_failed_partial.mtx\" instead, and no \"_eigenvalues.txt\" is created.\n---> <tolerance factor>: a floating-point value to override the default value (1.) passed to the eigenvalue solver if the default tolerance is either too tight or too loose (see hmeigens::makeUpperTriangularInPlace for more details, it is recommended to avoid passing 0.);\n---> <stall limit>: an unsigned integer that overrides the default maximum number (10) of Wilkinson shifts attempted before an exceptional shift (see hmeigens::makeUpperTriangularInPlace for more details, it must NOT be 0);\n---> <attempts limit>: an unsigned integer that overrides the default maximum number (5) of exceptional shifts attempted before giving up (see hmeigens::makeUpperTriangularInPlace for more details).\nA matrix can be written in any of these formats:\n- plain, i.e. one row per line with entries separated by whitespace (see hmeigens::parseComplex for the accepted forms of a complex number) IN ROW-MAJOR ORDER;\n- Matrix Market, i.e. a header in the form \"%%MatrixMarket matrix array complex general\" (or \"real\"), then the size, then the entries IN COLUMN-MAJOR ORDER.\nExamples that describe the matrix [[(1; 1), (2; -1)], [(3; 0), (4; -4)]]:\n- plain:\n1+i 2-i\n3 4,-4\n- Matrix Market:\n%%MatrixMarket matrix array complex general\n2 2\n1 1\n3 0\n2 -1\n4 -4\nThank you for using HMEigenS!\n"};
constexpr std::string_view inError{"Could not open the input file \"{0}\".\n"};
constexpr std::string_view finiteError{"Invalid matrix: entries are not finite.\n"};
constexpr std::string_view outError{"Could not open the output file \"{0}\".\n"};
constexpr std::string_view outErrorFailedTri{"The triangularization was not successful. While attempting to write the partial matrix, another error occurred.\n---> Could not open the output file \"{0}\".\n"};
constexpr std::string_view failedTri{"The triangularization was not successful.\n{0}\nThe partially triangularized matrix was written at \"{1}\".\nRetrying with a different tolerance or higher limits may give better results.\n"};
constexpr std::string_view outWriteErrorFailedTri{"The triangularization was not successful. While attempting to write the partial matrix, another error occurred.\n---> Could not write to the output file \"{0}\".\n"};
constexpr std::string_view outWriteError{"Could not write to the output file \"{0}\".\n"};
constexpr std::string_view success{"Eigenvalues found! Your files are:\n---> upper triangular matrix: \"{0}\";\n---> eigenvalues: \"{1}\".\nThank you for using HMEigenS!\n"};


int main(int argc, char* argv[]) {
    /* ----------------------------- */
    /* ----------- Usage ----------- */
    /* ----------------------------- */
    if (argc != 3 and argc != 6) {
        std::cerr << std::format(usage, argv[0]);
        return EXIT_FAILURE;
    }
    try {
        /* ----------------------------- */
        /* ----------- Input ----------- */
        /* ----------------------------- */
        const std::filesystem::path inputPath{argv[1]};
        std::ifstream input{inputPath};
        if (not input) {
            std::cerr << std::format(inError, inputPath.string());
            return EXIT_FAILURE;
        }
        /* ----------------------------- */
        /* ----------- Output ---------- */
        /* ------- Path creation ------- */
        /* ----------------------------- */
        // The output path is built here, so that there is some place to write to if the triangularization fails.
        std::filesystem::path outputPath{argv[2]};
        if (std::filesystem::is_directory(outputPath)) {
            outputPath /= inputPath.stem();
        }
        else {
            outputPath.replace_extension();
        }
        /* ----------------------------- */
        /* ----- Eigenvalue search ----- */
        /* --- and triangularization --- */
        /* ----------------------------- */
        hmeigens::SquareMatrix matrix = hmeigens::readMatrix(input);
        if (not hmeigens::isFinite(matrix)) {
            std::cerr << finiteError;
            return EXIT_FAILURE;
        }
        hmeigens::Eigenvalues eigenvalues;
        try{
            if (argc == 3) {
                hmeigens::findEigenvaluesInPlace(matrix, eigenvalues);
            }
            else {
                const hmeigens::Scalar toleranceFactor = hmeigens::parseTolerance(argv[3]);
                const std::uint64_t stallLimit = hmeigens::parseLimit(argv[4], "stall limit");
                const std::uint64_t attemptsLimit = hmeigens::parseLimit(argv[5], "attempts limit");
                hmeigens::findEigenvaluesInPlace(matrix, eigenvalues, toleranceFactor, stallLimit, attemptsLimit);
            }
        }
        // If triangularization fails the solver throws this, anything else is handled later.
        catch (const std::runtime_error& error) {
            /* ----------------------------- */
            /* ----------- Output ---------- */
            /* ---------- Failure ---------- */
            /* ----------------------------- */
            std::filesystem::path matrixErrPath = outputPath;
            matrixErrPath += "_failed_partial.mtx";
            std::ofstream matrixErrOutput{matrixErrPath};
            if (not matrixErrOutput) {
                std::cerr << std::format(outErrorFailedTri, matrixErrPath.string());
                return EXIT_FAILURE;
            }
            hmeigens::writeMatrix(matrixErrOutput, matrix, eigenvalues.exponent);
            matrixErrOutput.close();
            if (not matrixErrOutput) {
                std::cerr << std::format(outWriteErrorFailedTri, matrixErrPath.string());
                return EXIT_FAILURE;
            }
            std::cerr << std::format(failedTri, error.what(), matrixErrPath.string());
            return EXIT_FAILURE;
        }
        /* ----------------------------- */
        /* ----------- Output ---------- */
        /* ---------- Success ---------- */
        /* ----------------------------- */
        std::filesystem::path matrixOutPath = outputPath;
        matrixOutPath += "_triangularized.mtx";
        std::filesystem::path eigenvaluesOutPath = outputPath;
        eigenvaluesOutPath += "_eigenvalues.txt";
        std::ofstream matrixOutput{matrixOutPath};
        if (not matrixOutput) {
            std::cerr << std::format(outError, matrixOutPath.string());
            return EXIT_FAILURE;
        }
        std::ofstream eigenvaluesOutput{eigenvaluesOutPath};
        if (not eigenvaluesOutput) {
            std::cerr << std::format(outError, eigenvaluesOutPath.string());
            return EXIT_FAILURE;
        }
        hmeigens::writeMatrix(matrixOutput, matrix, eigenvalues.exponent);
        matrixOutput.close();
        if (not matrixOutput) {
            std::cerr << std::format(outWriteError, matrixOutPath.string());
            return EXIT_FAILURE;
        }
        hmeigens::writeEigenvalues(eigenvaluesOutput, eigenvalues);
        eigenvaluesOutput.close();
        if (not eigenvaluesOutput) {
            std::cerr << std::format(outWriteError, eigenvaluesOutPath.string());
            return EXIT_FAILURE;
        }
        /* ----------------------------- */
        /* ---------- Success ---------- */
        /* ----------------------------- */
        std::cout << std::format(success, matrixOutPath.string(), eigenvaluesOutPath.string());
        return EXIT_SUCCESS;
    }
    /* ----------------------------- */
    /* ----------- Errors ---------- */
    /* ----------------------------- */
    catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return EXIT_FAILURE;
    }
}
