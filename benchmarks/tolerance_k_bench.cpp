// -------------- IMPORTANT -------------- //
// This file was written by Claude Opus 5.5.
// It was extensively reviewed before any of it was used or included in this project.
// The structure of the code was kept as similar to the one of the library as possible.
// Claude also kind of adopted some of my idiosyncrasies when writing comments, like my (I admit somewhat excessive) usage of "i.e.".
// --------------------------------------- //
// This benchmark exists to choose HMEIGENS_TOLERANCE_K.
// The solver deflates when a subdiagonal element drops below the tolerance K*n^2*norm(M)*epsilon (see hmeigens::detail::getTolerance).
// A larger K deflates earlier: fewer QR steps, but larger errors on the eigenvalues.
// K = 0 only deflates exact zeros, i.e. it keeps iterating until the subdiagonal underflows: it is the slowest, and the extra steps add rounding errors instead of removing them.
// For each size n and each K, the benchmark solves the same 5 random normal matrices with known eigenvalues (see known_eigenvalues.hpp) and prints two tables:
// 1. the worst eigenvalue error, in units of epsilon*norm(M) ("X" counts the matrices where the solver threw);
// 2. the total time spent in the solver, in milliseconds.
// How to read it: the best K is the largest one whose errors stay as small as those of the smaller K (to its right), in both double and float.
// K is changed through the tolerance factor of hmeigens::findEigenvaluesInPlace (tolerance = HMEIGENS_TOLERANCE_K*factor), so nothing needs to be recompiled.
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/eigenvalues_solver.hpp"

#include "known_eigenvalues.hpp"

#include <array>
#include <chrono>        // For std::chrono::steady_clock, std::chrono::duration
#include <cstddef>       // For std::size_t
#include <exception>     // For std::exception
#include <format>
#include <iostream>      // For std::cout
#include <random>
#include <string>

constexpr std::array<std::size_t, 6> sizes{4, 10, 20, 50, 100, 200};
constexpr std::array<hmeigens::Scalar, 7> factors{
    HMEIGENS_MAKE_SCALAR(100.), HMEIGENS_MAKE_SCALAR(10.), HMEIGENS_MAKE_SCALAR(1.), HMEIGENS_MAKE_SCALAR(0.1),
    HMEIGENS_MAKE_SCALAR(0.01), HMEIGENS_MAKE_SCALAR(1e-4), HMEIGENS_MAKE_SCALAR(0.)
};
constexpr int repetitions = 5;

// The result of one size and one K, over all repetitions.
struct Cell {
    hmeigens::Scalar worstError{};
    int failures{};
    double milliseconds{};
};

// This function solves the same `repetitions` matrices of the given size with the given tolerance factor.
// The seed depends only on the size and the repetition, so every K sees exactly the same matrices.
Cell measure(const std::size_t size, const hmeigens::Scalar factor) {
    Cell cell;
    for (int repetition = 0; repetition < repetitions; ++repetition) {
        std::mt19937_64 rng{1000 * size + static_cast<std::size_t>(repetition)};
        const hmeigens::SquareMatrix diagonal = hmeigens::benchmark::randomDiagonal(size, rng);
        hmeigens::SquareMatrix matrix = hmeigens::benchmark::hideInReflection(diagonal, rng);
        const hmeigens::Scalar norm = matrix.norm();
        hmeigens::Eigenvalues eigenvalues;
        const auto start = std::chrono::steady_clock::now();
        try {
            hmeigens::findEigenvaluesInPlace(matrix, eigenvalues, factor);
        }
        catch (const std::exception&) {
            ++cell.failures;
            continue;
        }
        cell.milliseconds += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        const hmeigens::Scalar error = hmeigens::benchmark::worstError(diagonal.diagonal(), eigenvalues) / (hmeigens::epsilon * norm);
        if (error > cell.worstError) {
            cell.worstError = error;
        }
    }
    return cell;
}

int main() {
    std::array<std::array<Cell, factors.size()>, sizes.size()> table;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        for (std::size_t j = 0; j < factors.size(); ++j) {
            table[i][j] = measure(sizes[i], factors[j]);
        }
    }

    // The header line, shared by both tables.
    std::string header = std::format("{0:>5}", "n");
    for (const auto factor : factors) {
        header += std::format("{0:>11}", std::format("K={0:.3g}", hmeigens::toleranceK * factor));
    }
    header += "\n";

    std::cout << std::format("Scalar: {0}. Matrices per cell: {1}.\n\n", hmeigens::scalarType, repetitions);
    std::cout << "1. Worst eigenvalue error / (epsilon*norm(M)):\n" << header;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        std::cout << std::format("{0:>5}", sizes[i]);
        for (const auto& cell : table[i]) {
            std::cout << (cell.failures == 0 ? std::format("{0:>11.3g}", cell.worstError) : std::format("{0:>11}", std::format("{0}X", cell.failures)));
        }
        std::cout << "\n";
    }

    std::cout << "\n2. Time in the solver (ms, all matrices):\n" << header;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        std::cout << std::format("{0:>5}", sizes[i]);
        for (const auto& cell : table[i]) {
            std::cout << std::format("{0:>11.3g}", cell.milliseconds);
        }
        std::cout << "\n";
    }
    return 0;
}
