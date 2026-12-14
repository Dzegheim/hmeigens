// -------------- IMPORTANT -------------- //
// This file was written by Claude Opus 5.5.
// It was extensively reviewed before any of it was used or included in this project.
// The structure of the code was kept as similar to the one of the library as possible.
// Claude also kind of adopted some of my idiosyncrasies when writing comments, like my (I admit somewhat excessive) usage of "i.e.".
// --------------------------------------- //
// This benchmark measures how precise the eigenvalues are, with the default settings of hmeigens::findEigenvaluesInPlace.
// For each size n it builds 5 random matrices with known eigenvalues for each of three kinds (see known_eigenvalues.hpp), and prints the worst error relative to the matrix, |exact - found| / norm(M):
// - normal: a diagonal matrix in disguise. The error on the eigenvalues is about as small as the rounding errors of the solver (a small multiple of epsilon);
// - non-normal: a random upper triangular matrix in disguise. Its eigenvalues are ill-conditioned, i.e. tiny rounding errors move them a lot: their condition numbers grow exponentially with n (about 1e3 at n = 10, 1e11 at n = 50), so this column measures the matrix more than the solver;
// - defective: a diagonal matrix in disguise, except for one 2x2 Jordan block. Its double eigenvalue splits by about sqrt(epsilon), which no backward stable solver can avoid.
// How to read it: compare each column with epsilon and sqrt(epsilon), printed on top.
// NOTE: the solver runs with the default tolerance, so the normal column depends on HMEIGENS_TOLERANCE_K: run this after choosing K (see tolerance_k_bench.cpp).
#include "hmeigens/scalar.hpp"
#include "hmeigens/constants.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/eigenvalues_solver.hpp"

#include "known_eigenvalues.hpp"

#include <array>
#include <cmath>         // For std::sqrt
#include <cstddef>       // For std::size_t
#include <exception>     // For std::exception
#include <format>
#include <iostream>      // For std::cout
#include <random>
#include <string>

constexpr std::array<std::size_t, 6> sizes{4, 10, 20, 50, 100, 200};
constexpr int repetitions = 5;

// The three kinds of matrix T that get disguised as Q*T*Q. The eigenvalues are always the diagonal of T.
enum class Kind { normal, nonNormal, defective };

// This function returns T for the given kind.
hmeigens::SquareMatrix makeTriangular(const Kind kind, const std::size_t size, std::mt19937_64& rng) {
    hmeigens::SquareMatrix triangular = hmeigens::benchmark::randomDiagonal(size, rng);
    if (kind == Kind::nonNormal) {
        // Random entries above the diagonal.
        std::normal_distribution<hmeigens::Scalar> dist;
        for (std::size_t row = 0; row < size; ++row) {
            for (std::size_t col = row + 1; col < size; ++col) {
                triangular(row, col) = hmeigens::Complex{dist(rng), dist(rng)};
            }
        }
    }
    else if (kind == Kind::defective) {
        // The Jordan block [[l, 1], [0, l]] in the top left corner.
        triangular(1, 1) = triangular(0, 0);
        triangular(0, 1) = hmeigens::Complex{HMEIGENS_MAKE_SCALAR(1.)};
    }
    return triangular;
}

// This function returns the worst |exact - found| / norm(M) over `repetitions` matrices of one kind and one size, or -1 if the solver threw.
hmeigens::Scalar measure(const Kind kind, const std::size_t size) {
    hmeigens::Scalar worst{};
    for (int repetition = 0; repetition < repetitions; ++repetition) {
        std::mt19937_64 rng{1000 * size + static_cast<std::size_t>(repetition)};
        const hmeigens::SquareMatrix triangular = makeTriangular(kind, size, rng);
        hmeigens::SquareMatrix matrix = hmeigens::benchmark::hideInReflection(triangular, rng);
        const hmeigens::Scalar norm = matrix.norm();
        hmeigens::Eigenvalues eigenvalues;
        try {
            hmeigens::findEigenvaluesInPlace(matrix, eigenvalues);
        }
        catch (const std::exception&) {
            return HMEIGENS_MAKE_SCALAR(-1.);
        }
        const hmeigens::Scalar error = hmeigens::benchmark::worstError(triangular.diagonal(), eigenvalues) / norm;
        if (error > worst) {
            worst = error;
        }
    }
    return worst;
}

int main() {
    std::cout << std::format("Scalar: {0}. Matrices per cell: {1}.\n", hmeigens::scalarType, repetitions);
    std::cout << std::format("epsilon = {0:.3g}, sqrt(epsilon) = {1:.3g}.\n\n", hmeigens::epsilon, std::sqrt(hmeigens::epsilon));
    std::cout << "Worst |exact - found| / norm(M) (X = the solver threw):\n";
    std::cout << std::format("{0:>5}{1:>13}{2:>13}{3:>13}\n", "n", "normal", "non-normal", "defective");
    for (const auto size : sizes) {
        std::cout << std::format("{0:>5}", size);
        for (const auto kind : {Kind::normal, Kind::nonNormal, Kind::defective}) {
            const hmeigens::Scalar error = measure(kind, size);
            std::cout << (error < hmeigens::Scalar{} ? std::format("{0:>13}", "X") : std::format("{0:>13.3g}", error));
        }
        std::cout << "\n";
    }
    return 0;
}
