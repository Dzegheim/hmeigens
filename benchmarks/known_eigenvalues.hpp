// -------------- IMPORTANT -------------- //
// This file was written by Claude Opus 5.5.
// It was extensively reviewed before any of it was used or included in this project.
// The structure of the code was kept as similar to the one of the library as possible.
// Claude also kind of adopted some of my idiosyncrasies when writing comments, like my (I admit somewhat excessive) usage of "i.e.".
// --------------------------------------- //
// Header-only helpers for the benchmarks that need matrices with known eigenvalues.
// Contents:
// - hmeigens::benchmark::randomDiagonal;
// - hmeigens::benchmark::hideInReflection;
// - hmeigens::benchmark::worstError.
#ifndef HMEIGENS_KNOWN_EIGENVALUES_HPP
#define HMEIGENS_KNOWN_EIGENVALUES_HPP

#include "hmeigens/scalar.hpp"
#include "hmeigens/square_matrix.hpp"
#include "hmeigens/eigenvalues_solver.hpp"

#include <algorithm>     // For std::min_element, std::max
#include <cmath>         // For std::ldexp
#include <complex>       // For std::abs, std::conj, std::norm
#include <cstddef>       // For std::size_t
#include <random>

namespace hmeigens::benchmark {
    // This helper returns a diagonal matrix with random complex entries (real and imaginary parts are standard normal). Its eigenvalues are its diagonal.
    [[nodiscard]] SquareMatrix randomDiagonal(std::size_t size, std::mt19937_64& rng);

    // This helper returns Q*T*Q, where Q = I - 2*v*v^H/(v^H*v) is a Householder reflector built from a random vector v.
    // Q is unitary and Hermitian, so Q^-1 = Q and the result is similar to T: if T is upper triangular, its diagonal holds the eigenvalues of the result.
    // The similarity is unitary, so the result is exactly as normal (or non-normal) as T.
    // NOTE: Q*T*Q is computed in floating point, so the result carries a small error of its own (about epsilon*norm(T)).
    [[nodiscard]] SquareMatrix hideInReflection(const SquareMatrix& triangular, std::mt19937_64& rng);

    // This helper returns the largest |exact - found| among all eigenvalues, after multiplying the found ones by 2^exponent.
    // Each found eigenvalue is paired with the nearest exact one that is still unpaired. This greedy pairing is reliable when the errors are small compared to the distances between eigenvalues.
    [[nodiscard]] Scalar worstError(SquareMatrix::Container exact, const Eigenvalues& found);
}

/* ----------------------------- */
/* -------- Definitions -------- */
/* ----------------------------- */
//
// All functions are fully documented at their declarations.
//
inline hmeigens::SquareMatrix hmeigens::benchmark::randomDiagonal(std::size_t size, std::mt19937_64& rng) {
    std::normal_distribution<hmeigens::Scalar> dist;
    hmeigens::SquareMatrix matrix{size};
    for (std::size_t i = 0; i < size; ++i) {
        matrix(i, i) = hmeigens::Complex{dist(rng), dist(rng)};
    }
    return matrix;
}

inline hmeigens::SquareMatrix hmeigens::benchmark::hideInReflection(const hmeigens::SquareMatrix& triangular, std::mt19937_64& rng) {
    const std::size_t size = triangular.size();
    std::normal_distribution<hmeigens::Scalar> dist;
    hmeigens::SquareMatrix::Container v(size);
    hmeigens::Scalar squaredNorm{};
    for (auto& element : v) {
        element = hmeigens::Complex{dist(rng), dist(rng)};
        squaredNorm += std::norm(element);
    }
    hmeigens::SquareMatrix reflector = hmeigens::SquareMatrix::identity(size);
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t col = 0; col < size; ++col) {
            reflector(row, col) -= HMEIGENS_MAKE_SCALAR(2.) * v[row] * std::conj(v[col]) / squaredNorm;
        }
    }
    return reflector * triangular * reflector;
}

inline hmeigens::Scalar hmeigens::benchmark::worstError(hmeigens::SquareMatrix::Container exact, const hmeigens::Eigenvalues& found) {
    hmeigens::Scalar worst{};
    for (const auto& value : found.values) {
        const hmeigens::Complex rescaled = value * std::ldexp(HMEIGENS_MAKE_SCALAR(1.), found.exponent);
        const auto nearest = std::min_element(exact.begin(), exact.end(), [&rescaled](const hmeigens::Complex& first, const hmeigens::Complex& second) {
            return std::abs(first - rescaled) < std::abs(second - rescaled);
        });
        worst = std::max(worst, std::abs(*nearest - rescaled));
        exact.erase(nearest);
    }
    return worst;
}

#endif
