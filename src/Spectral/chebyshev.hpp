#ifndef CHEBYSHEV_HPP
#define CHEBYSHEV_HPP

#include <gsl/gsl_chebyshev.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_linalg.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace spectral {

using RealMatrix = std::vector<std::vector<double>>;

// Chebyshev-Lobatto collocation on a finite physical interval [left,right].
// Nodes are ascending; D and D2 differentiate with respect to physical r.
// GSL differentiates/evaluates the modal Chebyshev basis. Its real LU solver
// converts those modal derivatives to differentiation matrices on the nodes.
struct ChebyshevGrid {
    std::vector<double> nodes;
    RealMatrix D;
    RealMatrix D2;

    ChebyshevGrid(int points, double left, double right) {
        if (points < 3 || !std::isfinite(left) || !std::isfinite(right) || right <= left) {
            throw std::invalid_argument("Chebyshev grid needs >= 3 points and finite left < right");
        }
        nodes.resize(points);
        D.assign(points, std::vector<double>(points, 0.0));
        D2 = D;
        const double pi = std::acos(-1.0);
        for (int j = 0; j < points; ++j) {
            nodes[j] = left + 0.5 * (right - left) * (1.0 - std::cos(pi * j / (points - 1)));
        }
        nodes.front() = left;
        nodes.back() = right;
        using Series = std::unique_ptr<gsl_cheb_series, decltype(&gsl_cheb_free)>;
        using Matrix = std::unique_ptr<gsl_matrix, decltype(&gsl_matrix_free)>;
        using Vector = std::unique_ptr<gsl_vector, decltype(&gsl_vector_free)>;
        using Permutation = std::unique_ptr<gsl_permutation, decltype(&gsl_permutation_free)>;
        const std::size_t order = static_cast<std::size_t>(points - 1);
        Series basis(gsl_cheb_alloc(order), &gsl_cheb_free);
        Series first(gsl_cheb_alloc(order), &gsl_cheb_free);
        Series second(gsl_cheb_alloc(order), &gsl_cheb_free);
        Matrix transpose(gsl_matrix_alloc(points, points), &gsl_matrix_free);
        Permutation permutation(gsl_permutation_alloc(points), &gsl_permutation_free);
        Vector rhs(gsl_vector_alloc(points), &gsl_vector_free);
        Vector solution(gsl_vector_alloc(points), &gsl_vector_free);
        if (!basis || !first || !second || !transpose || !permutation || !rhs || !solution) {
            throw std::bad_alloc();
        }

        // GSL stores c_0/2 + sum_{k>=1} c_k T_k on [a,b]. Build each pure
        // basis polynomial directly from its known coefficients. This avoids
        // reapproximating the basis with the Gauss sampling in gsl_cheb_init.
        basis->a = left;
        basis->b = right;
        RealMatrix first_values(points, std::vector<double>(points, 0.0));
        RealMatrix second_values = first_values;
        double* coefficients = gsl_cheb_coeffs(basis.get());
        for (int k = 0; k < points; ++k) {
            std::fill(coefficients, coefficients + points, 0.0);
            coefficients[k] = k == 0 ? 2.0 : 1.0;
            if (gsl_cheb_calc_deriv(first.get(), basis.get()) != GSL_SUCCESS
                || gsl_cheb_calc_deriv(second.get(), first.get()) != GSL_SUCCESS) {
                throw std::runtime_error("GSL Chebyshev differentiation failed");
            }
            for (int i = 0; i < points; ++i) {
                gsl_matrix_set(transpose.get(), k, i, gsl_cheb_eval(basis.get(), nodes[i]));
                first_values[i][k] = gsl_cheb_eval(first.get(), nodes[i]);
                second_values[i][k] = gsl_cheb_eval(second.get(), nodes[i]);
            }
        }

        // If V_ik = T_k(r_i), then D V = V' and D2 V = V''.
        // Solve V^T D_i^T = V'_i^T for each row, without forming V^{-1}.
        // The same LU factorization supplies both derivative matrices.
        int sign = 0;
        if (gsl_linalg_LU_decomp(transpose.get(), permutation.get(), &sign) != GSL_SUCCESS) {
            throw std::runtime_error("GSL Chebyshev basis LU decomposition failed");
        }
        for (int i = 0; i < points; ++i) {
            for (int derivative = 1; derivative <= 2; ++derivative) {
                const RealMatrix& values = derivative == 1 ? first_values : second_values;
                for (int k = 0; k < points; ++k) {
                    gsl_vector_set(rhs.get(), k, values[i][k]);
                }
                if (gsl_linalg_LU_solve(transpose.get(), permutation.get(), rhs.get(), solution.get()) != GSL_SUCCESS) {
                    throw std::runtime_error("GSL Chebyshev differentiation matrix solve failed");
                }
                RealMatrix& output = derivative == 1 ? D : D2;
                for (int j = 0; j < points; ++j) {
                    output[i][j] = gsl_vector_get(solution.get(), j);
                }
            }
        }
    }
};

} // namespace spectral

#endif
