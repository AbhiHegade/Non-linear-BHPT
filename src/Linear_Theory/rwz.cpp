#include "rwz.hpp"
#include "../Spectral/chebyshev.hpp"

#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_linalg.h>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <utility>

namespace linear_theory {
namespace {

using Complex = std::complex<double>;
using Vector = std::vector<Complex>;
using Matrix = std::vector<Vector>;
const Complex I(0.0, 1.0);

bool finite(Complex z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

Vector solve_linear_system(const Matrix& matrix, const Vector& rhs) {
    using GSLMatrix = std::unique_ptr<gsl_matrix_complex, decltype(&gsl_matrix_complex_free)>;
    using GSLVector = std::unique_ptr<gsl_vector_complex, decltype(&gsl_vector_complex_free)>;
    using GSLPermutation = std::unique_ptr<gsl_permutation, decltype(&gsl_permutation_free)>;
    const std::size_t n = rhs.size();
    GSLMatrix lu(gsl_matrix_complex_alloc(n, n), &gsl_matrix_complex_free);
    GSLPermutation permutation(gsl_permutation_alloc(n), &gsl_permutation_free);
    GSLVector b(gsl_vector_complex_alloc(n), &gsl_vector_complex_free);
    GSLVector x(gsl_vector_complex_alloc(n), &gsl_vector_complex_free);
    if (!lu || !permutation || !b || !x) {
        throw std::bad_alloc();
    }
    for (std::size_t i = 0; i < n; ++i) {
        gsl_vector_complex_set(b.get(), i, gsl_complex_rect(rhs[i].real(), rhs[i].imag()));
        for (std::size_t j = 0; j < n; ++j) {
            gsl_matrix_complex_set(lu.get(), i, j, gsl_complex_rect(matrix[i][j].real(), matrix[i][j].imag()));
        }
    }
    int sign = 0;
    if (gsl_linalg_complex_LU_decomp(lu.get(), permutation.get(), &sign) != GSL_SUCCESS) {
        throw std::runtime_error("GSL complex LU decomposition failed");
    }
    for (std::size_t i = 0; i < n; ++i) {
        const gsl_complex diagonal = gsl_matrix_complex_get(lu.get(), i, i);
        const Complex value(GSL_REAL(diagonal), GSL_IMAG(diagonal));
        if (!finite(value) || std::abs(value) < 1.e-15) {
            throw std::runtime_error("Singular eigenfunction collocation system; change the radial domain or resolution");
        }
    }
    if (gsl_linalg_complex_LU_solve(lu.get(), permutation.get(), b.get(), x.get()) != GSL_SUCCESS) {
        throw std::runtime_error("GSL complex LU solve failed");
    }
    Vector solution(n);
    for (std::size_t i = 0; i < n; ++i) {
        const gsl_complex value = gsl_vector_complex_get(x.get(), i);
        solution[i] = Complex(GSL_REAL(value), GSL_IMAG(value));
        if (!finite(solution[i])) {
            throw std::runtime_error("Non-finite eigenfunction returned by GSL");
        }
    }
    return solution;
}

struct RadialValue {
    Complex value, derivative;
};

// Evaluate the minimal-gauge RW Leaver series and its derivatives in physical r.
// The Zerilli solution follows from the Chandrasekhar/Darboux map:
// u_Z = [f u_RW' + (W+i omega H)u_RW]/(c-i omega),
// W=c+3M f/[r(lambda r+3M)], c=lambda(lambda+1)/(3M).
// Both master eigenfunctions are normalized to u(2M)=1.
RadialValue series_value(const Schwarzschild& background, Parity parity, int ell,
                         Complex omega, const Vector& coefficients, double radius) {
    const double f = background.f(radius);
    const double fp = background.df(radius);
    Complex u = coefficients.back(), dz = 0.0, dzz = 0.0;
    for (int n = static_cast<int>(coefficients.size()) - 2; n >= 0; --n) {
        dzz = dzz * f + 2.0 * dz;
        dz = dz * f + u;
        u = u * f + coefficients[n];
    }
    const Complex first = fp * dz;
    if (parity == Parity::ReggeWheeler) {
        return RadialValue{u, first};
    }
    const double mass = background.mass();
    const double lambda = 0.5 * (ell - 1.0) * (ell + 2.0);
    const double c = lambda * (lambda + 1.0) / (3.0 * mass);
    const Complex normalization = c - I * omega;
    if (std::abs(normalization) * mass < 1.e-10) {
        throw std::runtime_error("Zerilli Darboux reconstruction is singular at the algebraically special frequency");
    }
    const double denominator = radius * (lambda * radius + 3.0 * mass);
    const double w = c + 3.0 * mass * f / denominator;
    const double wp = 3.0 * mass * (fp / denominator
        - f * (2.0 * lambda * radius + 3.0 * mass) / (denominator * denominator));
    const Complex second = fp * fp * dzz - 2.0 * fp * dz / radius;
    const Complex factor = w + I * omega * background.boost(radius);
    const Complex mapped = f * first + factor * u;
    const Complex mapped_derivative = f * second + (fp + factor) * first
        + (wp + I * omega * background.dboost(radius)) * u;
    return RadialValue{mapped / normalization, mapped_derivative / normalization};
}

} // namespace

double reduced_potential(Parity parity, int ell, double mass, double radius) {
    if (ell < 2 || !std::isfinite(mass) || mass <= 0.0 || !std::isfinite(radius) || radius <= 0.0) {
        throw std::invalid_argument("RWZ potentials require ell >= 2, positive mass and radius");
    }
    const double angular = static_cast<double>(ell) * (ell + 1.0);
    if (parity == Parity::ReggeWheeler) {
        return (angular - 6.0 * mass / radius) / (radius * radius);
    }
    const double lambda = 0.5 * (angular - 2.0);
    const double z = mass / radius;
    const double denominator = lambda + 3.0 * z;
    return 2.0 * (lambda * lambda * (lambda + 1.0) + 3.0 * lambda * lambda * z
                  + 9.0 * lambda * z * z + 9.0 * z * z * z)
         / (radius * radius * denominator * denominator);
}

QNMResult solve_qnm(const Schwarzschild& background, Parity parity, const QNMOptions& options) {
    const LeaverResult frequency = find_qnm_frequency(options.ell, background.mass(), options.frequency);
    return solve_eigenfunction(background, parity, options, frequency);
}

QNMResult solve_eigenfunction(const Schwarzschild& background, Parity parity,
                             const QNMOptions& options, const LeaverResult& frequency) {
    const double mass = background.mass();
    if (options.ell < 2 || options.ell > 1000 || options.points < 12
        || !std::isfinite(options.outer_radius) || options.outer_radius <= 2.0 * mass
        || !std::isfinite(options.eigenfunction_tolerance) || options.eigenfunction_tolerance <= 0.0) {
        throw std::invalid_argument("QNM collocation requires ell >= 2, >= 12 points, and outer_radius > 2M");
    }
    if (frequency.ell != options.ell || frequency.mass != mass || frequency.terms < 32
        || !finite(frequency.omega) || frequency.omega.imag() >= 0.0) {
        throw std::invalid_argument("Leaver frequency must match the requested mass and multipole");
    }

    // Frequency search is independent of the finite collocation domain.
    QNMResult result;
    result.frequency = frequency;
    result.omega = result.frequency.omega;
    const Complex omega = result.omega;
    const spectral::ChebyshevGrid grid(options.points, 2.0 * mass, options.outer_radius);
    result.radius = grid.nodes;

    const Vector coefficients = leaver_coefficients(options.ell, mass, omega, result.frequency.terms);
    const Vector shorter = leaver_coefficients(options.ell, mass, omega, result.frequency.terms / 2);
    std::vector<RadialValue> reference;
    double reference_scale = 1.0;
    for (double radius : grid.nodes) {
        const RadialValue value = series_value(background, parity, options.ell, omega, coefficients, radius);
        const RadialValue check = series_value(background, parity, options.ell, omega, shorter, radius);
        if (!finite(value.value) || !finite(value.derivative)) {
            throw std::runtime_error("Leaver radial series returned non-finite data");
        }
        reference.push_back(value);
        reference_scale = std::max(reference_scale, std::max(std::abs(value.value), mass * std::abs(value.derivative)));
        result.series_tail = std::max(result.series_tail, std::max(std::abs(value.value - check.value),
                                        mass * std::abs(value.derivative - check.derivative)));
    }
    result.series_tail /= reference_scale;
    if (result.series_tail > std::max(100.0 * options.frequency.tolerance, 1.e-10)) {
        throw std::runtime_error("Leaver radial series is unresolved on this domain; increase leaver_terms or reduce outer_radius");
    }

    // Solve the fixed-frequency ODE in uncompactified physical radius:
    // f u'' + (f'+2i omega H)u' + (omega^2 A+i omega H'-V/f)u=0.
    // The two Dirichlet endpoint values are supplied by the Leaver solution.
    // Horizon regularity and the ODE at both endpoints are checked afterwards.
    const int n = options.points;
    Matrix matrix(n, Vector(n, 0.0));
    Vector rhs(n, 0.0);
    matrix[0][0] = matrix[n - 1][n - 1] = 1.0;
    rhs[0] = 1.0;
    rhs[n - 1] = reference.back().value;
    for (int i = 1; i < n - 1; ++i) {
        const double radius = grid.nodes[i];
        const double f = background.f(radius);
        const Complex b = background.df(radius) + 2.0 * I * omega * background.boost(radius);
        const Complex c = omega * omega * background.radial_coefficient(radius)
            + I * omega * background.dboost(radius) - reduced_potential(parity, options.ell, mass, radius);
        double scale = 0.0;
        for (int j = 0; j < n; ++j) {
            matrix[i][j] = f * grid.D2[i][j] + b * grid.D[i][j];
            if (i == j) {
                matrix[i][j] += c;
            }
            scale = std::max(scale, std::abs(matrix[i][j]));
        }
        for (int j = 0; j < n; ++j) {
            matrix[i][j] /= scale;
        }
    }
    result.eigenfunction = solve_linear_system(matrix, rhs);
    result.radial_derivative.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        Complex first = 0.0, second = 0.0;
        for (int j = 0; j < n; ++j) {
            first += grid.D[i][j] * result.eigenfunction[j];
            second += grid.D2[i][j] * result.eigenfunction[j];
        }
        result.radial_derivative[i] = first;
        result.series_agreement = std::max(result.series_agreement,
            std::abs(result.eigenfunction[i] - reference[i].value) / reference_scale);
        const double radius = grid.nodes[i];
        const double f = background.f(radius);
        const Complex b = background.df(radius) + 2.0 * I * omega * background.boost(radius);
        const Complex c = omega * omega * background.radial_coefficient(radius)
            + I * omega * background.dboost(radius) - reduced_potential(parity, options.ell, mass, radius);
        const Complex residual = f * second + b * first + c * result.eigenfunction[i];
        const double scale = std::max(1.0 / (mass * mass), std::abs(f * second)
            + std::abs(b * first) + std::abs(c * result.eigenfunction[i]));
        result.ode_residual = std::max(result.ode_residual, std::abs(residual) / scale);
    }
    result.boundary_residual = std::max(std::abs(result.eigenfunction.front() - Complex(1.0)),
        std::abs(result.eigenfunction.back() - reference.back().value)) / reference_scale;
    const double resolution_tolerance = options.eigenfunction_tolerance;
    if (result.ode_residual > resolution_tolerance || result.series_agreement > resolution_tolerance) {
        throw std::runtime_error("Eigenfunction is not spectrally resolved; increase points or reduce outer_radius");
    }
    return result;
}

} // namespace linear_theory
