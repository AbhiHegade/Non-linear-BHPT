#include "leaver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace linear_theory {
namespace {

using Complex = std::complex<double>;
const Complex I(0.0, 1.0);

bool finite(Complex z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

// w = 2M omega. alpha_n b_{n+1} + beta_n b_n + gamma_n b_{n-1}=0.
struct Recurrence {
    Complex alpha, beta, gamma;
    Complex d_alpha, d_beta, d_gamma; // Derivatives with respect to w.
};

Recurrence recurrence(int n, int ell, Complex w) {
    const double k = n;
    const double angular = static_cast<double>(ell) * (ell + 1.0);
    const Complex shift = k - 2.0 * I * w;
    return Recurrence{
        (k + 1.0) * (k + 1.0 - 2.0 * I * w),
        -2.0 * k * k + (-2.0 + 8.0 * I * w) * k + 8.0 * w * w + 4.0 * I * w - angular + 3.0,
        shift * shift - 4.0,
        -2.0 * I * (k + 1.0),
        8.0 * I * k + 16.0 * w + 4.0 * I,
        -4.0 * I * shift};
}

struct Fraction {
    Complex value, derivative;
};

Fraction continued_fraction(int ell, Complex w, int terms) {
    const Recurrence last = recurrence(terms, ell, w);
    Complex denominator = last.beta, derivative = last.d_beta;
    for (int n = terms - 1; n >= 0; --n) {
        if (!finite(denominator) || std::abs(denominator) < 1.e-200) {
            throw std::runtime_error("Leaver continued fraction encountered a pole; change the frequency seed");
        }
        const Recurrence here = recurrence(n, ell, w);
        const Recurrence next = recurrence(n + 1, ell, w);
        const Complex product = here.alpha * next.gamma;
        derivative = here.d_beta - (here.d_alpha * next.gamma + here.alpha * next.d_gamma) / denominator
                   + product * derivative / (denominator * denominator);
        denominator = here.beta - product / denominator;
    }
    return Fraction{denominator, derivative};
}

struct Root {
    Complex w;
    double residual;
    int iterations;
};

Root solve_fraction(int ell, Complex w, int terms, const LeaverOptions& options) {
    for (int iteration = 0; iteration < options.max_iterations; ++iteration) {
        const Fraction fraction = continued_fraction(ell, w, terms);
        if (!finite(fraction.value) || !finite(fraction.derivative) || std::abs(fraction.derivative) < 1.e-16) {
            throw std::runtime_error("Leaver root search failed; change the frequency seed");
        }
        Complex step = fraction.value / fraction.derivative;
        const double residual = std::abs(fraction.value) / std::max(1.0, std::abs(recurrence(0, ell, w).beta));
        if (residual <= options.tolerance && std::abs(step) <= options.tolerance) {
            if (w.imag() >= 0.0) {
                throw std::runtime_error("Leaver root is not a damped QNM for exp(-i omega tau)");
            }
            return Root{w, residual, iteration + 1};
        }
        const double limit = std::max(0.25, 0.5 * std::abs(w));
        if (std::abs(step) > limit) {
            step *= limit / std::abs(step);
        }
        w -= step;
    }
    throw std::runtime_error("Leaver root search did not converge; change the seed or increase max_iterations");
}

} // namespace

LeaverResult find_qnm_frequency(int ell, double mass, const LeaverOptions& options) {
    if (ell < 2 || ell > 1000 || !std::isfinite(mass) || mass <= 0.0
        || !finite(options.seed) || std::abs(options.seed) * mass < 1.e-8
        || options.initial_terms < 16 || options.initial_terms > options.max_terms / 2
        || options.max_terms > 1000000 || options.max_iterations < 1
        || !std::isfinite(options.tolerance) || options.tolerance <= 0.0) {
        throw std::invalid_argument("Invalid Leaver parameters");
    }
    int terms = options.initial_terms;
    Root previous = solve_fraction(ell, 2.0 * mass * options.seed, terms, options);
    int iterations = previous.iterations;
    while (terms < options.max_terms) {
        terms = terms > options.max_terms / 2 ? options.max_terms : 2 * terms;
        const Root current = solve_fraction(ell, previous.w, terms, options);
        iterations += current.iterations;
        const double change = 0.5 * std::abs(current.w - previous.w);
        if (change <= options.tolerance) {
            LeaverResult result;
            result.ell = ell;
            result.mass = mass;
            result.omega = current.w / (2.0 * mass);
            result.continued_fraction_residual = current.residual;
            result.frequency_change = change;
            result.terms = terms;
            result.iterations = iterations;
            return result;
        }
        previous = current;
    }
    throw std::runtime_error("Leaver frequency did not stabilize with continued-fraction depth; increase leaver_max_terms");
}

std::vector<std::complex<double>> leaver_coefficients(int ell, double mass, Complex omega, int terms) {
    if (ell < 2 || !std::isfinite(mass) || mass <= 0.0 || !finite(omega) || terms < 2) {
        throw std::invalid_argument("Invalid Leaver series parameters");
    }
    const Complex w = 2.0 * mass * omega;
    std::vector<Complex> ratio(terms, 0.0);
    Complex next_ratio = 0.0;
    for (int n = terms - 1; n >= 0; --n) {
        const Recurrence next = recurrence(n + 1, ell, w);
        const Complex denominator = next.beta + next.alpha * next_ratio;
        if (!finite(denominator) || std::abs(denominator) < 1.e-200) {
            throw std::runtime_error("Leaver minimal-solution recurrence encountered a pole");
        }
        ratio[n] = -next.gamma / denominator;
        next_ratio = ratio[n];
    }
    std::vector<Complex> coefficients(terms + 1, 1.0);
    for (int n = 0; n < terms; ++n) {
        coefficients[n + 1] = ratio[n] * coefficients[n];
        if (!finite(coefficients[n + 1])) {
            throw std::runtime_error("Leaver eigenfunction series overflowed");
        }
    }
    return coefficients;
}

} // namespace linear_theory
