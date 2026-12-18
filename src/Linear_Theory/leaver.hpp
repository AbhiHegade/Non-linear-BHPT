#ifndef LINEAR_THEORY_LEAVER_HPP
#define LINEAR_THEORY_LEAVER_HPP

#include <complex>
#include <vector>

namespace linear_theory {

struct LeaverOptions {
    std::complex<double> seed{0.37, -0.09}; // Physical omega, with exp(-i omega tau).
    int initial_terms = 256;
    int max_terms = 4096;
    int max_iterations = 40;
    double tolerance = 1.e-12;
};

struct LeaverResult {
    int ell = 2;
    double mass = 1.0;
    std::complex<double> omega;
    double continued_fraction_residual = 0.0;
    double frequency_change = 0.0; // |M delta omega| under depth doubling.
    int terms = 0;
    int iterations = 0;
};

// Schwarzschild gravitational frequencies. RW and Zerilli share this spectrum.
// Finds one root near the seed and verifies continued-fraction depth convergence.
LeaverResult find_qnm_frequency(int ell, double mass, const LeaverOptions& options);

// Minimal (Miller backward) solution of Leaver's RW recurrence, b_0=1.
// u_RW(r) = sum b_n (1-2M/r)^n on the minimal-gauge time slice.
// This expansion variable is used only for the analytic series, not as the
// numerical radial grid coordinate: the collocation grid remains physical r.
std::vector<std::complex<double>> leaver_coefficients(int ell, double mass,
                                                    std::complex<double> omega, int terms);

} // namespace linear_theory

#endif
