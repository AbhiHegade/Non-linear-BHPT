#ifndef LINEAR_THEORY_RWZ_HPP
#define LINEAR_THEORY_RWZ_HPP

#include "../Background_Metric/schwarzschild.hpp"
#include "leaver.hpp"

#include <complex>
#include <vector>

namespace linear_theory {

enum class Parity { ReggeWheeler, ZerilliMoncrief };

// V/f, evaluated in a form regular at r=2M. ell >= 2 in both sectors.
double reduced_potential(Parity parity, int ell, double mass, double radius);

struct QNMOptions {
    int ell = 2;
    int points = 100;
    double outer_radius = 30.0;
    double eigenfunction_tolerance = 1.e-8;
    LeaverOptions frequency;
};

struct QNMResult {
    std::complex<double> omega;
    std::vector<double> radius;
    // Psi(tau,r) = exp(-i*omega*tau) u(r), normalized to u(2M)=1.
    std::vector<std::complex<double>> eigenfunction;
    std::vector<std::complex<double>> radial_derivative;
    double ode_residual = 0.0;
    double boundary_residual = 0.0;
    double series_agreement = 0.0;
    double series_tail = 0.0;
    LeaverResult frequency;
};

// First finds the frequency with Leaver's continued fraction. Then solves
// the fixed-frequency radial ODE by Chebyshev collocation in physical r.
// Endpoint values come from the converged Leaver series (RW) and its Darboux
// transform (Zerilli), so no artificial finite-radius radiation condition is
// needed. The series is also an independent check on the collocation solution.
QNMResult solve_qnm(const Schwarzschild& background, Parity parity, const QNMOptions& options);

// Separate second stage, allowing one Leaver search to feed both parities.
QNMResult solve_eigenfunction(const Schwarzschild& background, Parity parity,
                             const QNMOptions& options, const LeaverResult& frequency);

} // namespace linear_theory

#endif
