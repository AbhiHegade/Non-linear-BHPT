#include "Background_Metric/schwarzschild.hpp"
#include "Linear_Theory/rwz.hpp"
#include "Spectral/chebyshev.hpp"

#include <gsl/gsl_errno.h>

#include <algorithm>
#include <cstdlib>
#include <iostream>

namespace {

using Complex = std::complex<double>;
using linear_theory::Parity;

void require(bool condition, const char* label) {
    if (!condition) {
        std::cerr << "FAIL: " << label << '\n';
        std::exit(EXIT_FAILURE);
    }
}

void close(double actual, double expected, double tolerance, const char* label) {
    require(std::isfinite(actual) && std::abs(actual - expected)
            <= tolerance * std::max(1.0, std::abs(expected)), label);
}

void check_background() {
    for (double mass : {0.7, 2.0}) {
        const Schwarzschild metric(mass);
        for (double scaled_radius : {2.0, 2.1, 3.0, 10.0}) {
            Vec2 x;
            x.data = {{0.3, mass * scaled_radius}};
            tens22 alpha, inverse;
            metric.alpha_dd(x, alpha);
            metric.alpha_uu(x, inverse);
            for (int a = 0; a < 2; ++a) {
                for (int b = 0; b < 2; ++b) {
                    double product = 0.0;
                    for (int c = 0; c < 2; ++c) {
                        product += alpha.data[a][c] * inverse.data[c][b];
                    }
                    close(product, a == b ? 1.0 : 0.0, 1.e-12, "horizon-regular inverse");
                }
            }
            close(metric.sqrt_minus_alpha(x), 1.0, 1.e-14, "background determinant");
            close(metric.D_r_squared(x), metric.f(x.data[1]), 1.e-13, "areal radius gradient");
            close(metric.box_r(x), 2.0 * mass / std::pow(x.data[1], 2), 1.e-12, "areal radius Hessian");
            close(metric.ricci_scalar_2d(x), 4.0 * mass / std::pow(x.data[1], 3), 1.e-12, "2D curvature");
            Vec4 full;
            full.data = {{x.data[0], x.data[1], 1.1, 0.7}};
            tens44 ricci;
            metric.ricci_4d_dd(full, ricci);
            for (int mu = 0; mu < 4; ++mu) {
                for (int nu = 0; nu < 4; ++nu) {
                    close(ricci.data[mu][nu], 0.0, 2.e-12, "Schwarzschild vacuum Ricci");
                }
            }
            const double step = 1.e-4 * mass;
            Vec2 plus = x, minus = x;
            plus.data[1] += step;
            minus.data[1] -= step;
            tens22 alpha_plus, alpha_minus;
            tens222 d_alpha, d_plus, d_minus;
            tens2222 dd_alpha;
            metric.alpha_dd(plus, alpha_plus);
            metric.alpha_dd(minus, alpha_minus);
            metric.partial_alpha_ddd(x, d_alpha);
            metric.partial_alpha_ddd(plus, d_plus);
            metric.partial_alpha_ddd(minus, d_minus);
            metric.partial2_alpha_dddd(x, dd_alpha);
            for (int a = 0; a < 2; ++a) {
                for (int b = 0; b < 2; ++b) {
                    close(d_alpha.data[1][a][b], (alpha_plus.data[a][b] - alpha_minus.data[a][b]) / (2.0 * step),
                          1.e-7, "analytic first metric derivative");
                    close(dd_alpha.data[1][1][a][b], (d_plus.data[1][a][b] - d_minus.data[1][a][b]) / (2.0 * step),
                          1.e-7, "analytic second metric derivative");
                }
            }
        }
        const double radius = 3.0 * mass, step = 1.e-5 * mass;
        close(metric.height_derivative(radius), (metric.height(radius + step) - metric.height(radius - step)) / (2.0 * step),
              1.e-8, "height derivative");
        close(metric.boost(2.0 * mass), -1.0, 1.e-14, "ingoing horizon boost");
        close(metric.boost(1.e6 * mass), 1.0, 1.e-10, "outgoing asymptotic boost");
    }
}

void check_grid() {
    const spectral::ChebyshevGrid grid(32, 2.0, 30.0);
    for (int power : {0, 1, 3, 6}) {
        for (std::size_t i = 0; i < grid.nodes.size(); ++i) {
            double first = 0.0, second = 0.0;
            for (std::size_t j = 0; j < grid.nodes.size(); ++j) {
                const double value = std::pow((grid.nodes[j] - 2.0) / 28.0, power);
                first += grid.D[i][j] * value;
                second += grid.D2[i][j] * value;
            }
            const double q = (grid.nodes[i] - 2.0) / 28.0;
            close(first, power >= 1 ? power * std::pow(q, power - 1) / 28.0 : 0.0, 1.e-11, "spectral first derivative");
            close(second, power >= 2 ? power * (power - 1) * std::pow(q, power - 2) / (28.0 * 28.0) : 0.0,
                  1.e-11, "spectral second derivative");
        }
    }

    // Exercise the highest representable mode, both endpoints, and a shifted
    // interval. Analytic polynomial derivatives are propagated independently
    // of GSL's Chebyshev-series coefficient differentiation.
    for (int points : {3, 18, 32}) {
        const spectral::ChebyshevGrid shifted(points, -3.0, 2.0);
        std::vector<double> values(points), first_exact(points), second_exact(points);
        for (int i = 0; i < points; ++i) {
            const double x = 2.0 * (shifted.nodes[i] + 3.0) / 5.0 - 1.0;
            double previous = 1.0, current = x;
            double previous_first = 0.0, current_first = 1.0;
            double previous_second = 0.0, current_second = 0.0;
            for (int degree = 2; degree < points; ++degree) {
                const double next = 2.0 * x * current - previous;
                const double next_first = 2.0 * current + 2.0 * x * current_first - previous_first;
                const double next_second = 4.0 * current_first + 2.0 * x * current_second - previous_second;
                previous = current;
                current = next;
                previous_first = current_first;
                current_first = next_first;
                previous_second = current_second;
                current_second = next_second;
            }
            values[i] = current;
            first_exact[i] = current_first * (2.0 / 5.0);
            second_exact[i] = current_second * (4.0 / 25.0);
        }
        for (int i = 0; i < points; ++i) {
            double first = 0.0, second = 0.0;
            for (int j = 0; j < points; ++j) {
                first += shifted.D[i][j] * values[j];
                second += shifted.D2[i][j] * values[j];
            }
            close(first, first_exact[i], 1.e-10, "highest Chebyshev mode first derivative");
            close(second, second_exact[i], 1.e-8, "highest Chebyshev mode second derivative");
        }
    }
}

void check_modes() {
    const Schwarzschild background(1.0);
    linear_theory::QNMOptions options;
    options.frequency.seed = Complex(0.4, -0.1);
    const Complex fundamental(0.3736716844180418, -0.0889623156889357);
    const Complex overtone(0.3467109968791634, -0.2739148752912348);
    const auto rw = linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    const auto zerilli = linear_theory::solve_qnm(background, Parity::ZerilliMoncrief, options);
    require(std::abs(rw.omega - fundamental) < 3.e-12, "l=2 fundamental frequency");
    require(std::abs(rw.omega - zerilli.omega) < 1.e-14, "RW/Zerilli isospectrality");
    for (const auto* result : {&rw, &zerilli}) {
        require(result->ode_residual < 1.e-8, "master ODE including horizon endpoint");
        require(result->series_agreement < 1.e-10, "collocation versus Leaver eigenfunction");
        require(result->series_tail < 1.e-10, "radial series convergence");
        require(std::abs(result->eigenfunction.front() - Complex(1.0)) < 1.e-11, "horizon normalization");
        require(result->frequency.continued_fraction_residual < 1.e-12, "continued fraction residual");
        require(result->frequency.frequency_change < 1.e-12, "continued fraction depth convergence");
    }

    // Coarser grids must approach the independently evaluated series solution.
    auto coarse_options = options;
    coarse_options.points = 36;
    coarse_options.eigenfunction_tolerance = 1.e-3;
    const auto coarse = linear_theory::solve_qnm(background, Parity::ReggeWheeler, coarse_options);
    require(rw.series_agreement < coarse.series_agreement * 0.01, "eigenfunction spectral refinement");

    const Schwarzschild doubled(2.0);
    auto scaled = options;
    scaled.outer_radius *= 2.0;
    scaled.frequency.seed /= 2.0;
    const auto scaled_mode = linear_theory::solve_qnm(doubled, Parity::ReggeWheeler, scaled);
    require(std::abs(2.0 * scaled_mode.omega - rw.omega) < 1.e-12, "QNM inverse mass scaling");
    for (std::size_t j = 0; j < rw.radius.size(); ++j) {
        require(std::abs(rw.eigenfunction[j] - scaled_mode.eigenfunction[j]) < 1.e-11, "eigenfunction mass scaling");
    }

    options.frequency.seed = Complex(0.347, -0.274);
    const auto n1 = linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    require(std::abs(n1.omega - overtone) < 3.e-11, "first overtone frequency");
    const auto n1_even = linear_theory::solve_qnm(background, Parity::ZerilliMoncrief, options);
    require(n1_even.series_agreement < 1.e-10, "first overtone Zerilli eigenfunction");

    options.ell = 3;
    options.frequency.seed = Complex(0.6, -0.093);
    const auto l3 = linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    require(std::abs(l3.omega - Complex(0.59944328843749, -0.09270304794495)) < 3.e-12, "l=3 fundamental");

    options.outer_radius = 50.0;
    options.points = 140;
    const auto larger_domain = linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    require(std::abs(larger_domain.omega - l3.omega) < 1.e-14, "frequency independent of collocation outer boundary");

    bool rejected = false;
    options.ell = 1;
    try {
        linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected, "nonradiative multipole rejected");
    rejected = false;
    options.ell = 2;
    options.points = 12;
    try {
        linear_theory::solve_qnm(background, Parity::ReggeWheeler, options);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected, "unresolved eigenfunction rejected");
}

} // namespace

int main() {
    gsl_set_error_handler_off();
    check_background();
    check_grid();
    check_modes();
    std::cout << "Passed hyperboloidal Schwarzschild, Leaver frequencies, and RWZ eigenfunction checks.\n";
}
