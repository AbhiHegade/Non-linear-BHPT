#include "../src/Background_Metric/bkg_metric.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>

namespace {

void check_close(double actual, double expected, const char* label,
                 double tolerance = 1.e-10) {
    if (!std::isfinite(actual) || std::abs(actual - expected)
            > tolerance * std::max(1.0, std::abs(expected))) {
        std::cerr << label << ": got " << actual << ", expected " << expected << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// Test fixture: Schwarzschild-de Sitter, including flat space, with
// t = x^0 + shear*r and either r = x^1 or r = (x^1)^2.
class StaticBackground : public Metric {
public:
    StaticBackground(double mass, double lambda, double shear, bool squared)
        : mass_(mass), lambda_(lambda), shear_(shear), squared_(squared) {}

    std::string name() const override { return "test static background"; }
    void coordinate_names(std::vector<std::string>& names) const override {
        names = {"tau", "q", "theta", "phi"};
    }
    double r(const Vec2& x) const override {
        return squared_ ? x.data[1] * x.data[1] : x.data[1];
    }
    void D_d_r(const Vec2& x, Vec2& dr) const override {
        dr = Vec2{};
        dr.data[1] = squared_ ? 2.0 * x.data[1] : 1.0;
    }
    void partial2_r_dd(const Vec2&, tens22& dd_r) const override {
        dd_r = tens22{};
        dd_r.data[1][1] = squared_ ? 2.0 : 0.0;
    }
    void alpha_dd(const Vec2& x, tens22& alpha) const override {
        tens22 first, second;
        evaluate(x, alpha, first, second);
    }
    void alpha_uu(const Vec2& x, tens22& inverse) const override {
        const double radius = r(x);
        const double v = squared_ ? 2.0 * x.data[1] : 1.0;
        const double f = 1.0 - 2.0 * mass_ / radius - lambda_ * radius * radius / 3.0;
        inverse.data[0][0] = -1.0 / f + shear_ * shear_ * f;
        inverse.data[0][1] = inverse.data[1][0] = -shear_ * f / v;
        inverse.data[1][1] = f / (v * v);
    }
    double sqrt_minus_alpha(const Vec2& x) const override {
        return squared_ ? std::abs(2.0 * x.data[1]) : 1.0;
    }
    void partial_alpha_ddd(const Vec2& x, tens222& derivative) const override {
        tens22 alpha, first, second;
        evaluate(x, alpha, first, second);
        derivative = tens222{};
        derivative.data[1] = first.data;
    }
    void partial2_alpha_dddd(const Vec2& x, tens2222& derivative) const override {
        tens22 alpha, first, second;
        evaluate(x, alpha, first, second);
        derivative = tens2222{};
        derivative.data[1][1] = second.data;
    }

private:
    void evaluate(const Vec2& x, tens22& alpha, tens22& first, tens22& second) const {
        const double radius = r(x);
        const double v = squared_ ? 2.0 * x.data[1] : 1.0;
        const double w = squared_ ? 2.0 : 0.0;
        const double f = 1.0 - 2.0 * mass_ / radius - lambda_ * radius * radius / 3.0;
        const double fp = 2.0 * mass_ / (radius * radius) - 2.0 * lambda_ * radius / 3.0;
        const double fpp = -4.0 * mass_ / std::pow(radius, 3) - 2.0 * lambda_ / 3.0;
        const double b = 1.0 / f - shear_ * shear_ * f;
        const double bp = (-1.0 / (f * f) - shear_ * shear_) * fp;
        const double bpp = 2.0 * fp * fp / std::pow(f, 3)
                         + (-1.0 / (f * f) - shear_ * shear_) * fpp;
        alpha.data[0][0] = -f;
        alpha.data[0][1] = alpha.data[1][0] = -shear_ * f * v;
        alpha.data[1][1] = b * v * v;
        first.data[0][0] = -fp * v;
        first.data[0][1] = first.data[1][0] = -shear_ * (fp * v * v + f * w);
        first.data[1][1] = bp * v * v * v + 2.0 * b * v * w;
        second.data[0][0] = -(fpp * v * v + fp * w);
        second.data[0][1] = second.data[1][0]
            = -shear_ * (fpp * v * v * v + 3.0 * fp * v * w);
        second.data[1][1] = bpp * std::pow(v, 4) + 5.0 * bp * v * v * w + 2.0 * b * w * w;
    }

    double mass_, lambda_, shear_;
    bool squared_;
};

// Time-dependent fixture: de Sitter in flat FLRW slicing, r = exp(H*t)*q.
class ExpandingBackground : public Metric {
public:
    explicit ExpandingBackground(double h) : h_(h) {}
    std::string name() const override { return "test expanding background"; }
    void coordinate_names(std::vector<std::string>& names) const override {
        names = {"t", "q", "theta", "phi"};
    }
    void alpha_dd(const Vec2& x, tens22& alpha) const override {
        alpha = tens22{};
        alpha.data[0][0] = -1.0;
        alpha.data[1][1] = std::exp(2.0 * h_ * x.data[0]);
    }
    void alpha_uu(const Vec2& x, tens22& inverse) const override {
        inverse = tens22{};
        inverse.data[0][0] = -1.0;
        inverse.data[1][1] = std::exp(-2.0 * h_ * x.data[0]);
    }
    double sqrt_minus_alpha(const Vec2& x) const override {
        return std::exp(h_ * x.data[0]);
    }
    void partial_alpha_ddd(const Vec2& x, tens222& derivative) const override {
        derivative = tens222{};
        derivative.data[0][1][1] = 2.0 * h_ * std::exp(2.0 * h_ * x.data[0]);
    }
    void partial2_alpha_dddd(const Vec2& x, tens2222& derivative) const override {
        derivative = tens2222{};
        derivative.data[0][0][1][1] = 4.0 * h_ * h_ * std::exp(2.0 * h_ * x.data[0]);
    }
    double r(const Vec2& x) const override { return std::exp(h_ * x.data[0]) * x.data[1]; }
    void D_d_r(const Vec2& x, Vec2& dr) const override {
        dr.data[0] = h_ * r(x);
        dr.data[1] = std::exp(h_ * x.data[0]);
    }
    void partial2_r_dd(const Vec2& x, tens22& dd_r) const override {
        dd_r = tens22{};
        dd_r.data[0][0] = h_ * h_ * r(x);
        dd_r.data[0][1] = dd_r.data[1][0] = h_ * std::exp(h_ * x.data[0]);
    }
private:
    double h_;
};

void check_geometry(const Metric& metric, const Vec4& x, double mass, double lambda) {
    Vec2 base;
    base.data = {{x.data[0], x.data[1]}};
    const double radius = metric.r(base);
    tens44 g, inverse, ricci;
    tens444 gamma;
    tens4444 lower, upper;
    metric.g_dd(x, g);
    metric.g_uu(x, inverse);
    metric.christoffel_4d_udd(x, gamma);
    metric.riemann_4d_dddd(x, lower);
    metric.riemann_4d_uddd(x, upper);
    metric.ricci_4d_dd(x, ricci);

    check_close(metric.ricci_scalar_4d(x), 4.0 * lambda, "4D Ricci scalar");
    check_close(metric.ricci_scalar_2d(base), 4.0 * mass / std::pow(radius, 3)
                + 2.0 * lambda / 3.0, "2D Ricci scalar");
    check_close(metric.D_r_squared(base), 1.0 - 2.0 * mass / radius
                - lambda * radius * radius / 3.0, "radius gradient norm");
    check_close(metric.box_r(base), 2.0 * mass / (radius * radius)
                - 2.0 * lambda * radius / 3.0, "radius wave operator");

    tens22 epsilon_down, epsilon_up;
    metric.epsilon_2d_dd(base, epsilon_down);
    metric.epsilon_2d_uu(base, epsilon_up);
    check_close(2.0 * epsilon_down.data[0][1] * epsilon_up.data[0][1], -2.0,
                "volume form contraction");
    check_close(metric.sqrt_minus_g(x), metric.sqrt_minus_alpha(base)
                * radius * radius * std::sin(x.data[2]), "volume factor");

    // Independently differentiate the assembled metric and connection.
    const double step = 1.e-4;
    tens444 dg;
    tens4444 d_gamma;
    for (int k = 0; k < 4; ++k) {
        Vec4 plus = x, minus = x;
        plus.data[k] += step;
        minus.data[k] -= step;
        tens44 g_plus, g_minus;
        tens444 gamma_plus, gamma_minus;
        metric.g_dd(plus, g_plus);
        metric.g_dd(minus, g_minus);
        metric.christoffel_4d_udd(plus, gamma_plus);
        metric.christoffel_4d_udd(minus, gamma_minus);
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                dg.data[k][a][b] = (g_plus.data[a][b] - g_minus.data[a][b]) / (2.0 * step);
                for (int c = 0; c < 4; ++c) {
                    d_gamma.data[k][a][b][c]
                        = (gamma_plus.data[a][b][c] - gamma_minus.data[a][b][c]) / (2.0 * step);
                }
            }
        }
    }

    double kretschmann = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            double product = 0.0;
            for (int c = 0; c < 4; ++c) {
                product += g.data[a][c] * inverse.data[c][b];
            }
            check_close(product, a == b ? 1.0 : 0.0, "metric inverse");
            check_close(ricci.data[a][b], lambda * g.data[a][b], "Einstein metric Ricci");
            for (int c = 0; c < 4; ++c) {
                double expected_gamma = 0.0;
                for (int e = 0; e < 4; ++e) {
                    expected_gamma += 0.5 * inverse.data[a][e]
                        * (dg.data[b][e][c] + dg.data[c][e][b] - dg.data[e][b][c]);
                }
                check_close(gamma.data[a][b][c], expected_gamma, "connection from metric", 2.e-7);
                for (int d = 0; d < 4; ++d) {
                    check_close(lower.data[a][b][c][d], -lower.data[b][a][c][d], "first antisymmetry");
                    check_close(lower.data[a][b][c][d], -lower.data[a][b][d][c], "last antisymmetry");
                    check_close(lower.data[a][b][c][d], lower.data[c][d][a][b], "pair exchange");
                    check_close(lower.data[a][b][c][d] + lower.data[a][c][d][b]
                                + lower.data[a][d][b][c], 0.0, "Bianchi identity");
                    double expected_r = d_gamma.data[c][a][d][b] - d_gamma.data[d][a][c][b];
                    for (int e = 0; e < 4; ++e) {
                        expected_r += gamma.data[a][c][e] * gamma.data[e][d][b]
                                    - gamma.data[a][d][e] * gamma.data[e][c][b];
                    }
                    check_close(upper.data[a][b][c][d], expected_r, "curvature from connection", 2.e-7);
                    for (int i = 0; i < 4; ++i) {
                        for (int j = 0; j < 4; ++j) {
                            for (int k = 0; k < 4; ++k) {
                                for (int l = 0; l < 4; ++l) {
                                    kretschmann += lower.data[a][b][c][d] * lower.data[i][j][k][l]
                                        * inverse.data[a][i] * inverse.data[b][j]
                                        * inverse.data[c][k] * inverse.data[d][l];
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    check_close(kretschmann, 48.0 * mass * mass / std::pow(radius, 6)
                + 8.0 * lambda * lambda / 3.0, "Kretschmann scalar");

    // Reusing prefilled output storage must not accumulate old components.
    const tens4444 previous = upper;
    metric.riemann_4d_uddd(x, upper);
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                for (int d = 0; d < 4; ++d) {
                    check_close(upper.data[a][b][c][d], previous.data[a][b][c][d], "output overwrite");
                }
            }
        }
    }
}

} // namespace

int main() {
    for (bool squared : {false, true}) {
        for (double shear : {0.0, 0.4}) {
            for (double mass : {0.0, 0.7}) {
                for (double lambda : {0.0, 0.02}) {
                    const StaticBackground metric(mass, lambda, shear, squared);
                    Vec4 x;
                    x.data = {{0.3, squared ? 2.0 : 4.0, 1.1, 0.7}};
                    check_geometry(metric, x, mass, lambda);
                }
            }
        }
    }
    const ExpandingBackground expanding(0.1);
    Vec4 x;
    x.data = {{0.3, 4.0, 1.1, 0.7}};
    check_geometry(expanding, x, 0.0, 0.03);
    std::cout << "Passed 17 background geometry cases.\n";
}
