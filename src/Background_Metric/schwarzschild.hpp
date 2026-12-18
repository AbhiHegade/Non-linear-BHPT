#ifndef SCHWARZSCHILD_HPP
#define SCHWARZSCHILD_HPP

#include "bkg_metric.hpp"

#include <stdexcept>

// Uncompactified minimal-gauge slicing: tau = t - h(r), a = 2M,
// h(r) = r + 2a log(r/a) - a log(r/a - 1).
// H = f h' = 1 - 2(a/r)^2, A = (1-H^2)/f = 4(a/r)^2(1+a/r).
// alpha = {{-f,-H},{-H,A}}, det(alpha) = -1.
// The metric coefficients are regular at the future horizon r = a, even
// though h and Schwarzschild t separately diverge there. No radial mapping
// or conformal rescaling is used. Coordinates are (tau,r,theta,phi).
class Schwarzschild : public Metric {
public:
    explicit Schwarzschild(double mass) : mass_(mass) {
        if (!std::isfinite(mass_) || mass_ <= 0.0) {
            throw std::invalid_argument("Schwarzschild mass must be positive and finite");
        }
    }

    double mass() const { return mass_; }
    double horizon_radius() const { return 2.0 * mass_; }
    std::string name() const override { return "Schwarzschild (hyperboloidal minimal gauge)"; }
    void coordinate_names(std::vector<std::string>& names) const override {
        names = {"tau", "r", "theta", "phi"};
    }

    double f(double radius) const { return 1.0 - horizon_radius() / radius; }
    double df(double radius) const { return horizon_radius() / (radius * radius); }
    double boost(double radius) const {
        const double s = horizon_radius() / radius;
        return 1.0 - 2.0 * s * s;
    }
    double dboost(double radius) const {
        const double s = horizon_radius() / radius;
        return 4.0 * s * s / radius;
    }
    double radial_coefficient(double radius) const {
        const double s = horizon_radius() / radius;
        return 4.0 * s * s * (1.0 + s);
    }
    double height(double radius) const {
        if (!std::isfinite(radius) || radius <= horizon_radius()) {
            throw std::invalid_argument("The height function requires r > 2M");
        }
        const double a = horizon_radius();
        return radius + 2.0 * a * std::log(radius / a) - a * std::log((radius - a) / a);
    }
    double height_derivative(double radius) const {
        if (!std::isfinite(radius) || radius <= horizon_radius()) {
            throw std::invalid_argument("The height derivative requires r > 2M");
        }
        return boost(radius) / f(radius);
    }

    void alpha_dd(const Vec2& x, tens22& alpha) const override {
        const double radius = x.data[1];
        alpha.data[0][0] = -f(radius);
        alpha.data[0][1] = alpha.data[1][0] = -boost(radius);
        alpha.data[1][1] = radial_coefficient(radius);
    }
    void alpha_uu(const Vec2& x, tens22& inverse) const override {
        const double radius = x.data[1];
        inverse.data[0][0] = -radial_coefficient(radius);
        inverse.data[0][1] = inverse.data[1][0] = -boost(radius);
        inverse.data[1][1] = f(radius);
    }
    double sqrt_minus_alpha(const Vec2&) const override { return 1.0; }

    void partial_alpha_ddd(const Vec2& x, tens222& derivative) const override {
        const double radius = x.data[1];
        const double s = horizon_radius() / radius;
        derivative = tens222{};
        derivative.data[1][0][0] = -df(radius);
        derivative.data[1][0][1] = derivative.data[1][1][0] = -dboost(radius);
        derivative.data[1][1][1] = -(8.0 * s * s + 12.0 * s * s * s) / radius;
    }
    void partial2_alpha_dddd(const Vec2& x, tens2222& derivative) const override {
        const double radius = x.data[1];
        const double s = horizon_radius() / radius;
        derivative = tens2222{};
        derivative.data[1][1][0][0] = 2.0 * s / (radius * radius);
        derivative.data[1][1][0][1] = derivative.data[1][1][1][0]
            = 12.0 * s * s / (radius * radius);
        derivative.data[1][1][1][1] = (24.0 * s * s + 48.0 * s * s * s) / (radius * radius);
    }
    double r(const Vec2& x) const override { return x.data[1]; }
    void D_d_r(const Vec2&, Vec2& dr) const override {
        dr.data = {{0.0, 1.0}};
    }
    void partial2_r_dd(const Vec2&, tens22& dd_r) const override {
        dd_r = tens22{};
    }

private:
    double mass_;
};

#endif
