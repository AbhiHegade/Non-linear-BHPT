#ifndef SCHWARZSCHILD_HYPER_HPP
#define SCHWARZSCHILD_HYPER_HPP

#include "bkg_metric.hpp"

// Physical areal radius, with tau=t-H(rfunc) and a=2M:
// H(rfunc)=rfunc+2a log(rfunc/a)-a log(rfunc/a-1) (hyperboloidal minimal gauge).
// The boost f H' and metric remain regular at rfunc=a; H itself does not.
class Schwarzschild_Hyperboloidal : public Metric {
public:
    explicit Schwarzschild_Hyperboloidal(double mass = 1.0);
    ~Schwarzschild_Hyperboloidal() override;

    double M;

    std::string name() const override;
    void coordinate_names(std::vector<std::string>& coord_names) const override;

    void alpha_dd(const Vec2& x, tens22& alpha) const override;
    void alpha_uu(const Vec2& x, tens22& alpha_inv) const override;
    double sqrt_minus_alpha(const Vec2& x) const override;

    double rfunc(const Vec2& x) const override;
    void D_d_r(const Vec2& x, Vec2& dr) const override;
    void partial2_r_dd(const Vec2& x, tens22& dd_r) const override;
    double ricci_scalar_2d(const Vec2& x) const override;
    void christoffel_2d_udd(const Vec2& x, tens222& gamma) const override;

    // Coefficients used by the linear master equations.
    double horizon_radius() const;

private:
};

#endif
