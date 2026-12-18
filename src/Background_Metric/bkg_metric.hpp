#ifndef METRIC_BASE_CLASS_HPP
#define METRIC_BASE_CLASS_HPP

#include "../Basic_Structs/tensors.hpp"

#include <cmath>
#include <string>
#include <vector>

class Metric {
public:
    static constexpr int NDIM = 4;
    static constexpr int BDIM = 2;
    static constexpr int SDIM = 3;

    virtual ~Metric() = default;

    virtual std::string name() const = 0;

    virtual void coordinate_names(std::vector<std::string> &coord_names) const = 0;

    // Two-dimensional orbit-space metric and its volume factor.
    virtual void alpha_dd(const Vec2& x, tens22& alpha) const = 0;

    virtual void alpha_uu(const Vec2& x, tens22& alpha_inv) const = 0;

    virtual double sqrt_minus_alpha(const Vec2& x) const = 0;

    // Coordinate derivatives: output[k][a][b] = partial_k alpha_ab,
    // output[k][l][a][b] = partial_k partial_l alpha_ab.
    virtual void partial_alpha_ddd(const Vec2& x, tens222& d_alpha) const = 0;

    virtual void partial2_alpha_dddd(const Vec2& x, tens2222& dd_alpha) const = 0;

    // Areal radius and derivatives with the alpha-compatible connection D.
    virtual double r(const Vec2& x) const = 0;

    // output[a] = D_a r = partial_a r.
    virtual void D_d_r(const Vec2& x, Vec2& dr) const = 0;

    // output[a][b] = partial_a partial_b r, before connection terms.
    virtual void partial2_r_dd(const Vec2& x, tens22& dd_r) const = 0;

    // output[a] = D^a r = alpha^{ab} D_b r.
    virtual void D_u_r(const Vec2& x, Vec2& dr_up) const {
        tens22 alpha_inv;
        Vec2 dr;
        alpha_uu(x, alpha_inv);
        D_d_r(x, dr);
        dr_up = Vec2{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                dr_up.data[a] += alpha_inv.data[a][b] * dr.data[b];
            }
        }
    }

    // output[a][b] = D_a D_b r.
    virtual void D_dd_r(const Vec2& x, tens22& hessian_r) const {
        tens222 gamma;
        Vec2 dr;
        christoffel_2d_udd(x, gamma);
        D_d_r(x, dr);
        partial2_r_dd(x, hessian_r);
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    hessian_r.data[a][b] -= gamma.data[c][a][b] * dr.data[c];
                }
            }
        }
    }

    // alpha^{ab} (D_a r)(D_b r) and alpha^{ab} D_a D_b r.
    virtual double D_r_squared(const Vec2& x) const {
        Vec2 dr, dr_up;
        D_d_r(x, dr);
        D_u_r(x, dr_up);
        double result = 0.0;
        for (int a = 0; a < BDIM; ++a) {
            result += dr.data[a] * dr_up.data[a];
        }
        return result;
    }

    virtual double box_r(const Vec2& x) const {
        tens22 alpha_inv, hessian;
        alpha_uu(x, alpha_inv);
        D_dd_r(x, hessian);
        double result = 0.0;
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                result += alpha_inv.data[a][b] * hessian.data[a][b];
            }
        }
        return result;
    }

    // Two-dimensional connection and curvature of alpha_ab.
    // output[a][b][c] = Gamma^a_{bc}[alpha].
    virtual void christoffel_2d_udd(const Vec2& x, tens222& gamma) const {
        tens22 alpha_inv;
        tens222 d_alpha;
        alpha_uu(x, alpha_inv);
        partial_alpha_ddd(x, d_alpha);
        gamma = tens222{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int e = 0; e < BDIM; ++e) {
                        gamma.data[a][b][c] += 0.5 * alpha_inv.data[a][e]
                            * (d_alpha.data[b][e][c] + d_alpha.data[c][e][b]
                               - d_alpha.data[e][b][c]);
                    }
                }
            }
        }
    }

    // output[k][a][b][c] = partial_k Gamma^a_{bc}[alpha].
    virtual void partial_christoffel_2d_dudd(const Vec2& x, tens2222& d_gamma) const {
        tens22 alpha_inv;
        tens222 d_alpha, d_alpha_inv;
        tens2222 dd_alpha;
        alpha_uu(x, alpha_inv);
        partial_alpha_ddd(x, d_alpha);
        partial2_alpha_dddd(x, dd_alpha);
        for (int k = 0; k < BDIM; ++k) {
            for (int a = 0; a < BDIM; ++a) {
                for (int b = 0; b < BDIM; ++b) {
                    for (int m = 0; m < BDIM; ++m) {
                        for (int n = 0; n < BDIM; ++n) {
                            d_alpha_inv.data[k][a][b] -= alpha_inv.data[a][m]
                                * alpha_inv.data[b][n] * d_alpha.data[k][m][n];
                        }
                    }
                }
            }
        }
        d_gamma = tens2222{};
        for (int k = 0; k < BDIM; ++k) {
            for (int a = 0; a < BDIM; ++a) {
                for (int b = 0; b < BDIM; ++b) {
                    for (int c = 0; c < BDIM; ++c) {
                        for (int e = 0; e < BDIM; ++e) {
                            d_gamma.data[k][a][b][c] += 0.5 * (
                                d_alpha_inv.data[k][a][e]
                                * (d_alpha.data[b][e][c] + d_alpha.data[c][e][b]
                                   - d_alpha.data[e][b][c])
                                + alpha_inv.data[a][e]
                                * (dd_alpha.data[k][b][e][c] + dd_alpha.data[k][c][e][b]
                                   - dd_alpha.data[k][e][b][c]));
                        }
                    }
                }
            }
        }
    }

    // output[a][b][c][d] = R^a_{bcd}[alpha].
    virtual void riemann_2d_uddd(const Vec2& x, tens2222& riemann) const {
        tens222 gamma;
        tens2222 d_gamma;
        christoffel_2d_udd(x, gamma);
        partial_christoffel_2d_dudd(x, d_gamma);
        riemann = tens2222{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int d = 0; d < BDIM; ++d) {
                        double value = d_gamma.data[c][a][d][b]
                                     - d_gamma.data[d][a][c][b];
                        for (int e = 0; e < BDIM; ++e) {
                            value += gamma.data[a][c][e] * gamma.data[e][d][b]
                                   - gamma.data[a][d][e] * gamma.data[e][c][b];
                        }
                        riemann.data[a][b][c][d] = value;
                    }
                }
            }
        }
    }

    // output[a][b][c][d] = alpha_ae R^e_{bcd}[alpha].
    virtual void riemann_2d_dddd(const Vec2& x, tens2222& riemann) const {
        tens22 alpha;
        tens2222 raised;
        alpha_dd(x, alpha);
        riemann_2d_uddd(x, raised);
        riemann = tens2222{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int d = 0; d < BDIM; ++d) {
                        for (int e = 0; e < BDIM; ++e) {
                            riemann.data[a][b][c][d] += alpha.data[a][e]
                                * raised.data[e][b][c][d];
                        }
                    }
                }
            }
        }
    }

    virtual void ricci_2d_dd(const Vec2& x, tens22& ricci) const {
        tens2222 riemann;
        riemann_2d_uddd(x, riemann);
        ricci = tens22{};
        for (int b = 0; b < BDIM; ++b) {
            for (int d = 0; d < BDIM; ++d) {
                for (int a = 0; a < BDIM; ++a) {
                    ricci.data[b][d] += riemann.data[a][b][a][d];
                }
            }
        }
    }

    virtual double ricci_scalar_2d(const Vec2& x) const {
        tens22 alpha_inv, ricci;
        alpha_uu(x, alpha_inv);
        ricci_2d_dd(x, ricci);
        double result = 0.0;
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                result += alpha_inv.data[a][b] * ricci.data[a][b];
            }
        }
        return result;
    }

    // Oriented two-dimensional volume form, useful for odd-parity theory.
    // epsilon_01 = +sqrt(-det alpha); raise both indices with alpha^{ab}.
    virtual void epsilon_2d_dd(const Vec2& x, tens22& epsilon) const {
        epsilon = tens22{};
        epsilon.data[0][1] = sqrt_minus_alpha(x);
        epsilon.data[1][0] = -epsilon.data[0][1];
    }

    virtual void epsilon_2d_uu(const Vec2& x, tens22& epsilon) const {
        epsilon = tens22{};
        epsilon.data[0][1] = -1.0 / sqrt_minus_alpha(x);
        epsilon.data[1][0] = -epsilon.data[0][1];
    }

    // Full four-dimensional background metric:
    // g_bar_ab = alpha_ab, g_bar_aB = 0, g_bar_AB = r^2 Omega_AB,
    // where Omega_AB = diag(1, sin(theta)^2).
    virtual void g_dd(const Vec4& x, tens44& g) const {
        const Vec2 base = base_coordinates(x);
        tens22 alpha;
        alpha_dd(base, alpha);
        const double radius = r(base);
        const double sine = std::sin(x.data[2]);
        g = tens44{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                g.data[a][b] = alpha.data[a][b];
            }
        }
        g.data[2][2] = radius * radius;
        g.data[3][3] = radius * radius * sine * sine;
    }

    virtual void g_uu(const Vec4& x, tens44& g_inv) const {
        const Vec2 base = base_coordinates(x);
        tens22 alpha_inv;
        alpha_uu(base, alpha_inv);
        const double radius = r(base);
        const double sine = std::sin(x.data[2]);
        g_inv = tens44{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                g_inv.data[a][b] = alpha_inv.data[a][b];
            }
        }
        g_inv.data[2][2] = 1.0 / (radius * radius);
        g_inv.data[3][3] = 1.0 / (radius * radius * sine * sine);
    }

    // sqrt(-det g_bar) = sqrt(-det alpha) r^2 sin(theta).
    virtual double sqrt_minus_g(const Vec4& x) const {
        const Vec2 base = base_coordinates(x);
        const double radius = r(base);
        return sqrt_minus_alpha(base) * radius * radius * std::sin(x.data[2]);
    }

    // output[mu][nu][rho] = Gamma_bar^mu_{nu rho}, as in Eq. (3).
    virtual void christoffel_4d_udd(const Vec4& x, tens444& gamma) const {
        const Vec2 base = base_coordinates(x);
        tens222 base_gamma;
        Vec2 dr, dr_up;
        christoffel_2d_udd(base, base_gamma);
        D_d_r(base, dr);
        D_u_r(base, dr_up);
        const double radius = r(base);
        const double sine = std::sin(x.data[2]);
        const double cosine = std::cos(x.data[2]);
        const std::array<double, 2> omega{{1.0, sine * sine}};
        gamma = tens444{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    gamma.data[a][b][c] = base_gamma.data[a][b][c];
                }
            }
            for (int A = 0; A < BDIM; ++A) {
                gamma.data[a][A + 2][A + 2] = -radius * dr_up.data[a] * omega[A];
                gamma.data[A + 2][a][A + 2] = dr.data[a] / radius;
                gamma.data[A + 2][A + 2][a] = dr.data[a] / radius;
            }
        }
        gamma.data[2][3][3] = -sine * cosine;
        gamma.data[3][2][3] = cosine / sine;
        gamma.data[3][3][2] = cosine / sine;
    }

    // output[mu][nu][rho][sigma] = R_bar^mu_{nu rho sigma},
    // the background curvature entering Eq. (7).
    virtual void riemann_4d_uddd(const Vec4& x, tens4444& riemann) const {
        tens44 g_inv;
        tens4444 lowered;
        g_uu(x, g_inv);
        riemann_4d_dddd(x, lowered);
        riemann = tens4444{};
        for (int mu = 0; mu < NDIM; ++mu) {
            for (int nu = 0; nu < NDIM; ++nu) {
                for (int rho = 0; rho < NDIM; ++rho) {
                    for (int sigma = 0; sigma < NDIM; ++sigma) {
                        for (int lambda = 0; lambda < NDIM; ++lambda) {
                            riemann.data[mu][nu][rho][sigma] += g_inv.data[mu][lambda]
                                * lowered.data[lambda][nu][rho][sigma];
                        }
                    }
                }
            }
        }
    }

    // output[mu][nu][rho][sigma] = g_bar_{mu lambda}
    //                              R_bar^lambda_{nu rho sigma}.
    virtual void riemann_4d_dddd(const Vec4& x, tens4444& riemann) const {
        const Vec2 base = base_coordinates(x);
        tens2222 base_riemann;
        tens22 hessian;
        riemann_2d_dddd(base, base_riemann);
        D_dd_r(base, hessian);
        const double radius = r(base);
        const double sine = std::sin(x.data[2]);
        const std::array<double, 2> omega{{1.0, sine * sine}};
        riemann = tens4444{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int d = 0; d < BDIM; ++d) {
                        riemann.data[a][b][c][d] = base_riemann.data[a][b][c][d];
                    }
                }
            }
        }

        // R_{a B c D} = -r (D_a D_c r) Omega_{BD}, plus antisymmetries.
        for (int a = 0; a < BDIM; ++a) {
            for (int c = 0; c < BDIM; ++c) {
                for (int B = 0; B < BDIM; ++B) {
                    const int j = B + 2;
                    const double value = -radius * hessian.data[a][c] * omega[B];
                    riemann.data[a][j][c][j] = value;
                    riemann.data[j][a][c][j] = -value;
                    riemann.data[a][j][j][c] = -value;
                    riemann.data[j][a][j][c] = value;
                }
            }
        }

        // R_{ABCD} = r^2 (1 - D_a r D^a r)
        //             * (Omega_{AC} Omega_{BD} - Omega_{AD} Omega_{BC}).
        const double angular = radius * radius * (1.0 - D_r_squared(base))
                             * omega[0] * omega[1];
        riemann.data[2][3][2][3] = angular;
        riemann.data[3][2][2][3] = -angular;
        riemann.data[2][3][3][2] = -angular;
        riemann.data[3][2][3][2] = angular;
    }

    // These vanish for a vacuum Schwarzschild background, but not for a
    // general spherically symmetric geometry. The 2D Ricci need not vanish.
    virtual void ricci_4d_dd(const Vec4& x, tens44& ricci) const {
        tens4444 riemann;
        riemann_4d_uddd(x, riemann);
        ricci = tens44{};
        for (int nu = 0; nu < NDIM; ++nu) {
            for (int sigma = 0; sigma < NDIM; ++sigma) {
                for (int mu = 0; mu < NDIM; ++mu) {
                    ricci.data[nu][sigma] += riemann.data[mu][nu][mu][sigma];
                }
            }
        }
    }

    virtual double ricci_scalar_4d(const Vec4& x) const {
        tens44 g_inv, ricci;
        g_uu(x, g_inv);
        ricci_4d_dd(x, ricci);
        double result = 0.0;
        for (int mu = 0; mu < NDIM; ++mu) {
            for (int nu = 0; nu < NDIM; ++nu) {
                result += g_inv.data[mu][nu] * ricci.data[mu][nu];
            }
        }
        return result;
    }

private:
    static Vec2 base_coordinates(const Vec4& x) {
        Vec2 base;
        base.data[0] = x.data[0];
        base.data[1] = x.data[1];
        return base;
    }
};

#endif
