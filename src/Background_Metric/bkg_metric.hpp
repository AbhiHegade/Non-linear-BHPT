#ifndef METRIC_BASE_CLASS_HPP
#define METRIC_BASE_CLASS_HPP

#include "../Geometry_Operations/geometry.hpp"

#include <cmath>
#include <string>
#include <vector>

// Spherically symmetric 2+2 geometry: g = alpha_ab dx^a dx^b + rfunc^2 dOmega^2.
// The connection and curvature blocks use Appendix A.1 of
// https://arxiv.org/pdf/2211.08477 (A1-A8, A12, A13, A16).
// Each concrete background supplies the 2D connection and Ricci scalar R[alpha].
class Metric {
public:

//=====================================================================================
    static constexpr int BDIM = 2;
    static constexpr int ADIM = 2;
    static constexpr int NDIM = 4;

    virtual ~Metric() = default;

    virtual std::string name() const = 0;

    virtual void coordinate_names(std::vector<std::string> &coord_names) const = 0;

    virtual void alpha_dd(const Vec2& x, tens22& alpha) const = 0;

    virtual void alpha_uu(const Vec2& x, tens22& alpha_inv) const = 0;

    virtual double sqrt_minus_alpha(const Vec2& x) const = 0;

    virtual double rfunc(const Vec2& x) const = 0;

    // output[a] = D_a rfunc = partial_a rfunc.
    virtual void D_d_r(const Vec2& x, Vec2& dr) const = 0;

    // output[a][b] = partial_a partial_b rfunc, before connection terms.
    virtual void partial2_r_dd(const Vec2& x, tens22& dd_r) const = 0;

    // User-supplied R; all curvature identities below use this scalar.
    virtual double ricci_scalar_2d(const Vec2& x) const = 0;

    virtual void christoffel_2d_udd(const Vec2& x, tens222& gamma) const = 0;

//=====================================================================================

    // output[a] = D^a rfunc = alpha^{ab} D_b rfunc.
    virtual void D_u_r(const Vec2& x, Vec2& dr_up) const {
        tens22 alpha_inv;
        Vec2 dr;
        alpha_uu(x, alpha_inv);
        D_d_r(x, dr);
        to_upper(dr, dr_up, alpha_inv);
    }

    // output[a][b] = D_a D_b rfunc.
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

    // alpha^{ab} (D_a rfunc)(D_b rfunc) and alpha^{ab} D_a D_b rfunc.
    virtual double D_r_squared(const Vec2& x) const {
        Vec2 dr, dr_up;
        D_d_r(x, dr);
        D_u_r(x, dr_up);
        return inner_product_ud(dr_up, dr);
    }

    virtual double box_r(const Vec2& x) const {
        tens22 alpha_inv, hessian;
        alpha_uu(x, alpha_inv);
        D_dd_r(x, hessian);
        return trace(hessian, alpha_inv);
    }

//=====================================================================================
    // output[a][b][c][d] = R^a_{bcd}[alpha].
    virtual void riemann_2d_uddd(const Vec2& x, tens2222& riemann) const {
        tens22 alpha;
        alpha_dd(x, alpha);
        const double curvature = 0.5 * ricci_scalar_2d(x);
        // Eq. (A6), with its first index raised:
        // R^a_{bcd} = (R/2)(delta^a_c alpha_bd - delta^a_d alpha_bc).
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int d = 0; d < BDIM; ++d) {
                        riemann.data[a][b][c][d] = curvature
                            * ((a == c ? alpha.data[b][d] : 0.0)
                               - (a == d ? alpha.data[b][c] : 0.0));
                    }
                }
            }
        }
    }

    // output[a][b][c][d] = alpha_ae R^e_{bcd}[alpha].
    virtual void riemann_2d_dddd(const Vec2& x, tens2222& riemann) const {
        tens22 alpha;
        alpha_dd(x, alpha);
        const double curvature = 0.5 * ricci_scalar_2d(x);
        // Eq. (A6): R_abcd = (R/2)(alpha_ac alpha_bd - alpha_ad alpha_bc).
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int d = 0; d < BDIM; ++d) {
                        riemann.data[a][b][c][d] = curvature
                            * (alpha.data[a][c] * alpha.data[b][d] - alpha.data[a][d] * alpha.data[b][c]);
                    }
                }
            }
        }
    }

    virtual void ricci_2d_dd(const Vec2& x, tens22& ricci) const {
        alpha_dd(x, ricci);
        const double curvature = 0.5 * ricci_scalar_2d(x);
        // In two dimensions R_ab = (R/2) alpha_ab.
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                ricci.data[a][b] *= curvature;
            }
        }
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

    // Unit-sphere geometry in standard angular coordinates (theta,phi),
    // with 0 < theta < pi. Local angular indices A,B=0,1 correspond to
    // theta,phi; their four-dimensional slots are A+BDIM and B+BDIM.
    void Omega_dd(const Vec2& angles, tens22& omega) const {
        const double sine = std::sin(angles.data[0]);
        omega = tens22{};
        omega.data[0][0] = 1.0;
        omega.data[1][1] = sine * sine;
    }

    void Omega_uu(const Vec2& angles, tens22& omega_inv) const {
        const double sine = std::sin(angles.data[0]);
        omega_inv = tens22{};
        omega_inv.data[0][0] = 1.0;
        omega_inv.data[1][1] = 1.0 / (sine * sine);
    }

    double sqrt_det_Omega(const Vec2& angles) const {
        return std::sin(angles.data[0]);
    }

    // (s)Gamma^A_{BC}, used in Eq. (A4).
    void christoffel_sphere_udd(const Vec2& angles, tens222& gamma) const {
        const double sine = std::sin(angles.data[0]);
        const double cosine = std::cos(angles.data[0]);
        gamma = tens222{};
        gamma.data[0][1][1] = -sine * cosine;
        gamma.data[1][0][1] = gamma.data[1][1][0] = cosine / sine;
    }

    // Full four-dimensional background metric:
    // g_bar_ab = alpha_ab, g_bar_aB = 0, g_bar_AB = rfunc^2 Omega_AB,
    // where Omega_AB = diag(1, sin(theta)^2).
    virtual void g_dd(const Vec4& x, tens44& g) const {
        const Vec2 base = base_coordinates(x);
        tens22 alpha, omega;
        alpha_dd(base, alpha);
        Omega_dd(angular_coordinates(x), omega);
        const double radius = rfunc(base);
        g = tens44{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                g.data[a][b] = alpha.data[a][b];
            }
        }
        for (int A = 0; A < ADIM; ++A) {
            for (int B = 0; B < ADIM; ++B) {
                g.data[A + BDIM][B + BDIM] = radius * radius * omega.data[A][B];
            }
        }
    }

    virtual void g_uu(const Vec4& x, tens44& g_inv) const {
        const Vec2 base = base_coordinates(x);
        tens22 alpha_inv, omega_inv;
        alpha_uu(base, alpha_inv);
        Omega_uu(angular_coordinates(x), omega_inv);
        const double radius = rfunc(base);
        g_inv = tens44{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                g_inv.data[a][b] = alpha_inv.data[a][b];
            }
        }
        for (int A = 0; A < ADIM; ++A) {
            for (int B = 0; B < ADIM; ++B) {
                g_inv.data[A + BDIM][B + BDIM] = omega_inv.data[A][B] / (radius * radius);
            }
        }
    }

    // sqrt(-det g_bar) = sqrt(-det alpha) rfunc^2 sin(theta).
    virtual double sqrt_minus_g(const Vec4& x) const {
        const Vec2 base = base_coordinates(x);
        const double radius = rfunc(base);
        return sqrt_minus_alpha(base) * radius * radius * sqrt_det_Omega(angular_coordinates(x));
    }

    // Eqs. (A1)-(A5): output[mu][nu][rho] = Gamma_bar^mu_{nu rho}.
    virtual void christoffel_4d_udd(const Vec4& x, tens444& gamma) const {
        const Vec2 base = base_coordinates(x);
        const Vec2 angles = angular_coordinates(x);
        tens222 base_gamma, sphere_gamma;
        tens22 omega;
        Vec2 dr, dr_up;
        christoffel_2d_udd(base, base_gamma);
        christoffel_sphere_udd(angles, sphere_gamma);
        Omega_dd(angles, omega);
        D_d_r(base, dr);
        D_u_r(base, dr_up);
        const double radius = rfunc(base);
        gamma = tens444{};
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                for (int c = 0; c < BDIM; ++c) {
                    gamma.data[a][b][c] = base_gamma.data[a][b][c];
                }
            }
            for (int A = 0; A < ADIM; ++A) {
                for (int B = 0; B < ADIM; ++B) {
                    // (A2): Gamma^a_{AB} = -rfunc D^a rfunc Omega_AB.
                    gamma.data[a][A + BDIM][B + BDIM] = -radius * dr_up.data[a] * omega.data[A][B];
                    // (A3): Gamma^A_{Ba} = delta^A_B D_a rfunc / rfunc.
                    const double mixed = A == B ? dr.data[a] / radius : 0.0;
                    gamma.data[A + BDIM][B + BDIM][a] = mixed;
                    gamma.data[A + BDIM][a][B + BDIM] = mixed;
                }
            }
        }
        for (int A = 0; A < ADIM; ++A) {
            for (int B = 0; B < ADIM; ++B) {
                for (int C = 0; C < ADIM; ++C) {
                    gamma.data[A + BDIM][B + BDIM][C + BDIM] = sphere_gamma.data[A][B][C];
                }
            }
        }
    }

    virtual void riemann_4d_dddd(const Vec4& x, tens4444& riemann) const {
        const Vec2 base = base_coordinates(x);
        tens2222 base_riemann;
        tens22 hessian, omega;
        riemann_2d_dddd(base, base_riemann);
        D_dd_r(base, hessian);
        Omega_dd(angular_coordinates(x), omega);
        const double radius = rfunc(base);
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

        // Eq. (A7): R_{a B c D} = -rfunc (D_a D_c rfunc) Omega_{BD}, plus antisymmetries.
        for (int a = 0; a < BDIM; ++a) {
            for (int B = 0; B < ADIM; ++B) {
                for (int c = 0; c < BDIM; ++c) {
                    for (int D = 0; D < ADIM; ++D) {
                        // R_{a B c D}
                        riemann.data[a][B + BDIM][c][D + BDIM]
                            = -radius * hessian.data[a][c] * omega.data[B][D];
                        // R_{B a c D}
                        riemann.data[B + BDIM][a][c][D + BDIM]
                            = radius * hessian.data[a][c] * omega.data[B][D];
                        // R_{a B D c}
                        riemann.data[a][B + BDIM][D + BDIM][c]
                            = radius * hessian.data[a][c] * omega.data[B][D];
                        // R_{B a D c}
                        riemann.data[B + BDIM][a][D + BDIM][c]
                            = -radius * hessian.data[a][c] * omega.data[B][D];
                    }
                }
            }
        }

        // Eq. (A8): R_{ABCD} = rfunc^2 (1 - D_a rfunc D^a rfunc)
        //             * (Omega_{AC} Omega_{BD} - Omega_{AD} Omega_{BC}).
        const double angular = radius * radius * (1.0 - D_r_squared(base));
        for (int A = 0; A < ADIM; ++A) {
            for (int B = 0; B < ADIM; ++B) {
                for (int C = 0; C < ADIM; ++C) {
                    for (int D = 0; D < ADIM; ++D) {
                        riemann.data[A + BDIM][B + BDIM][C + BDIM][D + BDIM] = angular
                            * (omega.data[A][C] * omega.data[B][D] - omega.data[A][D] * omega.data[B][C]);
                    }
                }
            }
        }
    }

    // These vanish for a vacuum Schwarzschild background, but not for a
    // general spherically symmetric geometry. The 2D Ricci need not vanish.
    virtual void ricci_4d_dd(const Vec4& x, tens44& ricci) const {
        const Vec2 base = base_coordinates(x);
        tens22 alpha, hessian, omega;
        alpha_dd(base, alpha);
        D_dd_r(base, hessian);
        Omega_dd(angular_coordinates(x), omega);
        const double radius = rfunc(base);
        const double curvature = 0.5 * ricci_scalar_2d(base);
        ricci = tens44{};
        // Eq. (A12): R_ab[g] = (R[alpha]/2) alpha_ab - (2/rfunc) D_a D_b rfunc.
        for (int a = 0; a < BDIM; ++a) {
            for (int b = 0; b < BDIM; ++b) {
                ricci.data[a][b] = curvature * alpha.data[a][b] - 2.0 * hessian.data[a][b] / radius;
            }
        }
        // Eq. (A13): R_AB[g] = (1 - D_a rfunc D^a rfunc - rfunc box(rfunc)) Omega_AB.
        const double angular = 1.0 - D_r_squared(base) - radius * box_r(base);
        for (int A = 0; A < ADIM; ++A) {
            for (int B = 0; B < ADIM; ++B) {
                ricci.data[A + BDIM][B + BDIM] = angular * omega.data[A][B];
            }
        }
    }

    virtual double ricci_scalar_4d(const Vec4& x) const {
        const Vec2 base = base_coordinates(x);
        const double radius = rfunc(base);
        // Eq. (A16): R[g] = R[alpha] + 2(1-(Dr)^2)/rfunc^2 - 4 box(rfunc)/rfunc.
        return ricci_scalar_2d(base) + 2.0 * (1.0 - D_r_squared(base)) / (radius * radius)
             - 4.0 * box_r(base) / radius;
    }

private:
    static Vec2 angular_coordinates(const Vec4& x) {
        Vec2 angles;
        angles.data[0] = x.data[BDIM];
        angles.data[1] = x.data[BDIM + 1];
        return angles;
    }

    static Vec2 base_coordinates(const Vec4& x) {
        Vec2 base;
        base.data[0] = x.data[0];
        base.data[1] = x.data[1];
        return base;
    }
};

#endif
