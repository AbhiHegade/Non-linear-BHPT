#ifndef GEOMETRY_OPERATIONS_HPP
#define GEOMETRY_OPERATIONS_HPP

#include "../Basic_Structs/tensors.hpp"

// Two-dimensional spacetime: alpha_ab and its inverse alpha^{ab}.
// Four-dimensional spacetime: g_{mu nu} and its inverse g^{mu nu}.
// Metrics are supplied explicitly; these operations do not evaluate a
// background or invert a metric. Inner products retain their Lorentzian sign.
// Output vectors are fully overwritten. Input and output may be the same object.

// v_a = alpha_ab v^b.
inline void to_lower(const Vec2& vu, Vec2& vd, const tens22& alpha_dd) {
    Vec2 result;
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            result.data[a] += alpha_dd.data[a][b] * vu.data[b];
        }
    }
    vd = result;
}

// v^a = alpha^{ab} v_b.
inline void to_upper(const Vec2& vd, Vec2& vu, const tens22& alpha_uu) {
    Vec2 result;
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            result.data[a] += alpha_uu.data[a][b] * vd.data[b];
        }
    }
    vu = result;
}

// v_mu = g_{mu nu} v^nu.
inline void to_lower(const Vec4& vu, Vec4& vd, const tens44& g_dd) {
    Vec4 result;
    for (int mu = 0; mu < 4; ++mu) {
        for (int nu = 0; nu < 4; ++nu) {
            result.data[mu] += g_dd.data[mu][nu] * vu.data[nu];
        }
    }
    vd = result;
}

// v^mu = g^{mu nu} v_nu.
inline void to_upper(const Vec4& vd, Vec4& vu, const tens44& g_uu) {
    Vec4 result;
    for (int mu = 0; mu < 4; ++mu) {
        for (int nu = 0; nu < 4; ++nu) {
            result.data[mu] += g_uu.data[mu][nu] * vd.data[nu];
        }
    }
    vu = result;
}

// v1^a v2_a.
inline double inner_product_ud(const Vec2& v1u, const Vec2& v2d) {
    double result = 0.0;
    for (int a = 0; a < 2; ++a) {
        result += v1u.data[a] * v2d.data[a];
    }
    return result;
}

// alpha_ab v1^a v2^b.
inline double inner_product_uu(const Vec2& v1u, const Vec2& v2u, const tens22& alpha_dd) {
    Vec2 v2d;
    to_lower(v2u, v2d, alpha_dd);
    return inner_product_ud(v1u, v2d);
}

// alpha^{ab} v1_a v2_b.
inline double inner_product_dd(const Vec2& v1d, const Vec2& v2d, const tens22& alpha_uu) {
    Vec2 v2u;
    to_upper(v2d, v2u, alpha_uu);
    return inner_product_ud(v2u, v1d);
}

// v1^mu v2_mu.
inline double inner_product_ud(const Vec4& v1u, const Vec4& v2d) {
    double result = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        result += v1u.data[mu] * v2d.data[mu];
    }
    return result;
}

// g_{mu nu} v1^mu v2^nu.
inline double inner_product_uu(const Vec4& v1u, const Vec4& v2u, const tens44& g_dd) {
    Vec4 v2d;
    to_lower(v2u, v2d, g_dd);
    return inner_product_ud(v1u, v2d);
}

// g^{mu nu} v1_mu v2_nu.
inline double inner_product_dd(const Vec4& v1d, const Vec4& v2d, const tens44& g_uu) {
    Vec4 v2u;
    to_upper(v2d, v2u, g_uu);
    return inner_product_ud(v2u, v1d);
}

// Metric trace: alpha^{ab} T_ab or g^{mu nu} T_{mu nu}.
inline double trace(const tens22& tensor_dd, const tens22& alpha_uu) {
    double result = 0.0;
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            result += alpha_uu.data[a][b] * tensor_dd.data[a][b];
        }
    }
    return result;
}

inline double trace(const tens44& tensor_dd, const tens44& g_uu) {
    double result = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        for (int nu = 0; nu < 4; ++nu) {
            result += g_uu.data[mu][nu] * tensor_dd.data[mu][nu];
        }
    }
    return result;
}

#endif
