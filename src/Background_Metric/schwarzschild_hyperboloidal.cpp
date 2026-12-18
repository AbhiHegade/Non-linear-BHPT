#include "schwarzschild_hyperboloidal.hpp"

#include <cmath>
#include <stdexcept>

Schwarzschild_Hyperboloidal::Schwarzschild_Hyperboloidal(double mass) 
: M{mass} 
{
    if (!std::isfinite(M) || M <= 0.0) {
        throw std::invalid_argument("Schwarzschild mass must be positive and finite");
    }
}

Schwarzschild_Hyperboloidal::~Schwarzschild_Hyperboloidal() = default;

std::string Schwarzschild_Hyperboloidal::name() const {
    return "Schwarzschild_Hyperboloidal";
}

void Schwarzschild_Hyperboloidal::coordinate_names(std::vector<std::string>& coord_names) const {
    coord_names = {"tau", "r", "theta", "phi"};
}

//=========================================================
double Schwarzschild_Hyperboloidal::horizon_radius() const 
{ 
    return 2.0 * M; 
}
//=========================================================

double Schwarzschild_Hyperboloidal::rfunc(const Vec2& x) const 
{ 
    return x.data[1]; 
}
//=========================================================

void Schwarzschild_Hyperboloidal::alpha_dd(const Vec2& x, tens22& alpha) const {
    const double r = rfunc(x);
    alpha.data[0][0] = -1 + (2*M)/r; 
    alpha.data[0][1] = -1 + (8*(M*M))/(r*r); 
    alpha.data[1][0] = -1 + (8*(M*M))/(r*r); 
    alpha.data[1][1] = (16*(M*M)*(2*M + r))/(r*r*r);  
}

void Schwarzschild_Hyperboloidal::alpha_uu(const Vec2& x, tens22& alpha_inv) const {
    
    const double r = rfunc(x);

    alpha_inv.data[0][0] = (-16*(M*M)*(2*M + r))/(r*r*r); 
    alpha_inv.data[0][1] = -1 + (8*(M*M))/(r*r); 
    alpha_inv.data[1][0] = -1 + (8*(M*M))/(r*r); 
    alpha_inv.data[1][1] = 1 - (2*M)/r;   
}

double Schwarzschild_Hyperboloidal::sqrt_minus_alpha(const Vec2&) const 
{ 
    return 1.0; 
}

void Schwarzschild_Hyperboloidal::D_d_r(const Vec2&, Vec2& dr) const {
    dr.data[0] = 0.0;
    dr.data[1] = 1.0;
}

void Schwarzschild_Hyperboloidal::partial2_r_dd(const Vec2&, tens22& dd_r) const {
    dd_r = tens22{};
}

double Schwarzschild_Hyperboloidal::ricci_scalar_2d(const Vec2& x) const {
    const double r = rfunc(x);
    return 4*M/(r*r*r);
}

void Schwarzschild_Hyperboloidal::christoffel_2d_udd(const Vec2& x, tens222& gamma) const {
    
    const double r = rfunc(x);

    gamma = tens222{};
    

    gamma.data[0][0][0] = (8*(M*M*M))/(r*r*r*r) - M/(r*r); 
    gamma.data[0][0][1] = (32*(M*M*M*M))/(r*r*r*r*r) + (16*(M*M*M))/(r*r*r*r); 
    gamma.data[0][1][0] = (32*(M*M*M*M))/(r*r*r*r*r) + (16*(M*M*M))/(r*r*r*r); 
    gamma.data[0][1][1] = (128*(M*M*M*M*M))/(r*r*r*r*r*r) + (128*(M*M*M*M))/(r*r*r*r*r) + (48*(M*M*M))/(r*r*r*r) + (16*(M*M))/(r*r*r); 
    gamma.data[1][0][0] = (-2*(M*M))/(r*r*r) + M/(r*r); 
    gamma.data[1][0][1] = (-8*(M*M*M))/(r*r*r*r) + M/(r*r); 
    gamma.data[1][1][0] = (-8*(M*M*M))/(r*r*r*r) + M/(r*r); 
    gamma.data[1][1][1] = (-32*(M*M*M*M))/(r*r*r*r*r) - (16*(M*M*M))/(r*r*r*r); 
}
