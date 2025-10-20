
#include <complex>
#include <cmath>

#include "tests.hpp"

using namespace std;

arma::vec analytical_solution(double t, double q, double m,
                              double B0, double V0, double d,
                              double x0, double v0, double z0) {
    double omega0 = q * B0 / m;
    double omegaz2 = 2 * q * V0 / (m * d * d);
    double omegaz = sqrt(omegaz2);
    
    double omega_plus  = (omega0 + sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    double omega_minus = (omega0 - sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    
    double A_plus  = (v0 + omega_minus * x0) / (omega_minus - omega_plus);
    double A_minus = (-v0 - omega_plus * x0) / (omega_minus - omega_plus);
    
    complex<double> f = A_plus * exp(-1i * omega_plus * t) + A_minus * exp(-1i * omega_minus * t);
    
    arma::vec r(3);
    r(0) = real(f);              // x(t)
    r(1) = imag(f);              // y(t)
    r(2) = z0 * cos(omegaz * t); // z(t)
    return r;
}
