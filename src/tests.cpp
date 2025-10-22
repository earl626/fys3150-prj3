
#include <complex>
#include <iostream>
#include <string>
#include <vector>
#include <cmath>

#include "penning_trap.hpp"

using namespace std;

// Unit Test for validating the RK4 time evolution of a single particle
// in a Penning trap against the known analytical solution.
bool RK4_test() {
    
    //
    // Configuration of Specific Analytical Solution
    //
    
    double q = 1.0;
    double m = 40.078;
    
    double B0 = 9.65e1;
    double V0 = 2.41e6;
    double d = 500.0;
    
    double x0 = 20.0;
    double v0 = 25.0;
    double z0 = 20.0;
    
    double T = 50.0;
    int n_steps = 8000;
    PenningTrap trap(B0, V0, d, T, n_steps, false, false);
    trap.add_particle(Particle(q, m, {x0, 0.0, z0}, {0.0, v0, 0.0}));
    
    //
    // Calculating constants for analytical solution
    //
    
    double omega0 = q * B0 / m;
    double omegaz2 = 2 * q * V0 / (m * d * d);
    double omegaz = sqrt(omegaz2);
    
    double omega_plus  = (omega0 + sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    double omega_minus = (omega0 - sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    
    double A_plus  = (v0 + omega_minus * x0) / (omega_minus - omega_plus);
    double A_minus = (-v0 - omega_plus * x0) / (omega_minus - omega_plus);
    
    //
    // Integrating using RK4 and comparing with analytical solution
    //
    
    double dt = T/n_steps;
    for (int i = 0; i <= n_steps; i++) {
        double t = i * dt; // For the analytical solution
        
        // Calculate the analytical solution for r(t)
        complex<double> f = A_plus * exp(-1i * omega_plus * t) + A_minus * exp(-1i * omega_minus * t);
        arma::vec r_exact = {real(f), imag(f), z0 * cos(omegaz * t)};
        
        arma::vec r_num   = trap.particles[0].r;
        
        double rel_err = arma::norm(r_exact - r_num) / arma::norm(r_exact);
        if(rel_err > 1e-3) {
            return false;
        }
        
        trap.evolve_RK4();
    }
    return true;
}

// Simple test runner
bool run_test(const string& name, bool result) {
    cout << (result ? "  [PASS] " : "  [FAIL] ") << name << "\n";
    return result;
}

int main() {
    bool result = true;
    
    cout << "\n========== " << "RUNNING TESTS" << " ==========\n";
    
    // NOTE: List tests here
    result &= run_test("RK4", RK4_test());
    
    if(result) {
        cout << "         ALL TESTS PASSED\n";
    }
    else {
        cout << "         ERRORS ENCOUNTERED!\n";
    }
    cout << "====================================\n\n";
    
    return 0;
}
