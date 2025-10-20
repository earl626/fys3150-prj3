
#include <cassert>

#include "penning_trap.hpp"
#include "tests.hpp"

using namespace std;

int main() {
    double q = 1.0, m = 40.078; // Ca+ ion approx
    double B0 = 9.65e1, V0 = 2.41e6, d = 500.0;
    double x0 = 20.0, v0 = 25.0, z0 = 20.0;
    
    PenningTrap trap(B0, V0, d, false);
    trap.add_particle(Particle(q, m, {x0, 0.0, z0}, {0.0, v0, 0.0}));
    
    double T = 50.0;   // total time (MUs)
    int n_steps = 8000;
    double dt = T / n_steps;
    
    for (int i = 0; i < n_steps; i++) {
        double t = i * dt;
        arma::vec r_exact = analytical_solution(t, q, m, B0, V0, d, x0, v0, z0);
        arma::vec r_num   = trap.particles[0].r;
        
        double rel_err = arma::norm(r_exact - r_num) / arma::norm(r_exact);
        assert(rel_err < 1e-3 && "ERROR");
        trap.evolve_RK4(dt);
        // trap.evolve_forward_Euler(dt);
    }
}
