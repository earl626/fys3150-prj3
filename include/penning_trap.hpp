#if !defined(PENNING_TRAP_H)

#include <vector>
#include <armadillo>

#include "particle.hpp"

class PenningTrap {
public:
    double B0;   // magnetic field strength [u/((MUs)e)]
    double V0;   // applied potential [(u(MUm)^2)/((MUs)^2e)]
    double d;    // characteristic dimension [MUm]
    
    bool interactions_enabled;  // toggle Coulomb on/off
    double t;                    // simulation time (MUs)
    
    // Particles inside the trap
    std::vector<Particle> particles;
    
    // Constructor
    PenningTrap(double B0_in, double V0_in, double d_in, bool interactions);
    
    // Add a particle to the trap
    void add_particle(const Particle& p_in);
    
    // External electric field at r = (x,y,z)
    arma::vec external_E_field(const arma::vec& r) const;
    
    // External magnetic field at r = (x,y,z)
    arma::vec external_B_field() const;
    
    // Force on particle i from particle j (Coulomb)
    arma::vec force_particle(int i, int j) const;
    
    // Total external field force on particle i: q(E + v x B)
    arma::vec total_force_external(int i) const;
    
    // Total Coulomb force on particle i from all other particles
    arma::vec total_force_particles(int i) const;
    
    // Total force on particle i (external + Coulomb)
    arma::vec total_force(int i) const;
    
    // Evolve the system one time step (dt) using Forward Euler
    void evolve_forward_Euler(double dt);
    
    // Evolve the system one time step (dt) using Runge-Kutta 4th order
    void evolve_RK4(double dt);
    
private:
    static constexpr double ke = 1.38935333e5; // Coulomb constant [(u * (MUm)^3) / ((MUs)^2 * e^2)]
};

#define PENNING_TRAP_H
#endif
