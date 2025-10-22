#if !defined(PENNING_TRAP_H)

#include <vector>
#include <armadillo>
#include <random>

#include "particle.hpp"

#define DEFAULT_CAPACITY 128 // Default Particle Capacity (reserved memory)

class PenningTrap {
public:
    double B0;   // magnetic field strength [u/((MUs)e)]
    double V0;   // applied potential [(u(MUm)^2)/((MUs)^2e)]
    double d;    // characteristic dimension [MUm]
    double f;
    double omega_v;
    
    const double T;              // Time to simulate [MUs]
    const int step_count;        // Number of steps to take
    
    bool interactions_enabled;  // toggle Coulomb on/off
    bool time_dependent_E;      // toggle Time Dependent E field
    
    std::vector<Particle> particles; // Particles inside the trap
    
    // Constructor
    // Preallocate memory for the vectors
    PenningTrap(double B0_in, double V0_in, double d_in, double T_in,
                int step_count_in, bool interactions, bool tdE,
                double f_in=0.0, double omega_v_in=0.0)
            : B0(B0_in), V0(V0_in), d(d_in), f(f_in), omega_v(omega_v_in),
              T(T_in), step_count(step_count_in),
              interactions_enabled(interactions), time_dependent_E(tdE),
              particles(),
              dt(T/step_count), t(0.0), step_counter(0),
              r0(3, DEFAULT_CAPACITY, arma::fill::zeros),
              v0(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kr1(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kv1(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kr2(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kv2(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kr3(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kv3(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kr4(3, DEFAULT_CAPACITY, arma::fill::zeros),
              kv4(3, DEFAULT_CAPACITY, arma::fill::zeros),
              escaped_count(0)
    {
        particles.reserve(DEFAULT_CAPACITY);
    }
    
    // Add a particle to the trap
    void add_particle(const Particle& p_in);
    
    // External electric field at r = (x,y,z)
    arma::vec external_E_field(const arma::vec& r) const;
    
    // External magnetic field at r = (x,y,z)
    arma::vec external_B_field(const arma::vec& r) const;
    
    // Force on particle i from particle j (Coulomb)
    arma::vec force_particle(int i, int j) const;
    
    // Total external field force on particle i: q(E + v x B)
    arma::vec total_force_external(int i) const;
    
    // Total Coulomb force on particle i from all other particles
    arma::vec total_force_particles(int i) const;
    
    // Total force on particle i (external + Coulomb)
    arma::vec total_force(int i) const;
    
    // Counting trapped particles
    int count_particles_inside() const;
    
    // Fill trap with N particles with randomly generated initial positions
    // and velocities sampled from normal distributions
    // Position and velocity scaled by traps characteristic dimension d
    void populate_random(int N, double q, double m,
                         double length_scale, double velocity_scale,
                         std::mt19937_64& rng);
    
    // Fraction of particles still trapped at time t
    double fraction_trapped() const;
    
    // Evolve the system one time step using Forward Euler
    void evolve_forward_Euler();
    
    // Evolve the system one time step using Runge-Kutta 4th order
    void evolve_RK4();
    
    // Get the current time of the simulation
    double get_current_time() { return t; }
    
    // Get the current step count
    int get_current_step() { return finished() ? step_count : step_counter; }
    
    // Check to see if the simulation has finished
    bool finished() { return step_counter > step_count; }
    
    // Reset function to reset trap so we can reuse its memory
    void reset();
    
private:
    static constexpr double ke = 1.38935333e5; // Coulomb constant [(u * (MUm)^3) / ((MUs)^2 * e^2)]
    
    const double dt;  // step size [MUs]
    double t;         // current simulation time [MUs]
    int step_counter; // Current step count
    
    // RK4 preallocated memory (3 x N; one column per particle) ---
    arma::mat r0;   // 3 x N
    arma::mat v0;   // 3 x N
    arma::mat kr1;  // 3 x N
    arma::mat kv1;  // 3 x N
    arma::mat kr2;  // 3 x N
    arma::mat kv2;  // 3 x N
    arma::mat kr3;  // 3 x N
    arma::mat kv3;  // 3 x N
    arma::mat kr4;  // 3 x N
    arma::mat kv4;  // 3 x N
    
    int escaped_count; // Added in the nick of time
};

#define PENNING_TRAP_H
#endif
