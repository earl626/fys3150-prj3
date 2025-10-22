
#include <cmath>

#include "penning_trap.hpp"

using namespace std;

void PenningTrap::add_particle(const Particle& p_in) {
    particles.push_back(p_in);
    
    // Resize memory for RK4
    // TODO: optimize this resize routine
    int n = particles.size();
    r0.resize(n); v0.resize(n);
    kr1.resize(n); kv1.resize(n);
    kr2.resize(n); kv2.resize(n);
    kr3.resize(n); kv3.resize(n);
    kr4.resize(n); kv4.resize(n);
}

arma::vec PenningTrap::external_E_field(const arma::vec& r) const {
    double r_length = arma::norm(r);
    if (r_length > d) return arma::vec({0.0, 0.0, 0.0}); // outside trap
    
    double V = V0;
    if (time_dependent_E) {
        // V(t) = V0 * (1 + f cos(omega_v t))
        V *= (1.0 + f * cos(omega_v * t));
    }
    
    double tmp = V / (d * d);
    arma::vec E(3);
    E(0) =  tmp * r(0);       // Ex
    E(1) =  tmp * r(1);       // Ey
    E(2) = -2.0 * tmp * r(2); // Ez
    return E;
}

arma::vec PenningTrap::external_B_field(const arma::vec& r) const {
    double r_length = arma::norm(r);
    if (r_length > d) return arma::vec({0.0, 0.0, 0.0}); // outside trap
    
    arma::vec B(3, arma::fill::zeros);
    B(2) = B0; // Uniform along z: (0, 0, B0)
    return B;
}

// Coulomb force on i due to j
arma::vec PenningTrap::force_particle(int i, int j) const {
    const arma::vec r_ij = particles[i].r - particles[j].r;
    const double dist = arma::norm(r_ij);
    
    // Guard against division by 0
    if (dist == 0.0) {
        return arma::vec(3, arma::fill::zeros);
    }
    
    // F_ij = ke * q_i q_j (r_i - r_j) / |r_i - r_j|^3
    const double scale = ke * particles[i].q * particles[j].q / (dist*dist*dist);
    return scale * r_ij;
}

arma::vec PenningTrap::total_force_external(int i) const {
    const arma::vec E = external_E_field(particles[i].r);
    const arma::vec B = external_B_field(particles[i].r);
    return particles[i].q * (E + arma::cross(particles[i].v, B)); // Lorentz force
}

arma::vec PenningTrap::total_force_particles(int i) const {
    arma::vec F(3, arma::fill::zeros);
    const int n = static_cast<int>(particles.size());
    for (int j = 0; j < n; j++) {
        if (j == i) continue;
        F += force_particle(i, j);
    }
    return F;
}

arma::vec PenningTrap::total_force(int i) const {
    return interactions_enabled ? total_force_external(i) + total_force_particles(i) : total_force_external(i);
}

int PenningTrap::count_particles_inside() const {
    int result = 0;
    const int n = static_cast<int>(particles.size());
    for (int i = 0; i < n; i++) {
        if (arma::norm(particles[i].r) < d) result++;
    }
    return result;
}

void PenningTrap::populate_random(int N, double q, double m,
                                  double length_scale, double velocity_scale) {
    for (int i = 0; i < N; i++) {
        arma::vec r = arma::vec(3).randn() * length_scale * d;
        arma::vec v = arma::vec(3).randn() * velocity_scale * d;
        
        Particle p(q, m, r, v);
        add_particle(p);
    }
}

double PenningTrap::fraction_trapped() const {
    int trapped_count = 0;
    int total = particles.size();
    
    for (int i = 0; i < total; i++) {
        double r_norm = arma::norm(particles[i].r);
        if (r_norm < d) {
            trapped_count++;
        }
    }
    
    return ((double)trapped_count) / total;
}

void PenningTrap::evolve_forward_Euler() {
    step_counter++;
    if (finished()) return;
    
    t = step_counter * dt;
    
    const int n = static_cast<int>(particles.size());
    if (n == 0) { return; }
    
    // snapshot original state
    vector<arma::vec> r0(n), v0(n), a(n);
    for (int i = 0; i < n; i++) {
        r0[i] = particles[i].r;
        v0[i] = particles[i].v;
    }
    
    // accelerations from original state
    for (int i = 0; i < n; i++) {
        a[i] = total_force(i) / particles[i].m;
    }
    
    // update all particles using original state
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + dt * v0[i];
        particles[i].v = v0[i] + dt * a[i];
    }
}

void PenningTrap::evolve_RK4() {
    step_counter++;
    if (finished()) return;
    
    t = step_counter * dt;            // This is the time all the member function uses
    const double t_current = t;       // Remember our current time
    const double t_half = t + dt/2.0; // time at one half step forward
    const double t_next = t + dt;     // time at one step forward
    // TODO: Change this to having the functions take t as an argument
    
    const int n = static_cast<int>(particles.size());
    if (n == 0) { return; }    
    
    // snapshot original state
    // vector<arma::vec> r0(n), v0(n);
    for (int i = 0; i < n; i++) { r0[i] = particles[i].r; v0[i] = particles[i].v; }
    
    // k-arrays
    // vector<arma::vec> kr1(n), kv1(n), kr2(n), kv2(n), kr3(n), kv3(n), kr4(n), kv4(n);
    
    // k1 (at t)
    for (int i = 0; i < n; i++) {
        kr1[i] = v0[i];
    }
    for (int i = 0; i < n; i++) {
        kv1[i] = total_force(i) / particles[i].m;
    }
    
    // For k2 and k3 set t = t + dt/2
    t = t_half;
    
    // k2 (at t + dt/2, using k1)
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + 0.5 * dt * kr1[i];
        particles[i].v = v0[i] + 0.5 * dt * kv1[i];
    }
    for (int i = 0; i < n; i++) {
        kr2[i] = particles[i].v;
    }
    for (int i = 0; i < n; i++) {
        kv2[i] = total_force(i) / particles[i].m;
    }
    
    // k3 (at t + dt/2, using k2)
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + 0.5 * dt * kr2[i];
        particles[i].v = v0[i] + 0.5 * dt * kv2[i];
    }
    for (int i = 0; i < n; i++) {
        kr3[i] = particles[i].v;
    }
    for (int i = 0; i < n; i++) {
        kv3[i] = total_force(i) / particles[i].m;
    }
    
    // For k4 set t = t + dt
    t = t_next;
    
    // k4 (at t + dt, using k3)
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + dt * kr3[i];
        particles[i].v = v0[i] + dt * kv3[i];
    }
    for (int i = 0; i < n; i++) {
        kr4[i] = particles[i].v;
    }
    for (int i = 0; i < n; i++) {
        kv4[i] = total_force(i) / particles[i].m;
    }
    
    // Set time back to current time
    t = t_current;
    
    // Final RK4 update: combine all increments
    const double tmp = dt / 6.0;
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + tmp * (kr1[i] + 2.0*kr2[i] + 2.0*kr3[i] + kr4[i]);
        particles[i].v = v0[i] + tmp * (kv1[i] + 2.0*kv2[i] + 2.0*kv3[i] + kv4[i]);
    }
}
