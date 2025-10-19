
#include <cmath>

#include "PenningTrap.hpp"

using namespace std;

PenningTrap::PenningTrap(double B0_in, double V0_in, double d_in, bool interactions)
        : B0(B0_in), V0(V0_in), d(d_in),
          interactions_enabled(interactions), t(0), particles() {}

void PenningTrap::add_particle(const Particle& p_in) {
    particles.push_back(p_in);
}

arma::vec PenningTrap::external_E_field(const arma::vec& r) const {
    arma::vec E(3);
    const double tmp = V0 / (d*d);
    E(0) =  tmp * r(0);       // E_x =   (V_0/d^2)x
    E(1) =  tmp * r(1);       // E_y =   (V_0/d^2)y
    E(2) = -2.0 * tmp * r(2); // E_z = -2(V_0/d^2)z
    return E;
}

arma::vec PenningTrap::external_B_field() const {
    arma::vec B(3, arma::fill::zeros);
    B(2) = B0; // Uniform along z: (0, 0, B0)
    return B;
}

// Coulomb force on i due to j
arma::vec PenningTrap::force_particle(int i, int j) const {
    const arma::vec r_ij = particles[i].r - particles[j].r;
    const double dist = arma::norm(r_ij);
    
    // Guard against division by 0
    // returning zero is a simple guard that keeps code stable
    // TODO: Change to (dist < eps)?
    //       Implement softening or collision detection?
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

void PenningTrap::evolve_forward_Euler(double dt) {
    const int n = static_cast<int>(particles.size());
    if (n == 0) { t += dt; return; }
    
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
    
    t += dt;
}

void PenningTrap::evolve_RK4(double dt) {
    const int n = static_cast<int>(particles.size());
    if (n == 0) { t += dt; return; }
    
    // snapshot original state
    vector<arma::vec> r0(n), v0(n);
    for (int i = 0; i < n; i++) { r0[i] = particles[i].r; v0[i] = particles[i].v; }
    
    // k-arrays
    vector<arma::vec> kr1(n), kv1(n), kr2(n), kv2(n), kr3(n), kv3(n), kr4(n), kv4(n);
    
    // k1 (at t)
    for (int i = 0; i < n; i++) {
        kr1[i] = v0[i];
    }
    for (int i = 0; i < n; i++) {
        kv1[i] = total_force(i) / particles[i].m;
    }
    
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
    
    // Final RK4 update: combine all increments
    const double tmp = dt / 6.0;
    for (int i = 0; i < n; i++) {
        particles[i].r = r0[i] + tmp * (kr1[i] + 2.0*kr2[i] + 2.0*kr3[i] + kr4[i]);
        particles[i].v = v0[i] + tmp * (kv1[i] + 2.0*kv2[i] + 2.0*kv3[i] + kv4[i]);
    }
    
    t += dt;
}
