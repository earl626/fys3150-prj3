#if !defined(PARTICLE_H)

#include <armadillo>
#include <stdexcept>
#include <ostream>

class Particle {
public:
    double   q;   // charge [e]
    double   m;   // mass   [u]
    arma::vec r;  // position (x,y,z) [MUm]
    arma::vec v;  // velocity (vx,vy,vz) [MUm/MUs]
    
    Particle(double q_in, double m_in,
             const arma::vec& r_in,
             const arma::vec& v_in)
            : q(q_in), m(m_in), r(r_in), v(v_in) {};
};

#define PARTICLE_H
#endif
