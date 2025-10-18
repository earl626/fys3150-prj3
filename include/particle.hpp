#if !defined(PARTICLE_H)

#include <armadillo>
#include <stdexcept>
#include <ostream>

class Particle
{
public:
    double   q;   // charge [e]
    double   m;   // mass   [u]
    arma::vec r;  // position (x,y,z) [MUm]
    arma::vec v;  // velocity (vx,vy,vz) [MUm/MUs]
    
    Particle(double q_in, double m_in,
             const arma::vec& r_in,
             const arma::vec& v_in);
};

std::ostream& operator<<(std::ostream& os, const Particle& p);

#define PARTICLE_H
#endif
