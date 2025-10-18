
#include "particle.hpp"

using namespace std;

Particle::Particle(double q_in, double m_in,
                   const arma::vec& r_in,
                   const arma::vec& v_in)
        : q(q_in), m(m_in), r(r_in), v(v_in)
{
    if (r.n_elem != 3 || v.n_elem != 3) {
        throw std::invalid_argument("Particle: r and v must be 3D-vectors!\n");
    }
}

std::ostream& operator<<(std::ostream& os, const Particle& p)
{
    os << "q=" << p.q << " e, m=" << p.m << " u, "
       << "r=(" << p.r(0) << "," << p.r(1) << "," << p.r(2) << ") MUm, "
       << "v=(" << p.v(0) << "," << p.v(1) << "," << p.v(2) << ") MUm/MUs"
       << endl;
    return os;
}
