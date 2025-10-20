#if !defined(TESTS_H)

#include <armadillo>

// Analytical solution for single particle
arma::vec analytical_solution(double t, double q, double m,
                              double B0, double V0, double d,
                              double x0, double v0, double z0);

#define TESTS_H
#endif
