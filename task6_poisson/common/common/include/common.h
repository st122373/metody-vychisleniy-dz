#ifndef COMMON_H
#define COMMON_H

using Real=double;

struct Result
{
    Real x; // Found root
    size_t iterations; // Number of iterations performed
    bool converged; // Flag: successful convergence
    std::vector<Real> residual_log; // History of |F(x_k)| for plotting
};

#endif