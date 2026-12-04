
#ifndef VERLET_HPP
#define VERLET_HPP

#include <functional>
#include <memory>
#include <cmath>
#include <stdexcept>

#include <nonlinfunc.hpp>

namespace ASC_ode
{

  inline void SolveODE_Verlet (
    double tend, int steps,
    VectorView<double> x,
    VectorView<double> dx,
    std::shared_ptr<NonlinearFunction> rhs,
    std::function<void(double,VectorView<double>)> callback = nullptr)
  {
    if (!rhs || !std::isfinite(tend) ||
        tend <= 0.0 || steps <= 0 ||
        x.size() != dx.size() ||
        rhs->dimX() != x.size() ||
        rhs->dimF() != x.size())
      throw std::invalid_argument("Invalid Verlet parameters");

    double dt = tend/steps;

    Vector<> a(x.size());

    // Initial acceleration
    rhs->evaluate(x, a);

    for (int i = 0; i < steps; i++)
      {
        // Half-step velocity update
        dx += 0.5*dt*a;

        // Position update
        x += dt*dx;

        // Acceleration at the new position
        rhs->evaluate(x, a);

        // Complete the velocity update
        dx += 0.5*dt*a;

        double t = i+1 == steps ? tend : (i+1)*dt;

        if (callback)
          callback(t, x);
      }
  }

}

#endif // VERLET_HPP
