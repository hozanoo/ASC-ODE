
#include <iostream>
#include <iomanip>
#include <cmath>
#include <memory>
#include <algorithm>
#include <string>

#include <timestepper.hpp>
#include <pendulum_ad.hpp>

#include "Verlet.hpp"

using namespace ASC_ode;


// Acceleration function for the second-order pendulum equation
class PendulumAcceleration : public NonlinearFunction
{
  double m_length;
  double m_gravity;

public:
  PendulumAcceleration(double length, double gravity)
    : m_length(length), m_gravity(gravity)
  {}

  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }

  void evaluate(VectorView<double> x,
                VectorView<double> f) const override
  {
    f(0) = -m_gravity/m_length*std::sin(x(0));
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override
  {
    df(0,0) = -m_gravity/m_length*std::cos(x(0));
  }
};


int main(int argc, char* argv[])
{
  if (argc != 2)
  {
    std::cerr << "Usage: demo_pendulum_energy method\n";
    return 1;
  }

  std::string method = argv[1];

  const double mass = 1.0;
  const double length = 1.0;
  const double gravity = 9.81;
  const double alpha0 = 1.0;
  const double velocity0 = 0.0;

  const int periods = 1000;
  const int stepsPerPeriod = 200;
  const int steps = periods*stepsPerPeriod;
  const int outputStride = 10;

  const double period =
    4.0*std::sqrt(length/gravity)
    *std::comp_ellint_1(std::sin(alpha0/2.0));

  const double T = periods*period;
  const double dt = T/steps;

  auto energy = [&](double alpha, double velocity)
  {
    return 0.5*mass*length*length*velocity*velocity
           + mass*gravity*length*(1.0-std::cos(alpha));
  };

  const double E0 = energy(alpha0, velocity0);

  double maxRelativeError = 0.0;
  double finalEnergy = E0;

  std::cout << std::setprecision(17);

  std::cout << "time,periods,angle,velocity,energy,"
            << "relative_energy_error\n";

  auto record = [&](int step, double t,
                    double alpha, double velocity)
  {
    double E = energy(alpha, velocity);

    if (!std::isfinite(E) ||
        !std::isfinite(alpha) ||
        !std::isfinite(velocity))
      throw std::runtime_error("Non-finite pendulum state");

    double error = (E-E0)/E0;

    maxRelativeError = std::max(
      maxRelativeError, std::abs(error)
    );

    finalEnergy = E;

    if (step % outputStride == 0 || step == steps)
      std::cout << t << ","
                << t/period << ","
                << alpha << ","
                << velocity << ","
                << E << ","
                << error << "\n";
  };

  record(0, 0.0, alpha0, velocity0);

  if (method == "verlet")
  {
    auto rhs = std::make_shared<PendulumAcceleration>(
      length, gravity
    );

    Vector<> x = {alpha0};
    Vector<> dx = {velocity0};

    int step = 0;

    SolveODE_Verlet(
      T, steps, x, dx, rhs,
      [&](double t, VectorView<double> state)
      {
        step++;
        record(step, t, state(0), dx(0));
      }
    );
  }
  else
  {
    auto rhs = std::make_shared<PendulumAD>(
      length, gravity
    );

    std::unique_ptr<TimeStepper> stepper;

    if (method == "explicit")
      stepper = std::make_unique<ExplicitEuler>(rhs);
    else if (method == "implicit")
      stepper = std::make_unique<ImplicitEuler>(rhs);
    else if (method == "crank_nicolson")
      stepper = std::make_unique<CrankNicolson>(rhs);
    else
    {
      std::cerr << "Unknown method\n";
      return 1;
    }

    Vector<> y = {alpha0, velocity0};

    for (int i = 0; i < steps; i++)
      {
        stepper->doStep(dt, y);

        record(
          i+1,
          i+1 == steps ? T : (i+1)*dt,
          y(0),
          y(1)
        );
      }
  }

  std::cerr << std::setprecision(10)
            << "Method: " << method << "\n"
            << "Period: " << period << "\n"
            << "End time: " << T << "\n"
            << "Step size: " << dt << "\n"
            << "Steps: " << steps << "\n"
            << "Initial energy: " << E0 << "\n"
            << "Final energy: " << finalEnergy << "\n"
            << "Maximum absolute relative energy error: "
            << maxRelativeError << "\n";

  return 0;
}
