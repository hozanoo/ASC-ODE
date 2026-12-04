
#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <algorithm>
#include <limits>
#include <memory>

#include <embeddedRK.hpp>

using namespace ASC_ode;


class HarmonicOscillator : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x,
                VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -x(0);
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1.0;
    df(1,0) = -1.0;
  }
};


int main()
{
  const double T = 2.0 * std::numbers::pi;
  const double initialTau = 0.1;

  auto rhs = std::make_shared<HarmonicOscillator>();

  std::cout << std::setprecision(17);

  std::cout << "control,tolerance,end_error,max_error,"
            << "accepted,rejected,newton_failures,"
            << "min_tau,max_tau,mean_tau\n";

  for (auto control : {
    ErrorControl::PerUnitTime,
    ErrorControl::PerStep
  })
  {
    const char* name =
      control == ErrorControl::PerUnitTime
      ? "per_unit_time"
      : "per_step";

    for (double tol : {
      1e-2, 1e-3, 1e-4,
      1e-5, 1e-6, 1e-7
    })
    {
      BogackiShampine stepper(rhs);

      Vector<> y = {1.0, 0.0};

      double previousTime = 0.0;
      double maxError = 0.0;
      double minTau = std::numeric_limits<double>::infinity();
      double maxTau = 0.0;

      auto stats = SolveODE_Adaptive(
        stepper,
        T,
        initialTau,
        tol,
        y,
        [&](double t, VectorView<double> state)
        {
          double error = std::hypot(
            state(0) - std::cos(t),
            state(1) + std::sin(t)
          );

          maxError = std::max(maxError, error);

          if (t > previousTime)
          {
            double tau = t - previousTime;

            minTau = std::min(minTau, tau);
            maxTau = std::max(maxTau, tau);
          }

          previousTime = t;
        },
        control
      );

      double endError = std::hypot(y(0)-1.0, y(1));

      std::cout << name << ","
                << tol << ","
                << endError << ","
                << maxError << ","
                << stats.accepted << ","
                << stats.rejected << ","
                << stats.newtonFailures << ","
                << minTau << ","
                << maxTau << ","
                << T / stats.accepted << "\n";
    }
  }

  return 0;
}
