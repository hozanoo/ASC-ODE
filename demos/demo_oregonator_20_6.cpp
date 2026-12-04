
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <memory>
#include <limits>
#include <algorithm>
#include <chrono>

#include <oregonator.hpp>
#include <embeddedRK.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// Reject steps producing negative concentrations
class NonnegativeTimeStepper : public EmbeddedTimeStepper
{
  EmbeddedTimeStepper& m_stepper;

public:
  NonnegativeTimeStepper(
    std::shared_ptr<NonlinearFunction> rhs,
    EmbeddedTimeStepper& stepper)
    : EmbeddedTimeStepper(rhs),
      m_stepper(stepper)
  {}

  int order() const override
  {
    return m_stepper.order();
  }

  double doStepWithError(
    double tau, VectorView<double> y) override
  {
    double error = m_stepper.doStepWithError(tau, y);

    for (size_t i = 0; i < y.size(); i++)
      if (!std::isfinite(y(i)) || y(i) < 0.0)
        return std::numeric_limits<double>::infinity();

    return error;
  }
};


int main(int argc, char* argv[])
{
  if (argc != 5)
  {
    std::cerr << "Usage: demo_oregonator_20_6 "
              << "method atol rtol output\n";
    return 1;
  }

  std::string method = argv[1];
  double atol = std::stod(argv[2]);
  double rtol = std::stod(argv[3]);
  std::string filename = argv[4];

  const double T = 300.0;
  const double initialTau = 1e-4;
  const double outputInterval = 0.01;

  if (!std::isfinite(atol) || atol <= 0.0 ||
      !std::isfinite(rtol) || rtol <= 0.0)
    return 1;

  auto rhs = std::make_shared<Oregonator>();

  Vector<> y = {
    0.05,
    1e-4,
    1e-10,
    0.1,
    1e-4
  };

  AdaptiveErrorNorm errorNorm(atol, rtol);

  std::unique_ptr<EmbeddedTimeStepper> stepper;

  if (method == "explicit")
  {
    stepper = std::make_unique<BogackiShampine>(
      rhs, errorNorm
    );
  }
  else if (method == "implicit")
  {
    Vector<> c(2), weights(2);

    GaussRadau(c, weights);

    auto [a, b] = computeABfromC(c);

    stepper = std::make_unique<PairedTimeStepper>(
      rhs,
      std::make_unique<ImplicitEuler>(rhs),
      std::make_unique<ImplicitRungeKutta>(
        rhs, a, b, c
      ),
      1,
      errorNorm
    );
  }
  else
  {
    std::cerr << "Unknown method\n";
    return 1;
  }

  NonnegativeTimeStepper positiveStepper(
    rhs, *stepper
  );

  std::ofstream outfile(filename);

  if (!outfile)
    return 1;

  outfile << std::setprecision(17);

  double previousTime = 0.0;
  double nextOutput = 0.0;
  double nextProgress = 30.0;

  double minTau = std::numeric_limits<double>::infinity();
  double maxTau = 0.0;

  size_t savedPoints = 0;

  auto start = std::chrono::steady_clock::now();

  auto stats = SolveODE_Adaptive(
    positiveStepper,
    T,
    initialTau,
    1.0,
    y,
    [&](double t, VectorView<double> state)
    {
      double tau = t - previousTime;

      if (t > previousTime)
      {
        minTau = std::min(minTau, tau);
        maxTau = std::max(maxTau, tau);
      }

      // Store selected accepted states
      if (t >= nextOutput || t == T)
      {
        outfile << t;

        for (size_t i = 0; i < state.size(); i++)
          outfile << " " << state(i);

        outfile << " " << tau << "\n";

        nextOutput = t + outputInterval;
        savedPoints++;
      }

      // Simulation progress
      if (t >= nextProgress)
      {
        std::cerr << method
                  << ": t = " << t
                  << " / " << T << "\n";

        while (nextProgress <= t)
          nextProgress += 30.0;
      }

      previousTime = t;
    },
    ErrorControl::PerStep
  );

  auto finish = std::chrono::steady_clock::now();

  double runtime =
    std::chrono::duration<double>(finish-start).count();

  std::cout << std::setprecision(17);

  std::cout << "method,atol,rtol,accepted,rejected,"
            << "newton_failures,min_tau,max_tau,mean_tau,"
            << "runtime_seconds,saved_points,"
            << "c1,c2,c3,c4,c5\n";

  std::cout << method << ","
            << atol << ","
            << rtol << ","
            << stats.accepted << ","
            << stats.rejected << ","
            << stats.newtonFailures << ","
            << minTau << ","
            << maxTau << ","
            << T/stats.accepted << ","
            << runtime << ","
            << savedPoints;

  for (size_t i = 0; i < y.size(); i++)
    std::cout << "," << y(i);

  std::cout << "\n";

  return 0;
}
