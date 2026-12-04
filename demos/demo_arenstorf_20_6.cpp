
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <memory>

#include <arenstorf.hpp>
#include <embeddedRK.hpp>

using namespace ASC_ode;


int main(int argc, char* argv[])
{
  if (argc != 4)
  {
    std::cerr << "Usage: demo_arenstorf_20_6 "
              << "method tolerance_or_steps output\n";
    return 1;
  }

  const double T = 17.0652166;

  std::string method = argv[1];
  std::string parameter = argv[2];
  std::string filename = argv[3];

  auto rhs = std::make_shared<Arenstorf>();

  Vector<> y = {
    0.994,
    0.0,
    0.0,
    -2.0015851063790825
  };

  std::ofstream outfile;

  if (filename != "-")
  {
    outfile.open(filename);

    if (!outfile)
      return 1;

    outfile << std::setprecision(17);
  }

  double previousTime = 0.0;

  auto writeState = [&](double t, VectorView<double> state)
  {
    if (outfile.is_open())
    {
      outfile << t;

      for (size_t i = 0; i < state.size(); i++)
        outfile << " " << state(i);

      outfile << " " << t - previousTime << "\n";
    }

    previousTime = t;
  };

  AdaptiveStats stats;

  if (method == "adaptive")
  {
    double tolerance = std::stod(parameter);

    BogackiShampine stepper(rhs);

    stats = SolveODE_Adaptive(
      stepper,
      T,
      0.001,
      tolerance,
      y,
      writeState,
      ErrorControl::PerStep
    );
  }
  else if (method == "rk4")
  {
    size_t steps = std::stoull(parameter);

    if (steps == 0)
      return 1;

    double tau = T / steps;

    Matrix<> a {
      {0.0, 0.0, 0.0, 0.0},
      {0.5, 0.0, 0.0, 0.0},
      {0.0, 0.5, 0.0, 0.0},
      {0.0, 0.0, 1.0, 0.0}
    };

    Vector<> b {
      1.0/6, 1.0/3, 1.0/3, 1.0/6
    };

    Vector<> c {
      0.0, 0.5, 0.5, 1.0
    };

    ExplicitRungeKutta stepper(rhs, a, b, c);

    writeState(0.0, y);

    for (size_t i = 0; i < steps; i++)
    {
      stepper.doStep(tau, y);

      for (size_t j = 0; j < y.size(); j++)
        if (!std::isfinite(y(j)))
          throw std::runtime_error("Non-finite RK4 solution");

      writeState(
        i+1 == steps ? T : (i+1)*tau,
        y
      );
    }

    stats.accepted = steps;
  }
  else
  {
    std::cerr << "Unknown method\n";
    return 1;
  }

  std::cout << std::setprecision(17);

  std::cout << stats.accepted << ","
            << stats.rejected << ","
            << stats.newtonFailures;

  for (size_t i = 0; i < y.size(); i++)
    std::cout << "," << y(i);

  std::cout << "\n";

  return 0;
}
