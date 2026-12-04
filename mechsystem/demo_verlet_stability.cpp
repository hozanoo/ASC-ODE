
#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <memory>
#include <string>
#include <algorithm>

#include "mass_spring.hpp"
#include "Verlet.hpp"

using namespace ASC_ode;


struct InstabilityDetected {};


int main(int argc, char* argv[])
{
  const int N = 6;
  const double mass = 1.0;
  const double stiffness = 100.0;
  const double amplitude = 1e-5;
  const double growthLimit = 100.0;

  MassSpringSystem<3> mss;

  mss.setGravity(Vec<3>{0.0, 0.0, 0.0});

  std::vector<Connector> points;

  points.push_back(
    mss.addFix(Fix<3>{{0.0, 0.0, 0.0}})
  );

  for (int i = 1; i <= N; i++)
    points.push_back(
      mss.addMass(
        Mass<3>{mass, {double(i), 0.0, 0.0}}
      )
    );

  points.push_back(
    mss.addFix(Fix<3>{{double(N+1), 0.0, 0.0}})
  );

  for (int i = 0; i <= N; i++)
    mss.addSpring(
      Spring{
        1.0,
        stiffness,
        {points[i], points[i+1]}
      }
    );

  auto rhs = std::make_shared<MSS_Function<3>>(mss);

  Vector<> x(mss.stateSize());
  Vector<> dx(mss.stateSize());
  Vector<> ddx(mss.stateSize());

  mss.getState(x, dx, ddx);

  Vector<> equilibrium = x;

  std::cout << std::setprecision(17);

  // Export the exact Jacobian at equilibrium
  if (argc == 2 && std::string(argv[1]) == "jacobian")
    {
      Matrix<> J(rhs->dimF(), rhs->dimX());

      rhs->evaluateDeriv(x, J);

      for (size_t i = 0; i < J.rows(); i++)
        {
          for (size_t j = 0; j < J.cols(); j++)
            {
              if (j > 0)
                std::cout << ",";

              std::cout << J(i,j);
            }

          std::cout << "\n";
        }

      return 0;
    }

  if (argc != 3)
    {
      std::cerr << "Usage: demo_verlet_stability "
                << "step_size steps\n";

      return 1;
    }

  double dt = std::stod(argv[1]);
  int steps = std::stoi(argv[2]);

  if (!std::isfinite(dt) || dt <= 0.0 || steps <= 0)
    return 1;

  // Excite the highest-frequency longitudinal mode
  for (int i = 0; i < N; i++)
    x(3*i) += amplitude *
      std::sin(
        (i+1)*N*std::numbers::pi/(N+1)
      );

  dx = 0.0;

  auto displacementNorm = [&](VectorView<double> state)
    {
      double value = 0.0;

      for (size_t i = 0; i < state.size(); i++)
        value = std::hypot(
          value, state(i)-equilibrium(i)
        );

      return value;
    };

  double initialNorm = displacementNorm(x);

  std::cout << "step,time,amplitude_ratio\n";
  std::cout << "0,0,1\n";

  int step = 0;

  try
    {
      SolveODE_Verlet(
        dt*steps,
        steps,
        x,
        dx,
        rhs,
        [&](double t, VectorView<double> state)
        {
          step++;

          double ratio =
            displacementNorm(state)/initialNorm;

          std::cout << step << ","
                    << t << ","
                    << ratio << "\n";

          // Stop before the perturbation becomes too large
          if (!std::isfinite(ratio) || ratio >= growthLimit)
            throw InstabilityDetected{};
        }
      );
    }
  catch (const InstabilityDetected&)
    {
      // The instability threshold has been reached
    }

  return 0;
}
