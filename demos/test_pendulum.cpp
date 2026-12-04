
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <memory>

#include <pendulum_ad.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


int main(int argc, char* argv[])
{
  if (argc != 6)
  {
    std::cerr << "Usage: test_pendulum steps tend output method stages\n";
    return 1;
  }

  int steps = std::stoi(argv[1]);
  double tend = std::stod(argv[2]);
  std::string filename = argv[3];
  std::string method = argv[4];
  int stages = std::stoi(argv[5]);

  if (steps <= 0 || tend <= 0 || stages <= 0)
    return 1;

  double tau = tend / steps;

  Vector<> y = { 1.0, 0.0 };

  auto rhs = std::make_shared<PendulumAD>(1.0, 9.81);

  Vector<> c(stages), b1(stages);

  if (method == "gauss")
    GaussLegendre(c, b1);
  else if (method == "radau")
    GaussRadau(c, b1);
  else
  {
    std::cerr << "Unknown method: " << method << std::endl;
    return 1;
  }

  auto [a, b] = computeABfromC(c);

  ImplicitRungeKutta stepper(rhs, a, b, c);

  std::ofstream outfile(filename);

  if (!outfile)
    return 1;

  outfile << std::setprecision(17);
  outfile << 0.0 << " " << y(0) << " " << y(1) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);

    outfile << (i+1)*tau << " "
            << y(0) << " " << y(1) << "\n";
  }

  return 0;
}
