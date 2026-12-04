
#include <iostream>
#include <fstream>
#include <numbers>
#include <cmath>
#include <string>
#include <iomanip>
#include <memory>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


class RCCircuit : public NonlinearFunction
{
private:
  double resistance;
  double capacitance;
  double omega = 100 * std::numbers::pi;

public:
  RCCircuit(double R, double C)
    : resistance(R), capacitance(C) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x,
                VectorView<double> f) const override
  {
    f(0) = 1.0;
    f(1) = (std::cos(omega * x(0)) - x(1))
           / (resistance * capacitance);
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override
  {
    df = 0.0;

    df(1,0) = -omega * std::sin(omega * x(0))
              / (resistance * capacitance);

    df(1,1) = -1.0 / (resistance * capacitance);
  }
};


int main(int argc, char* argv[])
{
  if (argc != 7 && argc != 8)
  {
    std::cerr << "Usage: test_rc steps tend R C output method [stages]\n";
    return 1;
  }

  int steps = std::stoi(argv[1]);
  double tend = std::stod(argv[2]);
  double R = std::stod(argv[3]);
  double C = std::stod(argv[4]);
  std::string filename = argv[5];
  std::string method = argv[6];

  if (steps <= 0 ||
      !std::isfinite(tend) || tend <= 0 ||
      !std::isfinite(R) || R <= 0 ||
      !std::isfinite(C) || C <= 0)
  {
    std::cerr << "Invalid simulation parameters.\n";
    return 1;
  }

  double tau = tend / steps;

  Vector<> y = { 0, 0 };

  auto rhs = std::make_shared<RCCircuit>(R, C);

  std::unique_ptr<TimeStepper> stepper;

  if (method == "explicit")
    stepper = std::make_unique<ExplicitEuler>(rhs);
  else if (method == "implicit")
    stepper = std::make_unique<ImplicitEuler>(rhs);
  else if (method == "crank_nicolson")
    stepper = std::make_unique<CrankNicolson>(rhs);
  else if (method == "gauss" || method == "radau")
  {
    int stages = argc > 7 ? std::stoi(argv[7]) : 3;

    if (stages <= 0)
    {
      std::cerr << "Invalid number of stages." << std::endl;
      return 1;
    }

    Vector<> c(stages), b1(stages);

    if (method == "gauss")
      GaussLegendre(c, b1);
    else
      GaussRadau(c, b1);

    auto [a, b] = computeABfromC(c);

    stepper = std::make_unique<ImplicitRungeKutta>(rhs, a, b, c);
  }
  else
  {
    std::cerr << "Unknown method: " << method << std::endl;
    return 1;
  }

  std::ofstream outfile(filename);

  if (!outfile)
  {
    std::cerr << "Cannot open output file.\n";
    return 1;
  }

  outfile << std::setprecision(17);
  outfile << y(0) << " " << y(1) << std::endl;

  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);

    outfile << y(0) << " " << y(1) << std::endl;
  }
}
