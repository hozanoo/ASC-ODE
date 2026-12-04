#include <iostream>
#include <fstream>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

#include <string>
#include <iomanip>


#include <memory>


using namespace ASC_ode;


class MassSpring : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring(double m, double k) : mass(m), stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness/mass*x(0);
  }
  
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -stiffness/mass;
  }
};


int main(int argc, char* argv[])
{
  double tend = (argc > 2 ? std::stod(argv[2]) : 4.0)
                * std::numbers::pi;

  int steps = argc > 1 ? std::stoi(argv[1]) : 100;
  double tau = tend/steps;

  Vector<> y = { 1, 0 };  // initializer list
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);


  std::string method = argc > 4 ? argv[4] : "explicit";

  std::unique_ptr<TimeStepper> stepper;

  if (method == "explicit")
    stepper = std::make_unique<ExplicitEuler>(rhs);
  else if (method == "improved")
    stepper = std::make_unique<ImprovedEuler>(rhs);
  else if (method == "implicit")
    stepper = std::make_unique<ImplicitEuler>(rhs);
  else if (method == "crank_nicolson")
    stepper = std::make_unique<CrankNicolson>(rhs);
  else if (method == "gauss2")
  {
    // 2-stage Gauss-Legendre, tabulated Butcher tableau
    stepper = std::make_unique<ImplicitRungeKutta>(
      rhs, Gauss2a, Gauss2b, Gauss2c);
  }
  else if (method == "gauss3")
  {
    // 3-stage Gauss-Legendre, points tabulated, compute a and b
    auto [Gauss3a,Gauss3b] = computeABfromC (Gauss3c);
    stepper = std::make_unique<ImplicitRungeKutta>(
      rhs, Gauss3a, Gauss3b, Gauss3c);
  }
  else if (method == "gauss" || method == "radau")
  {
    int stages = argc > 5 ? std::stoi(argv[5]) : 3;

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

  // ImplicitEuler stepper(rhs);

  std::ofstream outfile(
      argc > 3 ? argv[3] : "output_test_ode.txt"
  );
  outfile << std::setprecision(17);
  std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
  outfile << 0.0 << "  " << y(0) << " " << y(1) << std::endl;

  for (int i = 0; i < steps; i++)
  {
     stepper->doStep(tau, y);

     std::cout << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
     outfile << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
  }
}
