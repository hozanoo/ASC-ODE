
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>

#include <cmath>
#include <numbers>
#include <memory>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>
#include <embeddedRK.hpp>

using namespace ASC_ode;


namespace
{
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


  // Compute the final state error at T = 2*pi.
  template <typename Factory>
  double computeError(Factory makeStepper, int steps)
  {
    const double T = 2.0 * std::numbers::pi;
    const double tau = T / steps;

    Vector<> y = { 1, 0 };

    auto rhs = std::make_shared<HarmonicOscillator>();
    auto stepper = makeStepper(rhs);

    for (int i = 0; i < steps; i++)
      stepper.doStep(tau, y);

    return std::hypot(y(0) - 1.0, y(1));
  }


  // Reusable convergence test for time-stepping methods.
  template <typename Factory>
  void requireConvergenceOrder(Factory makeStepper,
                               double expectedOrder,
                               int steps = 2048)
  {
    const double tolerance = 0.1;

    const double errorCoarse =
      computeError(makeStepper, steps);

    const double errorFine =
      computeError(makeStepper, 2 * steps);

    REQUIRE(std::isfinite(errorCoarse));
    REQUIRE(std::isfinite(errorFine));
    REQUIRE(errorCoarse > 0.0);
    REQUIRE(errorFine > 0.0);

    const double measuredOrder =
      std::log2(errorCoarse / errorFine);

    CAPTURE(steps, errorCoarse, errorFine,
            measuredOrder, expectedOrder);

    REQUIRE(
      std::abs(measuredOrder - expectedOrder)
      <= tolerance
    );
  }
}


TEST_CASE("Explicit Euler convergence", "[convergence]")
{
  requireConvergenceOrder(
    [](auto rhs) { return ExplicitEuler(rhs); },
    1.0
  );
}


TEST_CASE("Improved Euler convergence", "[convergence]")
{
  requireConvergenceOrder(
    [](auto rhs) { return ImprovedEuler(rhs); },
    2.0
  );
}


TEST_CASE("Implicit Euler convergence", "[convergence]")
{
  requireConvergenceOrder(
    [](auto rhs) { return ImplicitEuler(rhs); },
    1.0
  );
}


TEST_CASE("Crank-Nicolson convergence", "[convergence]")
{
  requireConvergenceOrder(
    [](auto rhs) { return CrankNicolson(rhs); },
    2.0
  );
}



namespace
{

  auto makeRKStepper(int stages, bool gauss)
  {
    return [stages, gauss](auto rhs)
    {
      Vector<> c(stages), weights(stages);

      if (gauss)
        GaussLegendre(c, weights);
      else
        GaussRadau(c, weights);

      auto [a, b] = computeABfromC(c);

      return ImplicitRungeKutta(rhs, a, b, c);
    };
  }

}


TEST_CASE("Gauss-Legendre 1-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(1, true), 2, 128);
}


TEST_CASE("Gauss-Legendre 2-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(2, true), 4, 64);
}


TEST_CASE("Gauss-Legendre 3-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(3, true), 6, 16);
}


TEST_CASE("Radau IIA 1-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(1, false), 1, 2048);
}


TEST_CASE("Radau IIA 2-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(2, false), 3, 64);
}


TEST_CASE("Radau IIA 3-stage convergence")
{
  requireConvergenceOrder(makeRKStepper(3, false), 5, 32);
}


TEST_CASE("Explicit Runge-Kutta Euler convergence")
{
  requireConvergenceOrder(
    [](auto rhs)
    {
      Matrix<> a(1, 1);
      a = 0.0;

      Vector<> b {1.0};
      Vector<> c {0.0};

      return ExplicitRungeKutta(rhs, a, b, c);
    },
    1, 2048
  );
}


TEST_CASE("Explicit Runge-Kutta midpoint convergence")
{
  requireConvergenceOrder(
    [](auto rhs)
    {
      Matrix<> a {
        {0.0, 0.0},
        {0.5, 0.0}
      };

      Vector<> b {0.0, 1.0};
      Vector<> c {0.0, 0.5};

      return ExplicitRungeKutta(rhs, a, b, c);
    },
    2, 128
  );
}


TEST_CASE("Classical RK4 convergence")
{
  requireConvergenceOrder(
    [](auto rhs)
    {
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

      return ExplicitRungeKutta(rhs, a, b, c);
    },
    4, 64
  );
}


TEST_CASE("Explicit Runge-Kutta rejects implicit tableau")
{
  auto rhs = std::make_shared<HarmonicOscillator>();

  Matrix<> a {
    {0.5, 0.0},
    {0.5, 0.5}
  };

  Vector<> b {0.5, 0.5};
  Vector<> c {0.5, 1.0};

  REQUIRE_THROWS_AS(
    ExplicitRungeKutta(rhs, a, b, c),
    std::invalid_argument
  );
}


TEST_CASE("Bogacki-Shampine third-order convergence")
{
  requireConvergenceOrder(
    [](auto rhs)
    {
      return BogackiShampine(rhs);
    },
    3, 64
  );
}


TEST_CASE("Bogacki-Shampine second-order convergence")
{
  requireConvergenceOrder(
    [](auto rhs)
    {
      return ExplicitRungeKutta(
        rhs,
        BogackiShampineA,
        BogackiShampineBHat,
        BogackiShampineC
      );
    },
    2, 128
  );
}
