
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cmath>
#include <memory>
#include <vector>

#include <adaptive.hpp>
#include <embeddedRK.hpp>

using namespace ASC_ode;
using Catch::Approx;


namespace
{

  // Scalar test equation: y' = -y
  class ScalarDecay : public NonlinearFunction
  {
  public:
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }

    void evaluate(VectorView<double> x,
                  VectorView<double> f) const override
    {
      f(0) = -x(0);
    }

    void evaluateDeriv(VectorView<double> x,
                       MatrixView<double> df) const override
    {
      df(0,0) = -1.0;
    }
  };


  // Simulate a Newton failure after modifying the trial state
  class FailingTimeStepper : public EmbeddedTimeStepper
  {
  public:
    using EmbeddedTimeStepper::EmbeddedTimeStepper;

    int order() const override
    {
      return 1;
    }

    double doStepWithError(
      double tau, VectorView<double> y) override
    {
      if (tau > 0.25)
      {
        y(0) = 1000.0;

        throw std::domain_error("Newton did not converge");
      }

      y(0) += tau;

      return 0.0;
    }
  };

}


TEST_CASE("Paired time-stepper error estimation", "[adaptive]")
{
  auto rhs = std::make_shared<ScalarDecay>();

  PairedTimeStepper stepper(
    rhs,
    std::make_unique<ExplicitEuler>(rhs),
    std::make_unique<ImprovedEuler>(rhs),
    1
  );

  Vector<> y = {1.0};

  double error = stepper.doStepWithError(0.2, y);

  REQUIRE(stepper.order() == 1);

  // Explicit Euler: 0.8
  // Improved Euler: 0.82
  REQUIRE(y(0) == Approx(0.82));
  REQUIRE(error == Approx(0.02));
}


TEST_CASE("Adaptive solver error per unit time", "[adaptive]")
{
  auto rhs = std::make_shared<ScalarDecay>();

  PairedTimeStepper stepper(
    rhs,
    std::make_unique<ExplicitEuler>(rhs),
    std::make_unique<ImprovedEuler>(rhs),
    1
  );

  Vector<> y = {1.0};

  const double T = 1.03;
  const double tolerance = 1e-2;

  std::vector<double> times;

  auto stats = SolveODE_Adaptive(
    stepper,
    T,
    1.0,
    tolerance,
    y,
    [&](double t, VectorView<double> state)
    {
      times.push_back(t);
    }
  );

  REQUIRE(stats.accepted > 0);
  REQUIRE(stats.rejected > 0);
  REQUIRE(stats.newtonFailures == 0);

  REQUIRE(times.size() == stats.accepted + 1);

  REQUIRE(times.front() == 0.0);
  REQUIRE(times.back() == T);

  for (size_t i = 1; i < times.size(); i++)
  {
    REQUIRE(times[i] > times[i-1]);
    REQUIRE(times[i] <= T);
  }

  double error = std::abs(y(0) - std::exp(-T));

  REQUIRE(error < tolerance);
}


TEST_CASE("Adaptive solver error per step", "[adaptive]")
{
  auto rhs = std::make_shared<ScalarDecay>();

  PairedTimeStepper stepper(
    rhs,
    std::make_unique<ExplicitEuler>(rhs),
    std::make_unique<ImprovedEuler>(rhs),
    1
  );

  Vector<> y = {1.0};

  const double tolerance = 1e-4;

  auto stats = SolveODE_Adaptive(
    stepper,
    1.0,
    1.0,
    tolerance,
    y,
    {},
    ErrorControl::PerStep
  );

  REQUIRE(stats.accepted > 0);
  REQUIRE(stats.rejected > 0);

  REQUIRE(
    std::abs(y(0) - std::exp(-1.0)) < tolerance
  );
}


TEST_CASE("Adaptive solver restores state after Newton failure",
          "[adaptive]")
{
  auto rhs = std::make_shared<ScalarDecay>();

  FailingTimeStepper stepper(rhs);

  Vector<> y = {1.0};

  double finalTime = 0.0;

  auto stats = SolveODE_Adaptive(
    stepper,
    1.0,
    1.0,
    1e-3,
    y,
    [&](double t, VectorView<double> state)
    {
      finalTime = t;

      REQUIRE(state(0) == Approx(1.0 + t));
    }
  );

  REQUIRE(stats.accepted > 0);
  REQUIRE(stats.rejected > 0);
  REQUIRE(stats.newtonFailures > 0);

  REQUIRE(stats.rejected == stats.newtonFailures);

  REQUIRE(finalTime == 1.0);
  REQUIRE(y(0) == Approx(2.0));
}


TEST_CASE("Adaptive scaled error norm", "[adaptive]")
{
  Vector<> yold = {1.0, 1000.0};
  Vector<> ylow = {1.0, 1000.0};
  Vector<> yhigh = {1.01, 1001.0};

  AdaptiveErrorNorm unscaled;

  double expectedUnscaled = std::hypot(0.01, 1.0);

  REQUIRE(
    unscaled(yold, ylow, yhigh)
    == Approx(expectedUnscaled)
  );

  double atol = 0.1;
  double rtol = 0.01;

  AdaptiveErrorNorm scaled(atol, rtol);

  double e1 = 0.01 / (atol + rtol * 1.0);
  double e2 = 1.0 / (atol + rtol * 1000.0);

  double expectedScaled =
    std::sqrt((e1*e1 + e2*e2) / 2.0);

  REQUIRE(
    scaled(yold, ylow, yhigh)
    == Approx(expectedScaled)
  );
}


TEST_CASE("Bogacki-Shampine embedded error estimation", "[adaptive]")
{
  auto rhs = std::make_shared<ScalarDecay>();

  BogackiShampine stepper(rhs);

  ExplicitRungeKutta high(
    rhs,
    BogackiShampineA,
    BogackiShampineB,
    BogackiShampineC
  );

  ExplicitRungeKutta low(
    rhs,
    BogackiShampineA,
    BogackiShampineBHat,
    BogackiShampineC
  );

  Vector<> y = {1.0};
  Vector<> yhigh = {1.0};
  Vector<> ylow = {1.0};

  double tau = 0.2;

  high.doStep(tau, yhigh);
  low.doStep(tau, ylow);

  double error = stepper.doStepWithError(tau, y);

  REQUIRE(stepper.order() == 2);

  REQUIRE(y(0) == Approx(yhigh(0)).margin(1e-14));

  REQUIRE(
    error == Approx(std::abs(yhigh(0) - ylow(0))).margin(1e-14)
  );

  REQUIRE(error > 0.0);
}
