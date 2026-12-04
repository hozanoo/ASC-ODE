
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <autodiff.hpp>
#include <pendulum_ad.hpp>

using namespace ASC_ode;
using Catch::Approx;


TEST_CASE("AutoDiff arithmetic operators", "[autodiff]")
{
  AutoDiff<2> x = Variable<0>(2.0);
  AutoDiff<2> y = Variable<1>(4.0);

  auto check = [](const AutoDiff<2>& result,
                  double value, double dx, double dy)
  {
    REQUIRE(result.value() == Approx(value));
    REQUIRE(result.deriv()[0] == Approx(dx).margin(1e-12));
    REQUIRE(result.deriv()[1] == Approx(dy).margin(1e-12));
  };

  check(x + y, 6.0, 1.0, 1.0);
  check(x - y, -2.0, 1.0, -1.0);
  check(x * y, 8.0, 4.0, 2.0);
  check(x / y, 0.5, 0.25, -0.125);
  check(-x, -2.0, -1.0, 0.0);
}


TEST_CASE("AutoDiff scalar operators", "[autodiff]")
{
  AutoDiff<2> x = Variable<0>(2.0);

  auto check = [](const AutoDiff<2>& result,
                  double value, double dx)
  {
    REQUIRE(result.value() == Approx(value));
    REQUIRE(result.deriv()[0] == Approx(dx).margin(1e-12));
    REQUIRE(result.deriv()[1] == Approx(0.0).margin(1e-12));
  };

  check(x + 3, 5.0, 1.0);
  check(3 + x, 5.0, 1.0);

  check(x - 3, -1.0, 1.0);
  check(3 - x, 1.0, -1.0);

  check(x * 3, 6.0, 3.0);
  check(3 * x, 6.0, 3.0);

  check(x / 4, 0.5, 0.25);
  check(4 / x, 2.0, -1.0);
}


TEST_CASE("AutoDiff second derivatives", "[autodiff]")
{
  AutoDiff<1, AutoDiff<1>> x{Variable<0>(2.0)};

  // f(x) = x^2
  auto square = x * x;

  REQUIRE(square.value().value() == Approx(4.0));
  REQUIRE(square.deriv()[0].value() == Approx(4.0));
  REQUIRE(square.deriv()[0].deriv()[0] == Approx(2.0));

  // f(x) = 1/x
  auto reciprocal = 1.0 / x;

  REQUIRE(reciprocal.value().value() == Approx(0.5));
  REQUIRE(reciprocal.deriv()[0].value() == Approx(-0.25));
  REQUIRE(reciprocal.deriv()[0].deriv()[0] == Approx(0.25));
}


TEST_CASE("AutoDiff mathematical functions", "[autodiff]")
{
  AutoDiff<2> x = Variable<0>(2.0);
  AutoDiff<2> y = Variable<1>(3.0);

  auto check = [](const AutoDiff<2>& result,
                  double value, double dx, double dy)
  {
    REQUIRE(result.value() == Approx(value));
    REQUIRE(result.deriv()[0] == Approx(dx).margin(1e-12));
    REQUIRE(result.deriv()[1] == Approx(dy).margin(1e-12));
  };

  check(sin(x), std::sin(2.0), std::cos(2.0), 0.0);

  check(cos(x), std::cos(2.0), -std::sin(2.0), 0.0);

  check(exp(x), std::exp(2.0), std::exp(2.0), 0.0);

  check(log(x), std::log(2.0), 0.5, 0.0);

  // Composition of functions
  check(
    exp(x * y),
    std::exp(6.0),
    3.0 * std::exp(6.0),
    2.0 * std::exp(6.0)
  );

  check(
    log(x * y),
    std::log(6.0),
    0.5,
    1.0 / 3.0
  );
}


TEST_CASE("AutoDiff mathematical second derivatives", "[autodiff]")
{
  AutoDiff<1, AutoDiff<1>> x{Variable<0>(2.0)};

  auto check = [](const AutoDiff<1, AutoDiff<1>>& result,
                  double value, double first, double second)
  {
    REQUIRE(result.value().value() == Approx(value));
    REQUIRE(result.deriv()[0].value() == Approx(first));
    REQUIRE(result.deriv()[0].deriv()[0] == Approx(second));
  };

  check(
    sin(x),
    std::sin(2.0),
    std::cos(2.0),
    -std::sin(2.0)
  );

  check(
    cos(x),
    std::cos(2.0),
    -std::sin(2.0),
    -std::cos(2.0)
  );

  check(
    exp(x),
    std::exp(2.0),
    std::exp(2.0),
    std::exp(2.0)
  );

  check(
    log(x),
    std::log(2.0),
    0.5,
    -0.25
  );
}



TEST_CASE("Pendulum AutoDiff Jacobian", "[autodiff][pendulum]")
{
  const double length = 2.0;
  const double gravity = 9.81;

  PendulumAD pendulum(length, gravity);

  for (double alpha : {0.0, 0.5, -1.2, 2.5})
  {
    Vector<> x = {alpha, 0.7};
    Vector<> f(2);
    Matrix<> df(2, 2);

    pendulum.evaluate(x, f);
    pendulum.evaluateDeriv(x, df);

    CAPTURE(alpha);

    // Check function values
    REQUIRE(f(0) == Approx(x(1)));

    REQUIRE(f(1) ==
      Approx(-gravity / length * std::sin(alpha)).margin(1e-12));

    // Check the automatically computed Jacobian
    REQUIRE(df(0,0) == Approx(0.0).margin(1e-12));
    REQUIRE(df(0,1) == Approx(1.0));

    REQUIRE(df(1,0) ==
      Approx(-gravity / length * std::cos(alpha)).margin(1e-12));

    REQUIRE(df(1,1) == Approx(0.0).margin(1e-12));
  }
}


