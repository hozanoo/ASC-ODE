
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_message.hpp>

#include <cmath>
#include <algorithm>

#include "../mechsystem/mass_spring.hpp"

using Catch::Approx;


namespace
{

  template <int D>
  void compareJacobians(MSS_Function<D>& rhs,
                        VectorView<double> x)
  {
    Matrix<> exact(rhs.dimF(), rhs.dimX());
    Matrix<> numerical(rhs.dimF(), rhs.dimX());

    rhs.evaluateDeriv(x, exact);
    rhs.evaluateDerivNumerical(x, numerical);

    double maxAbsoluteError = 0.0;
    double maxScaledError = 0.0;

    for (size_t i = 0; i < rhs.dimF(); i++)
      for (size_t j = 0; j < rhs.dimX(); j++)
        {
          REQUIRE(std::isfinite(exact(i,j)));
          REQUIRE(std::isfinite(numerical(i,j)));

          double error = std::abs(
            exact(i,j)-numerical(i,j)
          );

          double scaledError =
            error/std::max(1.0,std::abs(exact(i,j)));

          maxAbsoluteError = std::max(
            maxAbsoluteError, error
          );

          maxScaledError = std::max(
            maxScaledError, scaledError
          );
        }

    CAPTURE(maxAbsoluteError, maxScaledError);

    REQUIRE(maxScaledError < 5e-6);
  }

}


TEST_CASE("Exact spring Jacobian in 2D", "[mechanical]")
{
  MassSpringSystem<2> mss;

  auto anchor = mss.addFix(
    Fix<2>{{0.0, 0.0}}
  );

  auto bob = mss.addMass(
    Mass<2>{2.0, {2.0, 0.0}}
  );

  mss.addSpring(
    Spring{1.0, 10.0, {anchor, bob}}
  );

  MSS_Function<2> rhs(mss);

  Vector<> x = {2.0, 0.0};

  Matrix<> jacobian(2,2);

  rhs.evaluateDeriv(x, jacobian);

  // Exact analytical values
  REQUIRE(jacobian(0,0) == Approx(-5.0));
  REQUIRE(jacobian(1,1) == Approx(-2.5));

  REQUIRE(jacobian(0,1) == Approx(0.0));
  REQUIRE(jacobian(1,0) == Approx(0.0));

  compareJacobians(rhs, x);
}


TEST_CASE("Exact spring and constraint Jacobian in 3D",
          "[mechanical]")
{
  MassSpringSystem<3> mss;

  mss.setGravity(Vec<3>{0.0, 0.0, -9.81});

  auto anchor = mss.addFix(
    Fix<3>{{0.0, 0.0, 0.0}}
  );

  auto mA = mss.addMass(
    Mass<3>{2.0, {1.0, 0.0, 0.0}}
  );

  auto mB = mss.addMass(
    Mass<3>{3.0, {2.0, 0.0, 0.0}}
  );

  mss.addSpring(
    Spring{1.0, 10.0, {anchor, mA}}
  );

  mss.addSpring(
    Spring{1.0, 20.0, {mA, mB}}
  );

  mss.addSpring(
    Spring{2.0, 15.0, {mB, anchor}}
  );

  mss.addConstraint(
    DistanceConstraint{1.0, {anchor, mA}}
  );

  mss.addConstraint(
    DistanceConstraint{1.0, {mA, mB}}
  );

  MSS_Function<3> rhs(mss);

  REQUIRE(rhs.dimX() == 8);
  REQUIRE(rhs.dimF() == 8);

  // Initial configuration with nonzero multipliers
  Vector<> x = {
    1.0, 0.0, 0.0,
    2.0, 0.0, 0.0,
    -2.0, 0.7
  };

  compareJacobians(rhs, x);

  // Non-axis-aligned configuration
  x(0) = 1.1;
  x(1) = 0.2;
  x(2) = -0.1;

  x(3) = 1.8;
  x(4) = 0.5;
  x(5) = -0.4;

  compareJacobians(rhs, x);

  // Different multiplier values
  x(6) = 3.5;
  x(7) = -1.2;

  compareJacobians(rhs, x);
}
