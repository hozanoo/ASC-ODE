
#ifndef GAUSS_POINTS_HPP
#define GAUSS_POINTS_HPP

#include <vector>
#include <cmath>
#include <numbers>
#include <algorithm>
#include <stdexcept>

#include <autodiff.hpp>
#include <legendre.hpp>

namespace ASC_ode
{

  inline std::vector<double> GaussPointsAutoDiff(int stages)
  {
    if (stages <= 0)
      throw std::invalid_argument("Invalid number of stages");

    constexpr double tolerance = 1e-14;
    constexpr int maxIterations = 100;

    std::vector<double> points(stages);
    std::vector<AutoDiff<1>> P;

    for (int j = 0; j < stages; j++)
    {
      double x = std::cos(
        std::numbers::pi * (j + 0.75) / (stages + 0.5)
      );

      bool converged = false;

      // Newton iteration using automatic differentiation
      for (int k = 0; k < maxIterations; k++)
      {
        AutoDiff<1> adx = Variable<0>(x);

        LegendrePolynomials(stages, adx, P);

        double value = P[stages].value();
        double derivative = P[stages].deriv()[0];

        if (!std::isfinite(value) ||
            !std::isfinite(derivative) ||
            derivative == 0.0)
          throw std::runtime_error("Invalid Newton iteration");

        double correction = value / derivative;

        x -= correction;

        if (std::abs(correction) <= tolerance)
        {
          converged = true;
          break;
        }
      }

      if (!converged)
        throw std::runtime_error("Newton iteration did not converge");

      // Transform the root from [-1,1] to [0,1]
      points[j] = 0.5 * (x + 1.0);
    }

    std::sort(points.begin(), points.end());

    return points;
  }

} // namespace ASC_ode

#endif
