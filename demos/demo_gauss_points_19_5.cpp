
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <stdexcept>

#include <implicitRK.hpp>
#include <gauss_points.hpp>

using namespace ASC_ode;


int main()
{
  constexpr int maxStages = 10;
  constexpr double tolerance = 1e-12;

  std::cout << std::setprecision(17);
  std::cerr << std::scientific << std::setprecision(8);

  std::cout << "stages,index,root,computed_point,"
            << "reference_point,absolute_error,residual\n";

  for (int stages = 1; stages <= maxStages; stages++)
  {
    auto points = GaussPointsAutoDiff(stages);

    Vector<> c(stages), weights(stages);

    GaussLegendre(c, weights);

    double maxError = 0.0;
    double maxResidual = 0.0;

    std::vector<double> P;

    for (int j = 0; j < stages; j++)
    {
      double error = std::abs(points[j] - c(j));

      // Transform the point back to [-1,1]
      double x = 2.0 * points[j] - 1.0;

      LegendrePolynomials(stages, x, P);

      double residual = std::abs(P[stages]);

      if (!std::isfinite(error) ||
          !std::isfinite(residual))
        throw std::runtime_error("Non-finite result");

      maxError = std::max(maxError, error);
      maxResidual = std::max(maxResidual, residual);

      std::cout << stages << ","
                << j << ","
                << x << ","
                << points[j] << ","
                << c(j) << ","
                << error << ","
                << residual << "\n";
    }

    std::cerr << "Stages: " << stages
              << " | Maximum error: " << maxError
              << " | Maximum residual: " << maxResidual
              << "\n";

    if (maxError > tolerance || maxResidual > tolerance)
      throw std::runtime_error("Gauss point check failed");
  }

  std::cerr << "\nAll Gauss point checks passed.\n";

  return 0;
}
