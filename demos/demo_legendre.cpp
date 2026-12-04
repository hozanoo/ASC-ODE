
#include <iostream>
#include <iomanip>
#include <vector>

#include <autodiff.hpp>
#include <legendre.hpp>

using namespace ASC_ode;


int main()
{
  constexpr int order = 5;
  constexpr int steps = 1000;

  std::vector<AutoDiff<1>> P;

  std::cout << std::setprecision(17);

  for (int i = 0; i <= steps; i++)
  {
    double x = -1.0 + 2.0 * i / steps;

    AutoDiff<1> adx = Variable<0>(x);

    LegendrePolynomials(order, adx, P);

    std::cout << x;

    for (int n = 0; n <= order; n++)
      std::cout << " " << P[n].value();

    for (int n = 0; n <= order; n++)
      std::cout << " " << P[n].deriv()[0];

    std::cout << "\n";
  }

  return 0;
}
