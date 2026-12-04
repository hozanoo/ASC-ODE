
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <string>
#include <stdexcept>

#include <implicitRK.hpp>

using namespace ASC_ode;


void CheckTableau(const std::string& name,
                  const Vector<>& c,
                  const Matrix<>& a_ref,
                  const Vector<>& b_ref)
{
  auto [a, b] = computeABfromC(c);

  double max_a_error = 0.0;
  double max_b_error = 0.0;

  const double tolerance = 1e-12;

  // Compare matrix coefficients
  for (size_t i = 0; i < c.size(); i++)
    for (size_t j = 0; j < c.size(); j++)
    {
      double error = std::abs(a(i,j) - a_ref(i,j));

      if (!std::isfinite(error))
        throw std::runtime_error("Non-finite matrix coefficient");

      max_a_error = std::max(max_a_error, error);

      std::cout << name << ",A,"
                << i+1 << "," << j+1 << ","
                << a(i,j) << ","
                << a_ref(i,j) << ","
                << error << "\n";
    }

  // Compare weight coefficients
  for (size_t i = 0; i < c.size(); i++)
  {
    double error = std::abs(b(i) - b_ref(i));

    if (!std::isfinite(error))
      throw std::runtime_error("Non-finite weight coefficient");

    max_b_error = std::max(max_b_error, error);

    std::cout << name << ",b,"
              << i+1 << ",,"
              << b(i) << ","
              << b_ref(i) << ","
              << error << "\n";
  }

  std::cerr << name << "\n";
  std::cerr << "  Maximum A error: " << max_a_error << "\n";
  std::cerr << "  Maximum b error: " << max_b_error << "\n";

  if (max_a_error > tolerance || max_b_error > tolerance)
    throw std::runtime_error(name + ": Tableau check failed");

  std::cerr << "  PASSED\n\n";
}


int main()
{
  std::cout << std::setprecision(17);
  std::cerr << std::scientific << std::setprecision(8);

  std::cout << "method,coefficient,row,column,"
            << "computed,reference,absolute_error\n";

  // Gauss-Legendre with 2 stages
  CheckTableau(
    "Gauss-Legendre 2",
    Gauss2c,
    Gauss2a,
    Gauss2b
  );

  // Gauss-Legendre with 3 stages
  const double r15 = std::sqrt(15.0);

  Matrix<> gauss3_a {
    {
      5.0/36,
      2.0/9 - r15/15,
      5.0/36 - r15/30
    },
    {
      5.0/36 + r15/24,
      2.0/9,
      5.0/36 - r15/24
    },
    {
      5.0/36 + r15/30,
      2.0/9 + r15/15,
      5.0/36
    }
  };

  Vector<> gauss3_b {
    5.0/18, 4.0/9, 5.0/18
  };

  CheckTableau(
    "Gauss-Legendre 3",
    Gauss3c,
    gauss3_a,
    gauss3_b
  );

  // Radau IIA with 2 stages
  Vector<> radau2_c {
    1.0/3, 1.0
  };

  Matrix<> radau2_a {
    {5.0/12, -1.0/12},
    {3.0/4,   1.0/4}
  };

  Vector<> radau2_b {
    3.0/4, 1.0/4
  };

  CheckTableau(
    "Radau IIA 2",
    radau2_c,
    radau2_a,
    radau2_b
  );

  // Radau IIA with 3 stages
  const double r6 = std::sqrt(6.0);

  Vector<> radau3_c {
    (4-r6)/10,
    (4+r6)/10,
    1.0
  };

  Matrix<> radau3_a {
    {
      (88-7*r6)/360,
      (296-169*r6)/1800,
      (-2+3*r6)/225
    },
    {
      (296+169*r6)/1800,
      (88+7*r6)/360,
      (-2-3*r6)/225
    },
    {
      (16-r6)/36,
      (16+r6)/36,
      1.0/9
    }
  };

  Vector<> radau3_b {
    (16-r6)/36,
    (16+r6)/36,
    1.0/9
  };

  CheckTableau(
    "Radau IIA 3",
    radau3_c,
    radau3_a,
    radau3_b
  );

  std::cerr << "All four Butcher tableau checks passed.\n";

  return 0;
}
