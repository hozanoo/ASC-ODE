
#ifndef ARENSTORF_HPP
#define ARENSTORF_HPP

#include <cmath>

#include <nonlinfunc.hpp>

namespace ASC_ode
{

  class Arenstorf : public NonlinearFunction
  {
    static constexpr double mu = 0.012277471;
    static constexpr double muHat = 1.0 - mu;

  public:
    size_t dimX() const override { return 4; }
    size_t dimF() const override { return 4; }

    void evaluate(VectorView<double> x,
                  VectorView<double> f) const override
    {
      double dx1 = x(0) + mu;
      double dx2 = x(0) - muHat;

      double r1 = std::hypot(dx1, x(1));
      double r2 = std::hypot(dx2, x(1));

      double N1 = r1*r1*r1;
      double N2 = r2*r2*r2;

      f(0) = x(2);
      f(1) = x(3);

      f(2) = x(0) + 2.0*x(3)
             - muHat*dx1/N1
             - mu*dx2/N2;

      f(3) = x(1) - 2.0*x(2)
             - muHat*x(1)/N1
             - mu*x(1)/N2;
    }

    void evaluateDeriv(VectorView<double> x,
                       MatrixView<double> df) const override
    {
      double dx1 = x(0) + mu;
      double dx2 = x(0) - muHat;

      double r1 = std::hypot(dx1, x(1));
      double r2 = std::hypot(dx2, x(1));

      double r13 = r1*r1*r1;
      double r23 = r2*r2*r2;

      double r15 = r13*r1*r1;
      double r25 = r23*r2*r2;

      double common = 1.0 - muHat/r13 - mu/r23;

      df = 0.0;

      df(0,2) = 1.0;
      df(1,3) = 1.0;

      df(2,0) = common
                + 3.0*muHat*dx1*dx1/r15
                + 3.0*mu*dx2*dx2/r25;

      df(2,1) = 3.0*muHat*dx1*x(1)/r15
                + 3.0*mu*dx2*x(1)/r25;

      df(3,0) = df(2,1);

      df(3,1) = common
                + 3.0*muHat*x(1)*x(1)/r15
                + 3.0*mu*x(1)*x(1)/r25;

      df(2,3) = 2.0;
      df(3,2) = -2.0;
    }
  };

} // namespace ASC_ode

#endif
