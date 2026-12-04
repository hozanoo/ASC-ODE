
#ifndef EMBEDDEDRK_HPP
#define EMBEDDEDRK_HPP

#include "adaptive.hpp"
#include "explicitRK.hpp"

namespace ASC_ode
{

  class EmbeddedExplicitRungeKutta : public EmbeddedTimeStepper
  {
    ExplicitRungeKutta m_stepper;

    Vector<> m_bHat;
    Vector<> m_ylow, m_yhigh;

    int m_order;
    AdaptiveErrorNorm m_errorNorm;

  public:
    EmbeddedExplicitRungeKutta(
      std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<>& a,
      const Vector<>& b,
      const Vector<>& c,
      const Vector<>& bHat,
      int lowerOrder,
      AdaptiveErrorNorm errorNorm = AdaptiveErrorNorm())
      : EmbeddedTimeStepper(rhs),
        m_stepper(rhs, a, b, c),
        m_bHat(bHat),
        m_ylow(rhs->dimX()),
        m_yhigh(rhs->dimX()),
        m_order(lowerOrder),
        m_errorNorm(errorNorm)
    {
      if (bHat.size() != c.size() || lowerOrder <= 0)
        throw std::invalid_argument("Invalid embedded RK parameters");
    }

    int order() const override
    {
      return m_order;
    }

    double doStepWithError(
      double tau, VectorView<double> y) override
    {
      m_yhigh = y;

      m_stepper.doStepPair(
        tau, m_yhigh, m_ylow, m_bHat
      );

      double error = m_errorNorm(
        y, m_ylow, m_yhigh
      );

      y = m_yhigh;

      return error;
    }
  };


  // Bogacki-Shampine 3(2) Butcher tableau
  inline const Matrix<> BogackiShampineA {
    {0.0,   0.0,   0.0,   0.0},
    {0.5,   0.0,   0.0,   0.0},
    {0.0,   0.75,  0.0,   0.0},
    {2.0/9, 1.0/3, 4.0/9, 0.0}
  };

  inline const Vector<> BogackiShampineB {
    2.0/9, 1.0/3, 4.0/9, 0.0
  };

  inline const Vector<> BogackiShampineBHat {
    7.0/24, 1.0/4, 1.0/3, 1.0/8
  };

  inline const Vector<> BogackiShampineC {
    0.0, 0.5, 0.75, 1.0
  };


  class BogackiShampine : public EmbeddedExplicitRungeKutta
  {
  public:
    BogackiShampine(
      std::shared_ptr<NonlinearFunction> rhs,
      AdaptiveErrorNorm errorNorm = AdaptiveErrorNorm())
      : EmbeddedExplicitRungeKutta(
          rhs,
          BogackiShampineA,
          BogackiShampineB,
          BogackiShampineC,
          BogackiShampineBHat,
          2,
          errorNorm)
    {}
  };

} // namespace ASC_ode

#endif
