
#ifndef OREGONATOR_HPP
#define OREGONATOR_HPP

#include <nonlinfunc.hpp>
#include <autodiff.hpp>

namespace ASC_ode
{

  class Oregonator : public NonlinearFunction
  {
    static constexpr double k1 = 1.34;
    static constexpr double k2 = 1.6e9;
    static constexpr double k3 = 8.0e3;
    static constexpr double k4 = 4.0e7;
    static constexpr double k5 = 1.0;

  public:
    size_t dimX() const override { return 5; }
    size_t dimF() const override { return 5; }

    template <typename T>
    void T_evaluate(VectorView<T> c,
                    VectorView<T> f) const
    {
      T r1 = k1 * c(0) * c(1);
      T r2 = k2 * c(1) * c(2);
      T r3 = k3 * c(0) * c(2);
      T r4 = k4 * c(2) * c(2);
      T r5 = k5 * c(4);

      f(0) = -r1 - r3 + r4;
      f(1) = -r1 - r2 + r5;
      f(2) = r1 - r2 + r3 - 2.0*r4;
      f(3) = r1 + 2.0*r2 + r4;
      f(4) = r3 - r5;
    }

    void evaluate(VectorView<double> c,
                  VectorView<double> f) const override
    {
      T_evaluate<double>(c, f);
    }

    void evaluateDeriv(VectorView<double> c,
                       MatrixView<double> df) const override
    {
      Vector<AutoDiff<5>> c_ad(5);
      Vector<AutoDiff<5>> f_ad(5);

      for (size_t i = 0; i < 5; i++)
      {
        c_ad(i) = AutoDiff<5>(c(i));
        c_ad(i).deriv()[i] = 1.0;
      }

      T_evaluate<AutoDiff<5>>(c_ad, f_ad);

      for (size_t i = 0; i < 5; i++)
        for (size_t j = 0; j < 5; j++)
          df(i,j) = f_ad(i).deriv()[j];
    }
  };

} // namespace ASC_ode

#endif
