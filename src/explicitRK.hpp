
#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode
{

  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;

    size_t m_stages;
    size_t m_n;

    Vector<> m_k, m_y;

  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a,
                       const Vector<> &b,
                       const Vector<> &c)
      : TimeStepper(rhs), m_a(a), m_b(b), m_c(c),
        m_stages(c.size()), m_n(rhs->dimX()),
        m_k(m_stages*m_n), m_y(m_n)
    {
      if (m_stages == 0 ||
          a.rows() != m_stages ||
          a.cols() != m_stages ||
          b.size() != m_stages)
        throw std::invalid_argument("Invalid Butcher tableau dimensions");

      if (rhs->dimF() != m_n)
        throw std::invalid_argument("Invalid right-hand side dimensions");

      // Check that A is strictly lower triangular
      for (size_t i = 0; i < m_stages; i++)
        for (size_t j = i; j < m_stages; j++)
          if (m_a(i,j) != 0.0)
            throw std::invalid_argument(
              "Explicit Runge-Kutta requires a strictly lower triangular matrix"
            );
    }


  private:
    void computeStages(double tau, VectorView<double> y)
    {
      // Evaluate the stage slopes
      for (size_t i = 0; i < m_stages; i++)
      {
        m_y = y;

        for (size_t j = 0; j < i; j++)
          m_y += tau * m_a(i,j)
                 * m_k.range(j*m_n, (j+1)*m_n);

        m_rhs->evaluate(
          m_y,
          m_k.range(i*m_n, (i+1)*m_n)
        );
      }
    }

    void updateSolution(double tau,
                        VectorView<double> y,
                        const Vector<>& weights)
    {
      // Update the solution
      for (size_t i = 0; i < m_stages; i++)
        y += tau * weights(i)
             * m_k.range(i*m_n, (i+1)*m_n);
    }

  public:
    void doStep(double tau, VectorView<double> y) override
    {
      computeStages(tau, y);
      updateSolution(tau, y, m_b);
    }

    void doStepPair(double tau,
                    VectorView<double> y,
                    VectorView<double> ylow,
                    const Vector<>& bHat)
    {
      if (bHat.size() != m_stages ||
          y.size() != m_n ||
          ylow.size() != m_n)
        throw std::invalid_argument("Invalid embedded RK dimensions");

      ylow = y;

      computeStages(tau, y);

      updateSolution(tau, ylow, bHat);
      updateSolution(tau, y, m_b);
    }
  };

} // namespace ASC_ode

#endif
