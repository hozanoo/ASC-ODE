
#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "timestepper.hpp"

namespace ASC_ode
{

  class EmbeddedTimeStepper : public TimeStepper
  {
  public:
    using TimeStepper::TimeStepper;

    virtual double doStepWithError(
      double tau, VectorView<double> y) = 0;

    virtual int order() const = 0;

    void doStep(double tau, VectorView<double> y) override
    {
      doStepWithError(tau, y);
    }
  };


  // Euclidean or scaled RMS error norm
  class AdaptiveErrorNorm
  {
    double m_atol;
    double m_rtol;

  public:
    AdaptiveErrorNorm(double atol = 0.0, double rtol = 0.0)
      : m_atol(atol), m_rtol(rtol)
    {
      if (!std::isfinite(atol) || !std::isfinite(rtol) ||
          atol < 0.0 || rtol < 0.0 ||
          (rtol > 0.0 && atol == 0.0))
        throw std::invalid_argument("Invalid error tolerances");
    }

    double operator()(VectorView<double> yold,
                      VectorView<double> ylow,
                      VectorView<double> yhigh) const
    {
      bool scaled = m_atol > 0.0;
      double error = 0.0;

      for (size_t i = 0; i < yold.size(); i++)
      {
        if (!std::isfinite(ylow(i)) ||
            !std::isfinite(yhigh(i)))
          return std::numeric_limits<double>::infinity();

        double difference = yhigh(i) - ylow(i);

        if (scaled)
          difference /= m_atol + m_rtol * std::abs(yold(i));

        error = std::hypot(error, difference);
      }

      if (scaled)
        error /= std::sqrt(double(yold.size()));

      return error;
    }
  };


  // Error estimation using two independent time-steppers
  class PairedTimeStepper : public EmbeddedTimeStepper
  {
    std::unique_ptr<TimeStepper> m_low;
    std::unique_ptr<TimeStepper> m_high;

    int m_order;
    AdaptiveErrorNorm m_errorNorm;

    Vector<> m_ylow, m_yhigh;

  public:
    PairedTimeStepper(
      std::shared_ptr<NonlinearFunction> rhs,
      std::unique_ptr<TimeStepper> low,
      std::unique_ptr<TimeStepper> high,
      int lowerOrder,
      AdaptiveErrorNorm errorNorm = AdaptiveErrorNorm())
      : EmbeddedTimeStepper(rhs),
        m_low(std::move(low)),
        m_high(std::move(high)),
        m_order(lowerOrder),
        m_errorNorm(errorNorm),
        m_ylow(rhs->dimX()),
        m_yhigh(rhs->dimX())
    {
      if (!m_low || !m_high || lowerOrder <= 0)
        throw std::invalid_argument("Invalid time-stepper pair");
    }

    int order() const override
    {
      return m_order;
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_high->doStep(tau, y);
    }

    double doStepWithError(
      double tau, VectorView<double> y) override
    {
      m_ylow = y;
      m_yhigh = y;

      m_low->doStep(tau, m_ylow);
      m_high->doStep(tau, m_yhigh);

      double error = m_errorNorm(y, m_ylow, m_yhigh);

      y = m_yhigh;

      return error;
    }
  };


  enum class ErrorControl
  {
    PerUnitTime,
    PerStep
  };


  struct AdaptiveStats
  {
    size_t accepted = 0;
    size_t rejected = 0;
    size_t newtonFailures = 0;
  };


  inline AdaptiveStats SolveODE_Adaptive(
    EmbeddedTimeStepper& stepper,
    double tend,
    double tau,
    double tol,
    VectorView<double> y,
    std::function<void(double, VectorView<double>)> callback = {},
    ErrorControl control = ErrorControl::PerUnitTime)
  {
    if (!std::isfinite(tend) || tend < 0.0 ||
        !std::isfinite(tau) || tau <= 0.0 ||
        !std::isfinite(tol) || tol <= 0.0 ||
        stepper.order() <= 0 || y.size() == 0)
      throw std::invalid_argument("Invalid adaptive solver parameters");

    double t = 0.0;

    AdaptiveStats stats;

    Vector<> trial(y.size());

    constexpr double minFactor = 0.2;
    constexpr double maxFactor = 5.0;
    constexpr size_t maxConsecutiveRejections = 100;

    size_t consecutiveRejections = 0;

    if (callback)
      callback(t, y);

    while (t < tend)
    {
      // Do not advance beyond the final time
      double remaining = tend - t;
      tau = std::min(tau, remaining);

      if (tau <= 0.0 || t + tau <= t)
        throw std::runtime_error("Time-step size underflow");

      trial = y;

      double error = std::numeric_limits<double>::infinity();
      bool newtonFailed = false;

      try
      {
        error = stepper.doStepWithError(tau, trial);
      }
      catch (const std::domain_error&)
      {
        // Newton iteration did not converge
        newtonFailed = true;
        stats.newtonFailures++;
      }

      bool finiteState = true;

      for (size_t i = 0; i < trial.size(); i++)
        if (!std::isfinite(trial(i)))
          finiteState = false;

      bool validError =
        std::isfinite(error) && error >= 0.0;

      double target =
        control == ErrorControl::PerUnitTime
        ? tau * tol
        : tol;

      bool accept =
        !newtonFailed &&
        finiteState &&
        validError &&
        error <= target;

      double factor;

      if (newtonFailed || !finiteState || !validError)
      {
        factor = 0.5;
      }
      else if (error == 0.0)
      {
        factor = maxFactor;
      }
      else
      {
        double exponent =
          control == ErrorControl::PerUnitTime
          ? 1.0 / stepper.order()
          : 1.0 / (stepper.order() + 1);

        double safety =
          control == ErrorControl::PerUnitTime
          ? 0.5
          : 0.9;

        factor = std::pow(
          safety * (target / error), exponent
        );

        factor = std::clamp(
          factor, minFactor, maxFactor
        );
      }

      if (accept)
      {
        y = trial;

        t = tau == remaining ? tend : t + tau;

        stats.accepted++;
        consecutiveRejections = 0;

        if (callback)
          callback(t, y);
      }
      else
      {
        // The accepted state remains unchanged
        stats.rejected++;
        consecutiveRejections++;

        factor = std::min(factor, 0.9);

        if (consecutiveRejections >= maxConsecutiveRejections)
          throw std::runtime_error("Too many rejected steps");
      }

      tau *= factor;
    }

    return stats;
  }

} // namespace ASC_ode

#endif
