
#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <cmath>
#include <stdexcept>

#include <Newton.hpp>
#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};

class DistanceConstraint
{
public:
  double length;
  std::array<Connector,2> connectors;

  double lambda = 0.0;
  double dlambda = 0.0;
  double ddlambda = 0.0;
};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  bool m_constraintsInitialized = false;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s); 
    return m_springs.size()-1;
  }


  size_t addConstraint (DistanceConstraint c)
  {
    if (!std::isfinite(c.length) || c.length <= 0.0)
      throw std::invalid_argument("Invalid constraint length");

    auto validConnector = [&](Connector con)
    {
      if (con.type == Connector::FIX)
        return con.nr < m_fixes.size();

      if (con.type == Connector::MASS)
        return con.nr < m_masses.size();

      return false;
    };

    auto [c1,c2] = c.connectors;

    if (!validConnector(c1) || !validConnector(c2))
      throw std::invalid_argument("Invalid constraint connector");

    if (c1.type == Connector::FIX &&
        c2.type == Connector::FIX)
      throw std::invalid_argument("Constraint requires a mass");

    if (c1.type == c2.type && c1.nr == c2.nr)
      throw std::invalid_argument("Constraint requires distinct points");

    m_constraints.push_back(c);
    m_constraintsInitialized = false;

    return m_constraints.size()-1;
  }

  size_t positionSize() const
  {
    return D*m_masses.size();
  }

  size_t stateSize() const
  {
    return positionSize() + m_constraints.size();
  }

  bool constraintsInitialized() const
  {
    return m_constraintsInitialized;
  }


  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }
  auto & constraints() { return m_constraints; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    size_t n = positionSize();

    if (values.size() != stateSize() ||
        dvalues.size() != stateSize() ||
        ddvalues.size() != stateSize())
      throw std::invalid_argument("Invalid state dimensions");

    auto valmat = values.range(0,n).asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.range(0,n).asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.range(0,n).asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }

    for (size_t i = 0; i < m_constraints.size(); i++)
      {
        values(n+i) = m_constraints[i].lambda;
        dvalues(n+i) = m_constraints[i].dlambda;
        ddvalues(n+i) = m_constraints[i].ddlambda;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    size_t n = positionSize();

    if (values.size() != stateSize() ||
        dvalues.size() != stateSize() ||
        ddvalues.size() != stateSize())
      throw std::invalid_argument("Invalid state dimensions");

    auto valmat = values.range(0,n).asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.range(0,n).asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.range(0,n).asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }

    for (size_t i = 0; i < m_constraints.size(); i++)
      {
        m_constraints[i].lambda = values(n+i);
        m_constraints[i].dlambda = dvalues(n+i);
        m_constraints[i].ddlambda = ddvalues(n+i);
      }

    m_constraintsInitialized = true;
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// right-hand side for the Newmark solvers: the accelerations M^{-1} F(x) of all masses
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  virtual size_t dimX() const override { return mss.stateSize(); }
  virtual size_t dimF() const override{ return mss.stateSize(); }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f = 0.0;

    size_t n = mss.positionSize();

    auto xmat = x.range(0,n).asMatrix(mss.masses().size(), D);
    auto fmat = f.range(0,n).asMatrix(mss.masses().size(), D);

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX)
          p1 = mss.fixes()[c1.nr].pos;
        else
          p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX)
          p2 = mss.fixes()[c2.nr].pos;
        else
          p2 = xmat.row(c2.nr);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }

    // Distance constraints and Lagrange multiplier forces
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        auto constraint = mss.constraints()[k];
        auto [c1,c2] = constraint.connectors;

        Vec<D> p1, p2;

        if (c1.type == Connector::FIX)
          p1 = mss.fixes()[c1.nr].pos;
        else
          p1 = xmat.row(c1.nr);

        if (c2.type == Connector::FIX)
          p2 = mss.fixes()[c2.nr].pos;
        else
          p2 = xmat.row(c2.nr);

        Vec<D> r;
        r = p1-p2;

        double length = norm(r);
        double lambda = x(n+k);

        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += 2.0*lambda*r;

        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= 2.0*lambda*r;

        f(n+k) = length*length
                 - constraint.length*constraint.length;
      }

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;
  }


  void initializeConstrainedState (
    VectorView<double> x,
    VectorView<double> dx,
    VectorView<double> ddx) const
  {
    size_t n = mss.positionSize();
    size_t nc = mss.constraints().size();

    if (nc == 0)
      return;

    Matrix<> C(nc,n);
    Matrix<> G(nc,nc);

    Vector<> correction(nc);
    Vector<> lambda(nc);
    Vector<> freeAcceleration(dimF());

    C = 0.0;
    G = 0.0;

    for (size_t k = 0; k < nc; k++)
      {
        auto constraint = mss.constraints()[k];
        auto [c1,c2] = constraint.connectors;

        double distanceSquared = 0.0;
        double radialVelocity = 0.0;
        double relativeVelocitySquared = 0.0;

        for (size_t d = 0; d < D; d++)
          {
            double p1 = c1.type == Connector::FIX
              ? mss.fixes()[c1.nr].pos(d)
              : x(D*c1.nr+d);

            double p2 = c2.type == Connector::FIX
              ? mss.fixes()[c2.nr].pos(d)
              : x(D*c2.nr+d);

            double v1 = c1.type == Connector::FIX
              ? 0.0 : dx(D*c1.nr+d);

            double v2 = c2.type == Connector::FIX
              ? 0.0 : dx(D*c2.nr+d);

            double r = p1-p2;
            double v = v1-v2;

            distanceSquared += r*r;
            radialVelocity += r*v;
            relativeVelocitySquared += v*v;

            if (c1.type == Connector::MASS)
              C(k,D*c1.nr+d) = 2.0*r;

            if (c2.type == Connector::MASS)
              C(k,D*c2.nr+d) = -2.0*r;
          }

        if (std::abs(distanceSquared -
                     constraint.length*constraint.length) > 1e-8)
          throw std::invalid_argument(
            "Inconsistent initial constraint position");

        if (std::abs(radialVelocity) > 1e-8)
          throw std::invalid_argument(
            "Inconsistent initial constraint velocity");

        correction(k) = -2.0*relativeVelocitySquared;

        x(n+k) = 0.0;
        dx(n+k) = 0.0;
        ddx(n+k) = 0.0;
      }

    // Accelerations without constraint forces
    evaluate(x, freeAcceleration);

    // Assemble C * M^{-1} * C^T
    for (size_t j = 0; j < n; j++)
      {
        double mass = mss.masses()[j/D].mass;

        if (!std::isfinite(mass) || mass <= 0.0)
          throw std::invalid_argument("Invalid mass");

        for (size_t k = 0; k < nc; k++)
          {
            correction(k) -= C(k,j)*freeAcceleration(j);

            for (size_t l = 0; l < nc; l++)
              G(k,l) += C(k,j)*C(l,j)/mass;
          }
      }

    // Solve for the initial Lagrange multipliers
    calcInverse(G);

    lambda = G*correction;

    for (size_t k = 0; k < nc; k++)
      {
        if (!std::isfinite(lambda(k)))
          throw std::runtime_error(
            "Invalid initial Lagrange multiplier");

        x(n+k) = lambda(k);
      }

    // Consistent initial physical accelerations
    evaluate(x, freeAcceleration);

    ddx.range(0,n) = freeAcceleration.range(0,n);
  }

  

  void evaluateDerivNumerical (VectorView<double> x, MatrixView<double> df) const
  {
    // numerical differentiation, the exact derivative is an exercise
    double eps = 1e-8;
    Vector<> xl(dimX()), xr(dimX()), fl(dimF()), fr(dimF());
    for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xl(i) -= eps;
        xr = x;
        xr(i) += eps;
        evaluate (xl, fl);
        evaluate (xr, fr);
        df.col(i) = 1/(2*eps) * (fr-fl);
      }
  }


  virtual void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;

    size_t n = mss.positionSize();

    auto position = [&](Connector con, size_t d)
    {
      if (con.type == Connector::FIX)
        return mss.fixes()[con.nr].pos(d);

      return x(D*con.nr+d);
    };

    // Exact derivatives of spring forces
    for (const auto & spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;

        std::array<double,D> r;
        double r2 = 0.0;

        for (size_t d = 0; d < D; d++)
          {
            r[d] = position(c1,d)-position(c2,d);
            r2 += r[d]*r[d];
          }

        double length = std::sqrt(r2);

        if (!std::isfinite(length) || length == 0.0)
          throw std::domain_error("Invalid spring length");

        double length3 = length*length*length;

        for (size_t i = 0; i < D; i++)
          for (size_t j = 0; j < D; j++)
            {
              double delta = i == j ? 1.0 : 0.0;

              double H = spring.stiffness *
                ((1.0-spring.length/length)*delta
                 + spring.length*r[i]*r[j]/length3);

              if (c1.type == Connector::MASS)
                {
                  double mass1 = mss.masses()[c1.nr].mass;

                  df(D*c1.nr+i,D*c1.nr+j) -= H/mass1;

                  if (c2.type == Connector::MASS)
                    df(D*c1.nr+i,D*c2.nr+j) += H/mass1;
                }

              if (c2.type == Connector::MASS)
                {
                  double mass2 = mss.masses()[c2.nr].mass;

                  df(D*c2.nr+i,D*c2.nr+j) -= H/mass2;

                  if (c1.type == Connector::MASS)
                    df(D*c2.nr+i,D*c1.nr+j) += H/mass2;
                }
            }
      }

    // Exact derivatives of distance constraints
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        const auto & constraint = mss.constraints()[k];
        auto [c1,c2] = constraint.connectors;

        double lambda = x(n+k);

        for (size_t d = 0; d < D; d++)
          {
            double r = position(c1,d)-position(c2,d);

            if (c1.type == Connector::MASS)
              {
                size_t i = D*c1.nr+d;
                double mass1 = mss.masses()[c1.nr].mass;

                df(i,i) += 2.0*lambda/mass1;

                df(i,n+k) += 2.0*r/mass1;
                df(n+k,i) += 2.0*r;

                if (c2.type == Connector::MASS)
                  df(i,D*c2.nr+d) -= 2.0*lambda/mass1;
              }

            if (c2.type == Connector::MASS)
              {
                size_t i = D*c2.nr+d;
                double mass2 = mss.masses()[c2.nr].mass;

                df(i,i) += 2.0*lambda/mass2;

                df(i,n+k) -= 2.0*r/mass2;
                df(n+k,i) -= 2.0*r;

                if (c1.type == Connector::MASS)
                  df(i,D*c1.nr+d) -= 2.0*lambda/mass2;
              }
          }
      }
  }  
};

#endif
