/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_OperatorTable.cpp
 * @brief  Implementation of CD_OperatorTable.H
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_OperatorTable.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

namespace {
Real
opExp(Real a)
{
  return std::exp(a);
}

Real
opLog(Real a)
{
  return std::log(a);
}

Real
opSqrt(Real a)
{
  return std::sqrt(a);
}

Real
opAbs(Real a)
{
  return std::abs(a);
}

Real
opStep(Real a)
{
  return (a >= 0.0) ? 1.0 : 0.0;
}

Real
opPow(Real a, Real b)
{
  return std::pow(a, b);
}

Real
opAtan2(Real a, Real b)
{
  return std::atan2(a, b);
}

Real
opSin(Real a)
{
  return std::sin(a);
}

Real
opCos(Real a)
{
  return std::cos(a);
}

Real
opTan(Real a)
{
  return std::tan(a);
}

Real
opTanh(Real a)
{
  return std::tanh(a);
}

Real
opMin(Real a, Real b)
{
  return std::min(a, b);
}

Real
opMax(Real a, Real b)
{
  return std::max(a, b);
}
} // namespace

OperatorTable::OperatorTable()
{
  using S = Shape;

  const auto function1 = [this](const std::string& name, Real (*f)(Real), const std::string& description) {
    this->add(Operator{name, Kind::Function, {S::Scalar}, S::Scalar, description, 0.0, f, nullptr});
  };

  const auto function2 = [this](const std::string& name, Real (*f)(Real, Real), const std::string& description) {
    this->add(Operator{name, Kind::Function, {S::Scalar, S::Scalar}, S::Scalar, description, 0.0, nullptr, f});
  };

  const auto constant = [this](const std::string& name, const Real value, const std::string& description) {
    this->add(Operator{name, Kind::Constant, {}, S::Scalar, description, value, nullptr, nullptr});
  };

  function1("exp", opExp, "Exponential function.");
  function1("log", opLog, "Natural logarithm.");
  function1("sqrt", opSqrt, "Square root.");
  function1("abs", opAbs, "Absolute value.");
  function1("sin", opSin, "Sine, of an angle in radians.");
  function1("cos", opCos, "Cosine, of an angle in radians.");
  function1("tan", opTan, "Tangent, of an angle in radians.");
  function1("tanh", opTanh, "Hyperbolic tangent.");
  function1("step", opStep, "Unit step: 1 for arguments of at least 0, and 0 otherwise.");
  function2("pow", opPow, "pow(a, b) is a raised to the power b, also written a ^ b.");
  function2("atan2", opAtan2, "atan2(y, x) is the angle in radians of the point (x, y) from the x axis.");
  function2("min", opMin, "The smaller of two values.");
  function2("max", opMax, "The larger of two values.");

  this->add(Operator{"norm", Kind::Function, {S::Vector}, S::Scalar, "Length of a vector.", 0.0, nullptr, nullptr});
  this->add(Operator{"dot",
                     Kind::Function,
                     {S::Vector, S::Vector},
                     S::Scalar,
                     "Dot product of two vectors.",
                     0.0,
                     nullptr,
                     nullptr});
  this->add(Operator{"cross",
                     Kind::Function,
                     {S::Vector, S::Vector},
                     S::Vector,
                     "Cross product of two vectors. In 3D only.",
                     0.0,
                     nullptr,
                     nullptr});
  this->add(Operator{"if",
                     Kind::Function,
                     {S::Scalar, S::Scalar, S::Scalar},
                     S::Scalar,
                     "if(c, a, b) is a where c is not 0, and b where c is 0.",
                     0.0,
                     nullptr,
                     nullptr});

  constant("pi", M_PI, "The ratio of a circle's circumference to its diameter.");
  constant("qe", Units::Qe, "Elementary charge (C).");
  constant("eV", Units::eV, "One electron volt (J).");
  constant("kB", Units::kb, "Boltzmann constant (J/K).");
  constant("eps0", Units::eps0, "Vacuum permittivity (F/m).");
  constant("c0", Units::c, "Speed of light in vacuum (m/s).");
  constant("me", Units::me, "Electron mass (kg).");
  constant("NA", Units::Na, "Avogadro constant (1/mol).");
  constant("Rgas", Units::R, "Molar gas constant (J/(mol K)).");
  constant("Td", Units::Td, "One townsend (V m^2).");
  constant("atm", Units::atm2pascal, "One standard atmosphere (Pa).");
}

OperatorTable::~OperatorTable() noexcept
{}

void
OperatorTable::addParameter(const std::string& a_name, const Real a_value, const std::string& a_description)
{
  this->add(Operator{a_name, Kind::Parameter, {}, Shape::Scalar, a_description, a_value, nullptr, nullptr});
}

const OperatorTable::Operator*
OperatorTable::find(const std::string& a_name) const noexcept
{
  for (const auto& op : m_operators) {
    if (op.name == a_name) {
      return &op;
    }
  }

  return nullptr;
}

const std::vector<OperatorTable::Operator>&
OperatorTable::operators() const noexcept
{
  return m_operators;
}

bool
OperatorTable::isValidName(const std::string& a_name) noexcept
{
  if (a_name.empty() || std::isdigit(static_cast<unsigned char>(a_name[0]))) {
    return false;
  }

  for (const char c : a_name) {
    if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_')) {
      return false;
    }
  }

  return true;
}

void
OperatorTable::add(const Operator& a_operator)
{
  if (!isValidName(a_operator.name)) {
    MayDay::Error(("OperatorTable - '" + a_operator.name +
                   "' is not a valid name: use letters, digits and _, not starting with a digit")
                    .c_str());
  }

  if (this->find(a_operator.name) != nullptr) {
    MayDay::Error(("OperatorTable - the name '" + a_operator.name + "' is already taken").c_str());
  }

  m_operators.emplace_back(a_operator);
}

#include <CD_NamespaceFooter.H>
