/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_BuildContext.cpp
 * @brief  Implementation of CD_BuildContext.H
 * @author Robert Marskar
 */

// Std includes
#include <array>

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_BuildContext.H>
#include <CD_Expression.H>
#include <CD_FunctionSetting.H>
#include <CD_TimeStepper.H>
#include <CD_NamespaceHeader.H>

BuildContext::BuildContext(const Case::Json&                           a_case,
                           const RefCountedPtr<AmrMesh>&               a_amr,
                           const RefCountedPtr<ComputationalGeometry>& a_geometry)
  : m_case(a_case), m_amr(a_amr), m_geometry(a_geometry)
{
  CH_TIME("BuildContext::BuildContext");

  m_operators = BuildContext::makeOperators(m_case);
}

OperatorTable
BuildContext::makeOperators(const Case::Json& a_case)
{
  CH_TIME("BuildContext::makeOperators");

  OperatorTable operators;

  if (a_case.contains("parameters")) {
    // A parameter is a number, or an expression of the constants and the parameters before it.
    for (const auto& [name, value] : a_case["parameters"].items()) {
      Real number = 0.0;

      if (value.is_number()) {
        number = value.get<Real>();
      }
      else if (value.is_string()) {
        const std::string text  = value.get<std::string>();
        const std::string error = Expression::validate(text, operators, {});

        if (!(error.empty())) {
          MayDay::Error(("BuildContext - parameters." + name + ": " + error).c_str());
        }

        const Expression expression(text, operators, {});

        if (expression.shape() != Expression::Shape::Scalar) {
          MayDay::Error(("BuildContext - parameters." + name + " must be a scalar").c_str());
        }

        number = expression.evaluate(nullptr);
      }
      else {
        MayDay::Error(("BuildContext - parameters." + name + " must be a number or an expression").c_str());
      }

      operators.addParameter(name, number, "Parameter of the case.");
    }
  }

  return operators;
}

const Case::Json&
BuildContext::json() const noexcept
{
  return m_case;
}

bool
BuildContext::has(const std::string& a_path) const noexcept
{
  const Case::Json* value = &m_case;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());
    const std::string key = a_path.substr(begin, end - begin);

    if (!(value->is_object()) || !(value->contains(key))) {
      return false;
    }

    value = &((*value)[key]);
    begin = end + 1;
  }

  return true;
}

const Case::Json&
BuildContext::value(const std::string& a_path) const
{
  CH_TIME("BuildContext::value");

  if (!(this->has(a_path))) {
    MayDay::Error(("BuildContext - the case has no value " + a_path).c_str());
  }

  const Case::Json* value = &m_case;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());

    value = &((*value)[a_path.substr(begin, end - begin)]);
    begin = end + 1;
  }

  return *value;
}

bool
BuildContext::hasBlock(const std::string& a_path) const noexcept
{
  return this->has(a_path) && this->value(a_path).is_object();
}

const Case::Json&
BuildContext::block(const std::string& a_path) const
{
  CH_TIME("BuildContext::block");

  if (!(this->hasBlock(a_path))) {
    MayDay::Error(("BuildContext - the case has no block " + a_path).c_str());
  }

  return this->value(a_path);
}

std::string
BuildContext::type(const std::string& a_path) const
{
  CH_TIME("BuildContext::type");

  const Case::Json& block = this->block(a_path);

  if (!(block.contains("type")) || !(block["type"].is_string())) {
    MayDay::Error(("BuildContext - " + a_path + ".type must name a class").c_str());
  }

  return block["type"].get<std::string>();
}

std::function<Real(const Real a_time)>
BuildContext::voltage() const
{
  CH_TIME("BuildContext::voltage");

  return BuildContext::caseVoltage(m_case, m_operators);
}

std::function<Real(const Real a_time)>
BuildContext::caseVoltage(const Case::Json& a_case, const OperatorTable& a_operators)
{
  CH_TIME("BuildContext::caseVoltage");

  if (!(a_case.contains("voltage"))) {
    MayDay::Error("BuildContext - the case must set the voltage");
  }

  if (Case::hasActive()) {
    Case::active().markRead("voltage");
  }

  const std::vector<FunctionSetting::Variable> time = {{"t", OperatorTable::Shape::Scalar}};

  const auto setting = std::make_shared<FunctionSetting>(a_case["voltage"], "voltage", a_operators, time);

  if (setting->shape() != OperatorTable::Shape::Scalar) {
    MayDay::Error("BuildContext - voltage: expected a scalar");
  }

  return [setting](const Real a_time) -> Real {
    return (*setting)(&a_time);
  };
}

/**
 * @brief Read a function setting of the position.
 * @param[in] a_context Build context.
 * @param[in] a_path    Dotted path of the setting.
 * @param[in] a_shape   Shape of the value.
 * @return The setting.
 */
static std::shared_ptr<const FunctionSetting>
positionSetting(const BuildContext& a_context, const std::string& a_path, const OperatorTable::Shape a_shape)
{
  const std::vector<FunctionSetting::Variable> position = {{"pos", OperatorTable::Shape::Vector}};

  auto setting = std::make_shared<const FunctionSetting>(a_context.block(a_path),
                                                         a_path,
                                                         a_context.operators(),
                                                         position);

  if (setting->shape() != a_shape) {
    const std::string expected = (a_shape == OperatorTable::Shape::Scalar) ? "a scalar" : "a vector";

    MayDay::Error(("BuildContext - " + a_path + " must be " + expected).c_str());
  }

  return setting;
}

/**
 * @brief The inputs of a function setting of the position.
 * @param[in] a_position Position.
 * @return The three components of the position; the third is 0 in 2D.
 */
static std::array<Real, 3>
positionInputs(const RealVect& a_position)
{
  return {a_position[0], a_position[1], (SpaceDim == 3) ? a_position[SpaceDim - 1] : 0.0};
}

std::function<Real(const RealVect& a_position)>
BuildContext::scalarFunctionOfPosition(const std::string& a_path) const
{
  CH_TIME("BuildContext::scalarFunctionOfPosition");

  const auto setting = positionSetting(*this, a_path, OperatorTable::Shape::Scalar);

  return [setting](const RealVect& a_position) -> Real {
    return (*setting)(positionInputs(a_position).data());
  };
}

std::function<RealVect(const RealVect& a_position)>
BuildContext::vectorFunctionOfPosition(const std::string& a_path) const
{
  CH_TIME("BuildContext::vectorFunctionOfPosition");

  const auto setting = positionSetting(*this, a_path, OperatorTable::Shape::Vector);

  return [setting](const RealVect& a_position) -> RealVect {
    std::array<Real, 3> value;

    (*setting)(positionInputs(a_position).data(), value.data());

    return RealVect(D_DECL(value[0], value[1], value[2]));
  };
}

const RefCountedPtr<AmrMesh>&
BuildContext::amr() const noexcept
{
  return m_amr;
}

const RefCountedPtr<ComputationalGeometry>&
BuildContext::geometry() const noexcept
{
  return m_geometry;
}

const OperatorTable&
BuildContext::operators() const noexcept
{
  return m_operators;
}

void
BuildContext::setStepper(const RefCountedPtr<TimeStepper>& a_stepper) noexcept
{
  m_stepper = a_stepper;
}

const RefCountedPtr<TimeStepper>&
BuildContext::stepper() const
{
  if (m_stepper.isNull()) {
    MayDay::Error("BuildContext - the time stepper is not built yet");
  }

  return m_stepper;
}

#include <CD_NamespaceFooter.H>
