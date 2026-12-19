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

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_BuildContext.H>
#include <CD_FunctionSetting.H>
#include <CD_TimeStepper.H>
#include <CD_NamespaceHeader.H>

BuildContext::BuildContext(const Case::Json&                           a_case,
                           const RefCountedPtr<AmrMesh>&               a_amr,
                           const RefCountedPtr<ComputationalGeometry>& a_geometry)
  : m_case(a_case), m_amr(a_amr), m_geometry(a_geometry)
{
  CH_TIME("BuildContext::BuildContext");

  if (m_case.contains("parameters")) {
    for (const auto& [name, value] : m_case["parameters"].items()) {
      if (!(value.is_number())) {
        MayDay::Error(("BuildContext - parameters." + name + " must be a number").c_str());
      }

      m_operators.addParameter(name, value.get<Real>(), "Parameter of the case.");
    }
  }
}

const Case::Json&
BuildContext::json() const noexcept
{
  return m_case;
}

bool
BuildContext::hasBlock(const std::string& a_path) const noexcept
{
  const Case::Json* block = &m_case;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());
    const std::string key = a_path.substr(begin, end - begin);

    if (!(block->is_object()) || !(block->contains(key))) {
      return false;
    }

    block = &((*block)[key]);
    begin = end + 1;
  }

  return block->is_object();
}

const Case::Json&
BuildContext::block(const std::string& a_path) const
{
  CH_TIME("BuildContext::block");

  if (!(this->hasBlock(a_path))) {
    MayDay::Error(("BuildContext - the case has no block " + a_path).c_str());
  }

  const Case::Json* block = &m_case;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());

    block = &((*block)[a_path.substr(begin, end - begin)]);
    begin = end + 1;
  }

  return *block;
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

  if (!(m_case.contains("voltage"))) {
    MayDay::Error("BuildContext - the case must set the voltage");
  }

  const std::vector<FunctionSetting::Variable> time = {{"t", OperatorTable::Shape::Scalar}};

  const auto setting = std::make_shared<FunctionSetting>(m_case["voltage"], "voltage", m_operators, time);

  return [setting](const Real a_time) -> Real {
    return (*setting)(&a_time);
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
