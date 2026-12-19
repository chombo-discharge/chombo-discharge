/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODE.cpp
 * @brief  Implementation of CD_MeshODE.H
 * @author Robert Marskar
 */

// Std includes
#include <array>
#include <memory>
#include <vector>

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_MeshODE.H>
#include <CD_MeshODEStepper.H>
#include <CD_FunctionSetting.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::MeshODE;

/**
 * @brief Read a list of function settings, one per component.
 * @param[in] a_context   Build context.
 * @param[in] a_path      Dotted path of the list.
 * @param[in] a_size      Number of components.
 * @param[in] a_variables Variables the settings bind.
 * @return The settings.
 */
static std::vector<std::shared_ptr<const FunctionSetting>>
readSettings(const BuildContext&                           a_context,
             const std::string&                            a_path,
             const int                                     a_size,
             const std::vector<FunctionSetting::Variable>& a_variables)
{
  const Case::Json& list = a_context.value(a_path);

  if (!(list.is_array()) || static_cast<int>(list.size()) != a_size) {
    MayDay::Error(("MeshODE - " + a_path + " must be a list with one setting per component").c_str());
  }

  std::vector<std::shared_ptr<const FunctionSetting>> settings;

  for (int i = 0; i < a_size; i++) {
    const std::string path = a_path + "." + std::to_string(i);

    settings.emplace_back(std::make_shared<const FunctionSetting>(list[i], path, a_context.operators(), a_variables));

    if (settings.back()->shape() != OperatorTable::Shape::Scalar) {
      MayDay::Error(("MeshODE - " + path + " must be a scalar").c_str());
    }
  }

  return settings;
}

void
Physics::MeshODE::registerClasses()
{
  TimeStepper::registry().add(
    "MeshODEStepper",
    &MeshODEStepper::options(),
    [](BuildContext& a_context) -> TimeStepper* {
      auto* stepper = new MeshODEStepper();

      const int n = stepper->getNumberOfComponents();

      if (a_context.has("stepper.initial_data")) {
        const auto settings = readSettings(a_context,
                                           "stepper.initial_data",
                                           n,
                                           {{"pos", OperatorTable::Shape::Vector}});

        stepper->setInitialData([settings](const RealVect& a_position, Real* a_y) -> void {
          const std::array<Real, 3> pos = {a_position[0],
                                           a_position[1],
                                           (SpaceDim == 3) ? a_position[SpaceDim - 1] : 0.0};

          for (size_t i = 0; i < settings.size(); i++) {
            a_y[i] = (*settings[i])(pos.data());
          }
        });
      }

      if (a_context.has("stepper.rhs")) {
        std::vector<FunctionSetting::Variable> variables = {{"t", OperatorTable::Shape::Scalar}};

        for (int i = 0; i < n; i++) {
          variables.emplace_back("y" + std::to_string(i), OperatorTable::Shape::Scalar);
        }

        const auto settings = readSettings(a_context, "stepper.rhs", n, variables);

        stepper->setRightHandSide([settings](const Real* a_y, const Real a_time, Real* a_f) -> void {
          thread_local std::vector<Real> inputs;

          inputs.resize(settings.size() + 1);

          inputs[0] = a_time;

          for (size_t i = 0; i < settings.size(); i++) {
            inputs[i + 1] = a_y[i];
          }

          for (size_t i = 0; i < settings.size(); i++) {
            a_f[i] = (*settings[i])(inputs.data());
          }
        });
      }

      return stepper;
    });
}

#include <CD_NamespaceFooter.H>
