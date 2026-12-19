/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DischargeInception.cpp
 * @brief  Implementation of CD_DischargeInception.H
 * @author Robert Marskar
 */

// Std includes
#include <vector>
#include <string>
#include <algorithm>
#include <array>
#include <memory>

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_DischargeInception.H>
#include <CD_DischargeInceptionStepper.H>
#include <CD_DischargeInceptionTagger.H>
#include <CD_FunctionSetting.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::DischargeInception;

/**
 * @brief Shape of a function setting.
 */
using Shape = OperatorTable::Shape;

/**
 * @brief Read a scalar function setting of stepper.physics.
 * @param[in] a_context   Build context.
 * @param[in] a_name      Name of the setting in stepper.physics.
 * @param[in] a_variables Variables the setting is a function of.
 * @return The setting.
 */
static std::shared_ptr<const FunctionSetting>
scalarSetting(const BuildContext&                           a_context,
              const std::string&                            a_name,
              const std::vector<FunctionSetting::Variable>& a_variables)
{
  const std::string path = "stepper.physics." + a_name;

  auto setting = std::make_shared<const FunctionSetting>(a_context.value(path),
                                                         path,
                                                         a_context.operators(),
                                                         a_variables);

  if (setting->shape() != Shape::Scalar) {
    MayDay::Error(("DischargeInception - " + path + " must be a scalar").c_str());
  }

  return setting;
}

void
Physics::DischargeInception::registerClasses()
{
  using Stepper = DischargeInceptionStepper<DischargeInceptionParticle>;

  TimeStepper::registry().add(
    "DischargeInceptionStepper",
    &Stepper::options(),
    [](BuildContext& a_context) -> TimeStepper* {
      auto* stepper = new Stepper(a_context.type("stepper.field"), a_context.type("stepper.cdr"));

      if (a_context.has("voltage")) {
        stepper->setVoltageCurve(a_context.voltage());
      }

      const auto functionOfFieldAndPosition = [&a_context](const std::string& a_name) {
        const auto setting = scalarSetting(a_context, a_name, {{"E", Shape::Scalar}, {"pos", Shape::Vector}});

        return [setting](const Real& a_E, const RealVect& a_position) -> Real {
          const std::array<Real, 4> inputs = {a_E,
                                              a_position[0],
                                              a_position[1],
                                              (SpaceDim == 3) ? a_position[SpaceDim - 1] : 0.0};

          return (*setting)(inputs.data());
        };
      };

      const auto functionOfField = [&a_context](const std::string& a_name) {
        const auto setting = scalarSetting(a_context, a_name, {{"E", Shape::Scalar}});

        return [setting](const Real a_E) -> Real {
          return (*setting)(&a_E);
        };
      };

      const auto functionOfPosition = [&a_context](const std::string& a_name) {
        const auto setting = scalarSetting(a_context, a_name, {{"pos", Shape::Vector}});

        return [setting](const RealVect a_position) -> Real {
          const std::array<Real, 3> inputs = {a_position[0],
                                              a_position[1],
                                              (SpaceDim == 3) ? a_position[SpaceDim - 1] : 0.0};

          return (*setting)(inputs.data());
        };
      };

      // The physics block holds only the functions below; a misspelled one would otherwise be left at its default.
      const std::vector<std::string> functions = {"alpha",
                                                  "eta",
                                                  "background_rate",
                                                  "detachment_rate",
                                                  "field_emission",
                                                  "secondary_emission",
                                                  "ion_mobility",
                                                  "ion_diffusion",
                                                  "ion_density",
                                                  "rho",
                                                  "sigma"};

      if (a_context.has("stepper.physics")) {
        const Case::Json& physics = a_context.value("stepper.physics");

        if (!(physics.is_object())) {
          MayDay::Error("DischargeInception - stepper.physics: expected an object of functions");
        }

        for (const auto& [key, value] : physics.items()) {
          if (std::find(functions.begin(), functions.end(), key) == functions.end()) {
            std::string known;

            for (const auto& function : functions) {
              known += (known.empty() ? "" : ", ") + function;
            }

            MayDay::Error(("DischargeInception - stepper.physics." + key +
                           ": not a function of the model; the functions are " + known)
                            .c_str());
          }
        }
      }

      const auto has = [&a_context](const std::string& a_name) -> bool {
        return a_context.has("stepper.physics." + a_name);
      };

      if (has("alpha")) {
        stepper->setAlpha(functionOfFieldAndPosition("alpha"));
      }
      if (has("eta")) {
        stepper->setEta(functionOfFieldAndPosition("eta"));
      }
      if (has("background_rate")) {
        stepper->setBackgroundRate(functionOfFieldAndPosition("background_rate"));
      }
      if (has("detachment_rate")) {
        stepper->setDetachmentRate(functionOfFieldAndPosition("detachment_rate"));
      }
      if (has("field_emission")) {
        stepper->setFieldEmission(functionOfFieldAndPosition("field_emission"));
      }
      if (has("secondary_emission")) {
        stepper->setSecondaryEmission(functionOfFieldAndPosition("secondary_emission"));
      }
      if (has("ion_mobility")) {
        stepper->setIonMobility(functionOfField("ion_mobility"));
      }
      if (has("ion_diffusion")) {
        stepper->setIonDiffusion(functionOfField("ion_diffusion"));
      }
      if (has("ion_density")) {
        stepper->setIonDensity(functionOfPosition("ion_density"));
      }
      if (has("rho")) {
        stepper->setRho(functionOfPosition("rho"));
      }
      if (has("sigma")) {
        stepper->setSigma(functionOfPosition("sigma"));
      }

      return stepper;
    });

  CellTagger::registry().add(
    "DischargeInceptionTagger",
    &DischargeInceptionTagger::options(),
    [](BuildContext& a_context) -> CellTagger* {
      const auto* stepper = dynamic_cast<const Stepper*>(&(*a_context.stepper()));

      if (stepper == nullptr) {
        MayDay::Error("DischargeInceptionTagger - the time stepper must be DischargeInceptionStepper");
      }

      const auto alpha = stepper->getAlpha();
      const auto eta   = stepper->getEta();

      const auto alphaEff = [alpha, eta](const Real E, const RealVect x) -> Real {
        return alpha(E, x) - eta(E, x);
      };

      return new DischargeInceptionTagger(a_context.amr(), stepper->getElectricField(), alphaEff);
    });
}

#include <CD_NamespaceFooter.H>
