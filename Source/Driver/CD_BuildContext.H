/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_BuildContext.H
 * @brief  Declaration of the build context that the factories of time steppers and taggers take.
 * @author Robert Marskar
 */

#ifndef CD_BUILDCONTEXT_H
#define CD_BUILDCONTEXT_H

// Std includes
#include <functional>
#include <memory>
#include <string>

// Chombo includes
#include <RefCountedPtr.H>

// Our includes
#include <CD_Case.H>
#include <CD_AmrMesh.H>
#include <CD_ComputationalGeometry.H>
#include <CD_OperatorTable.H>
#include <CD_NamespaceHeader.H>

class TimeStepper;

/**
 * @brief What the factories of time steppers and taggers build from: the case, the mesh, the geometry and, for
 * taggers, the time stepper.
 * @details The entry point fills the context, builds the time stepper named by stepper.type, stores it in the
 * context, and then builds the tagger named by stepper.tagger.type.
 */
class BuildContext
{
public:
  /**
   * @brief Constructor.
   * @param[in] a_case     The case.
   * @param[in] a_amr      The AMR mesh.
   * @param[in] a_geometry The geometry.
   */
  BuildContext(const Case::Json&                           a_case,
               const RefCountedPtr<AmrMesh>&               a_amr,
               const RefCountedPtr<ComputationalGeometry>& a_geometry);

  /**
   * @brief Get the case.
   * @return The case.
   */
  const Case::Json&
  json() const noexcept;

  /**
   * @brief Get a block of the case.
   * @details Aborts if the case has no block at the path.
   * @param[in] a_path Dotted path of the block, e.g. stepper.field.
   * @return The block.
   */
  const Case::Json&
  block(const std::string& a_path) const;

  /**
   * @brief Check if the case has a value at a path.
   * @param[in] a_path Dotted path of the value, e.g. stepper.rhs.
   * @return True if it does.
   */
  bool
  has(const std::string& a_path) const noexcept;

  /**
   * @brief Get a value of the case.
   * @details Aborts if the case has no value at the path.
   * @param[in] a_path Dotted path of the value, e.g. stepper.rhs.
   * @return The value.
   */
  const Case::Json&
  value(const std::string& a_path) const;

  /**
   * @brief Check if the case has a block.
   * @param[in] a_path Dotted path of the block, e.g. stepper.tagger.
   * @return True if it does.
   */
  bool
  hasBlock(const std::string& a_path) const noexcept;

  /**
   * @brief Get the class of a block, its type key.
   * @details Aborts if the block has no type.
   * @param[in] a_path Dotted path of the block, e.g. stepper.field.
   * @return The class.
   */
  std::string
  type(const std::string& a_path) const;

  /**
   * @brief Get the applied voltage, which the case's voltage setting gives as a function of time.
   * @details Aborts if the case has no voltage.
   * @return The voltage.
   */
  std::function<Real(const Real a_time)>
  voltage() const;

  /**
   * @brief Read the applied voltage of a case, as a function of time.
   * @details Aborts if the case has no voltage.
   * @param[in] a_case      The case.
   * @param[in] a_operators Functions, constants and parameters that the voltage expression can use.
   * @return The voltage.
   */
  static std::function<Real(const Real a_time)>
  caseVoltage(const Case::Json& a_case, const OperatorTable& a_operators);

  /**
   * @brief Get a scalar function of the position from a function setting of the case.
   * @details The setting binds the position as the vector variable pos. Aborts if the case has no setting at the path,
   * or if its value is not a scalar.
   * @param[in] a_path Dotted path of the setting, e.g. stepper.initial_data.
   * @return The function.
   */
  std::function<Real(const RealVect& a_position)>
  scalarFunctionOfPosition(const std::string& a_path) const;

  /**
   * @brief Get a vector function of the position from a function setting of the case.
   * @details The setting binds the position as the vector variable pos. Aborts if the case has no setting at the path,
   * or if its value is not a vector.
   * @param[in] a_path Dotted path of the setting, e.g. stepper.velocity.
   * @return The function.
   */
  std::function<RealVect(const RealVect& a_position)>
  vectorFunctionOfPosition(const std::string& a_path) const;

  /**
   * @brief Get the AMR mesh.
   * @return The AMR mesh.
   */
  const RefCountedPtr<AmrMesh>&
  amr() const noexcept;

  /**
   * @brief Get the geometry.
   * @return The geometry.
   */
  const RefCountedPtr<ComputationalGeometry>&
  geometry() const noexcept;

  /**
   * @brief Get the functions, constants and parameters that expressions in the case can use.
   * @return The table.
   */
  const OperatorTable&
  operators() const noexcept;

  /**
   * @brief The functions and constants of expressions, with the parameters of a case.
   * @details A parameter is a number, or an expression of the constants and the parameters before it. Stops the run if
   * a parameter is neither.
   * @param[in] a_case The case.
   * @return The table.
   */
  static OperatorTable
  makeOperators(const Case::Json& a_case);

  /**
   * @brief Set the time stepper, once it is built.
   * @param[in] a_stepper The time stepper.
   */
  void
  setStepper(const RefCountedPtr<TimeStepper>& a_stepper) noexcept;

  /**
   * @brief Get the time stepper.
   * @details Aborts if the time stepper is not built yet.
   * @return The time stepper.
   */
  const RefCountedPtr<TimeStepper>&
  stepper() const;

protected:
  /**
   * @brief The case.
   */
  Case::Json m_case;

  /**
   * @brief The AMR mesh.
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief The geometry.
   */
  RefCountedPtr<ComputationalGeometry> m_geometry;

  /**
   * @brief Functions, constants and the case's parameters.
   */
  OperatorTable m_operators;

  /**
   * @brief The time stepper, once it is built.
   */
  RefCountedPtr<TimeStepper> m_stepper;
};

#include <CD_NamespaceFooter.H>

#endif
