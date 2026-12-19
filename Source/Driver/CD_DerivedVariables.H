/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DerivedVariables.H
 * @brief  Variables of a case defined by expressions of the published variables
 * @author Robert Marskar
 */

#ifndef CD_DERIVEDVARIABLES_H
#define CD_DERIVEDVARIABLES_H

// Std includes
#include <functional>
#include <string>
#include <utility>
#include <vector>

// Chombo includes
#include <RefCountedPtr.H>

// Our includes
#include <CD_AmrMesh.H>
#include <CD_Case.H>
#include <CD_EBAMRData.H>
#include <CD_Expression.H>
#include <CD_OperatorTable.H>
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief The derived variables of a case: named expressions of the published variables, evaluated on the mesh.
 * @details The derived block of a case maps each name to an expression. An expression may use the variables that the
 * classes publish, by their full names (stepper.field.E), the derived variables before it, the mesh variables (pos, x,
 * y, z, t, dx, dx_max, dx_min, level, and n, the unit normal of the cut cells out of the gas and zero in other cells),
 * and the constants and parameters of the case. Four operators take the name of a published or derived variable rather
 * than an expression: grad of a scalar and div of a vector, computed with AmrMesh's cell-centred gradient, and max_all
 * and min_all of a scalar, over the valid cells of every level.
 *
 * A pass evaluates every derived variable on the valid cells of each level, a box at a time, sets covered cells to 0,
 * and averages the results from finer to coarser levels. The variables an expression reads are filled once per pass
 * and kept until clear(); nothing is kept from one pass to the next. Derived variables are evaluated on the gas phase
 * of one realm, at cell centres, from the values the variables plot.
 */
class DerivedVariables
{
public:
  /**
   * @brief Disallowed constructor.
   */
  DerivedVariables() = delete;

  /**
   * @brief Read the derived block of a case.
   * @details Stops the run if a name is not valid or is taken by a mesh variable, a constant, a parameter or an
   * operator, or if an expression is not a string.
   * @param[in] a_block     The derived block of the case: names and expressions, in order.
   * @param[in] a_operators Constants, parameters and functions the expressions may use.
   */
  DerivedVariables(const Case::Json& a_block, const OperatorTable& a_operators);

  /**
   * @brief Destructor.
   */
  virtual ~DerivedVariables() noexcept;

  /**
   * @brief Check every expression against the variables that are published.
   * @details Stops the run if an expression uses a name that is not defined, uses a stencil or reduction on anything
   * but the name of a variable of the right shape, or has the wrong shape somewhere. A derived name that is also the
   * name of a published variable is an error.
   * @param[in] a_variables The published variables, by full name.
   */
  void
  check(const VariableTable& a_variables) const;

  /**
   * @brief Add an expression that is evaluated with the derived variables but not plotted.
   * @details The expression may use what a derived variable may use, and is checked by check(). Its value is available
   * through data() between evaluate() and clear().
   * @param[in] a_name Name of the expression: its path in the case, which messages about it use.
   * @param[in] a_text The expression.
   */
  void
  addHidden(const std::string& a_name, const std::string& a_text);

  /**
   * @brief Whether a derived variable or hidden expression is a scalar, as found by check().
   * @param[in] a_name Name of the variable.
   * @return True if check() found the variable to be a scalar.
   */
  bool
  isScalar(const std::string& a_name) const;

  /**
   * @brief Whether the case defines derived variables.
   * @return True if the derived block holds a variable.
   */
  bool
  empty() const noexcept;

  /**
   * @brief Number of plot components of the derived variables: one per scalar and SpaceDim per vector.
   * @return The number of components.
   */
  int
  numberOfPlotComponents() const noexcept;

  /**
   * @brief Plot names of the derived variables: the name of a scalar, and the name followed by .x, .y and .z for a
   * vector.
   * @return The names.
   */
  Vector<std::string>
  plotNames() const noexcept;

  /**
   * @brief Evaluate every derived variable on every level.
   * @param[in] a_variables The published variables, by full name. Their plot functions fill the inputs.
   * @param[in] a_amr       The AMR mesh.
   * @param[in] a_realm     Realm the variables are evaluated on.
   * @param[in] a_time      Simulation time, the mesh variable t.
   */
  void
  evaluate(const VariableTable&          a_variables,
           const RefCountedPtr<AmrMesh>& a_amr,
           const std::string&            a_realm,
           const Real                    a_time);

  /**
   * @brief Write the derived variables of one level, as evaluated by the last evaluate().
   * @param[in,out] a_output Plot data on the realm the variables were evaluated on.
   * @param[in,out] a_comp   First component to write. On output, the component after the last one written.
   * @param[in]     a_level  Level.
   */
  void
  writePlotData(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const;

  /**
   * @brief The value of a derived variable or of an input of the last evaluate(), or nullptr if the pass holds none.
   * @param[in] a_name Name of the variable.
   * @return The data, with one component per scalar and SpaceDim per vector.
   */
  const EBAMRCellData*
  data(const std::string& a_name) const noexcept;

  /**
   * @brief Release the data of the last evaluate().
   */
  void
  clear() noexcept;

protected:
  /**
   * @brief Shape of a variable.
   */
  using Shape = Expression::Shape;

  /**
   * @brief Names of the operators that take the name of a variable.
   */
  static const std::vector<std::string> s_nameOperators;

  /**
   * @brief Names of the mesh variables.
   */
  static const std::vector<std::string> s_meshVariables;

  /**
   * @brief Constants, parameters and functions the expressions may use.
   */
  OperatorTable m_operators;

  /**
   * @brief The derived variables, by name, with their expressions, in the order of the case.
   */
  std::vector<std::pair<std::string, std::string>> m_expressions;

  /**
   * @brief Whether each expression is plotted. Hidden expressions are not.
   */
  std::vector<bool> m_plotted;

  /**
   * @brief Shape of each derived variable, set by check().
   */
  mutable std::vector<Shape> m_shapes;

  /**
   * @brief The data of the current pass: inputs, stencils and derived variables, by name.
   */
  std::vector<std::pair<std::string, EBAMRCellData>> m_data;

  /**
   * @brief The variables an expression may read, with their shapes: published, mesh and earlier derived variables.
   * @param[in] a_variables The published variables.
   * @param[in] a_derived   Number of derived variables before the expression.
   * @return The variables.
   */
  std::vector<Expression::Variable>
  variablesBefore(const VariableTable& a_variables, const int a_derived) const;

  /**
   * @brief Shape of a published variable from its number of plot components, or false if it has no expression shape.
   * @param[in]  a_variable The variable.
   * @param[out] a_shape    Its shape.
   * @return True if the variable is a scalar or a vector.
   */
  static bool
  shapeOf(const VariableTable::Variable& a_variable, Shape& a_shape) noexcept;

  /**
   * @brief Replace the calls of the operators that take a variable name.
   * @details Each stencil call becomes the name of a variable that holds its result, the operator and the operand
   * joined by a dot, and each reduction its value, given by a_reduce. Stops the run if such an operator is called with
   * anything but a name.
   * @param[in]  a_name     Name of the derived variable, for the messages.
   * @param[in]  a_text     The expression.
   * @param[out] a_stencils The stencil calls, each once: the name standing for it, the operator and its operand.
   * @param[in]  a_reduce   The value of a reduction, given the operator and the operand.
   * @return The expression with the calls replaced.
   */
  static std::string
  substitute(const std::string&                                                             a_name,
             const std::string&                                                             a_text,
             std::vector<std::pair<std::string, std::pair<std::string, std::string>>>&      a_stencils,
             const std::function<Real(const std::string& a_op, const std::string& a_name)>& a_reduce);

  /**
   * @brief Find the data of a name in the current pass.
   * @param[in] a_name Name.
   * @return The data, or nullptr.
   */
  EBAMRCellData*
  find(const std::string& a_name) noexcept;

  /**
   * @brief The data of a published or derived variable in the current pass, filled from its plot function if needed.
   * @param[in] a_variables The published variables.
   * @param[in] a_name      Name of the variable.
   * @param[in] a_amr       The AMR mesh.
   * @param[in] a_realm     Realm.
   * @return The data.
   */
  EBAMRCellData&
  fill(const VariableTable&          a_variables,
       const std::string&            a_name,
       const RefCountedPtr<AmrMesh>& a_amr,
       const std::string&            a_realm);

  /**
   * @brief The gradient of a scalar, or the divergence of a vector, in the current pass.
   * @param[in] a_op      grad or div.
   * @param[in] a_operand The data of the operand. Its ghost cells are filled.
   * @param[in] a_amr     The AMR mesh.
   * @param[in] a_realm   Realm.
   * @return The result.
   */
  static EBAMRCellData
  stencil(const std::string&            a_op,
          EBAMRCellData&                a_operand,
          const RefCountedPtr<AmrMesh>& a_amr,
          const std::string&            a_realm);

  /**
   * @brief The largest or smallest value of a scalar over the valid cells that are not covered, on every level.
   * @param[in] a_op      max_all or min_all.
   * @param[in] a_operand The data of the operand.
   * @param[in] a_amr     The AMR mesh.
   * @param[in] a_realm   Realm.
   * @return The value.
   */
  static Real
  reduce(const std::string&            a_op,
         const EBAMRCellData&          a_operand,
         const RefCountedPtr<AmrMesh>& a_amr,
         const std::string&            a_realm);
};

#include <CD_NamespaceFooter.H>

#endif
