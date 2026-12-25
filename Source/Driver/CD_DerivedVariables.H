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
 * and the constants and parameters of the case. Six operators take the name of a published or derived variable, or of a
 * component of a vector variable (stepper.field.E.y), rather than an expression: grad of a scalar and div of a vector,
 * computed with AmrMesh's cell-centered gradient; max_all and min_all, the largest and smallest value of a scalar, or
 * of each component of a vector, over the valid cells of every level; and argmax and argmin, the cell center where a
 * scalar is largest or smallest.
 *
 * A value is an expression evaluated once per pass rather than in every cell. It may use the reductions (max_all,
 * min_all, argmax, argmin), the time t, and the constants and parameters of the case.
 *
 * A pass evaluates every derived variable on the valid cells of each level, a box at a time, sets covered cells to 0,
 * and averages the results from finer to coarser levels. The variables an expression reads are filled once per pass
 * and kept until clear(); nothing is kept from one pass to the next. Derived variables are evaluated on the gas phase
 * of one realm, at cell centers, from the values the variables plot.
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
   * @brief Add a value: an expression evaluated once per pass, after the derived variables and hidden expressions.
   * @details The expression may use the reductions of any published, derived or hidden variable, the time t, and the
   * constants and parameters, and is checked by check(). Its value is available through value() between evaluate() and
   * clear().
   * @param[in] a_name Name of the value: its path in the case, which messages about it use.
   * @param[in] a_text The expression.
   */
  void
  addValue(const std::string& a_name, const std::string& a_text);

  /**
   * @brief Whether a derived variable or hidden expression is a scalar, as found by check().
   * @param[in] a_name Name of the variable.
   * @return True if check() found the variable to be a scalar.
   */
  bool
  isScalar(const std::string& a_name) const;

  /**
   * @brief Whether a derived variable, hidden expression or value is a vector, as found by check().
   * @param[in] a_name Name of the variable.
   * @return True if check() found the variable to be a vector.
   */
  bool
  isVector(const std::string& a_name) const;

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
   * @brief A value or reduction of the last evaluate(), or nullptr if the pass holds none.
   * @param[in] a_name Name of the value, or the name a reduction stands for (max_all.stepper.field.E).
   * @return One number for a scalar, and three for a vector, the third 0 in 2D.
   */
  const std::vector<Real>*
  value(const std::string& a_name) const noexcept;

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
   * @brief Whether each expression is plotted. Hidden expressions and values are not.
   */
  std::vector<bool> m_plotted;

  /**
   * @brief Whether each expression is a value, evaluated once per pass.
   */
  std::vector<bool> m_value;

  /**
   * @brief Shape of each derived variable, set by check().
   */
  mutable std::vector<Shape> m_shapes;

  /**
   * @brief The data of the current pass: inputs, components, stencils and derived variables, by name.
   */
  std::vector<std::pair<std::string, EBAMRCellData>> m_data;

  /**
   * @brief The numbers of the current pass: reductions, by the names they stand for, and values.
   */
  std::vector<std::pair<std::string, std::vector<Real>>> m_values;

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
   * @details Each call becomes the name of a variable that holds its result: the operator and the operand joined by a
   * dot, which differs between operands, so that equal calls share one result. Stops the run if such an operator is
   * called with anything but a name.
   * @param[in]  a_path  Path of the expression, for the messages.
   * @param[in]  a_text  The expression.
   * @param[out] a_calls The calls, each once: the name standing for it, the operator and its operand.
   * @return The expression with the calls replaced.
   */
  static std::string
  substitute(const std::string&                                                        a_path,
             const std::string&                                                        a_text,
             std::vector<std::pair<std::string, std::pair<std::string, std::string>>>& a_calls);

  /**
   * @brief Shape of the result of an operator that takes a variable name, or an error if the operand does not suit it.
   * @param[in] a_path      Path of the expression, for the messages.
   * @param[in] a_op        The operator.
   * @param[in] a_operand   The operand: a variable, or a component of a vector variable.
   * @param[in] a_variables The variables the operand may name.
   * @return The shape of the result.
   */
  static Shape
  callShape(const std::string&                       a_path,
            const std::string&                       a_op,
            const std::string&                       a_operand,
            const std::vector<Expression::Variable>& a_variables);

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
   * @brief The data of the operand of an operator in the current pass: a variable, or a component of a vector variable,
   * which is copied out of the vector once per pass. The z component of a 2D vector is 0.
   * @param[in] a_variables The published variables.
   * @param[in] a_name      The operand.
   * @param[in] a_amr       The AMR mesh.
   * @param[in] a_realm     Realm.
   * @return The data.
   */
  EBAMRCellData&
  operand(const VariableTable&          a_variables,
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
   * @brief A reduction over the valid cells that are not covered, on every level.
   * @details max_all and min_all give the largest and smallest value of each component. argmax and argmin give the cell
   * center of the largest and smallest value of a scalar: of the first such cell, in the order of the levels from the
   * coarsest and of the boxes, on the lowest rank that has it.
   * @param[in] a_op      max_all, min_all, argmax or argmin.
   * @param[in] a_operand The data of the operand.
   * @param[in] a_amr     The AMR mesh.
   * @param[in] a_realm   Realm.
   * @return One number for the reduction of a scalar, and three for a vector or a position, the third 0 in 2D.
   */
  static std::vector<Real>
  reduce(const std::string&            a_op,
         const EBAMRCellData&          a_operand,
         const RefCountedPtr<AmrMesh>& a_amr,
         const std::string&            a_realm);
};

#include <CD_NamespaceFooter.H>

#endif
