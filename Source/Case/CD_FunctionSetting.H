/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FunctionSetting.H
 * @brief  Declaration of a setting whose value is a function.
 * @author Robert Marskar
 */

#ifndef CD_FUNCTIONSETTING_H
#define CD_FUNCTIONSETTING_H

// Std includes
#include <array>
#include <memory>
#include <string>
#include <vector>

// Chombo includes
#include <SPMD.H>

// Our includes
#include <CD_Case.H>
#include <CD_Expression.H>
#include <CD_LookupTable1D.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief A setting whose value is a function of variables that the caller binds, such as the voltage as a function of
 * t.
 * @details The setting is an object, and its kind selects the function:
 *
 *     {"kind": "constant", "value": 0.01}
 *     {"kind": "constant", "value": [1.0, 0.0, 0.0]}
 *     {"kind": "expression", "expr": "U0 * (1 - exp(-t / tau))"}
 *     {"kind": "table", "file": "data.dat", "of": "t", "columns": [0, 1], "scale": [1, 1], "header": "...",
 *      "range": [0, 1E-6], "spacing": "uniform", "points": 1000}
 *
 * An expression may use the caller's variables, the case's parameters and the constants of expressions. A table is
 * read from two columns of a file, starting after a line equal to header if one is given. Each column is multiplied by
 * its scale, the rows outside range in the first column are dropped, and the table is resampled at points points with
 * uniform or exponential spacing. The numbers of scale and range may be expressions of the constants and parameters,
 * such as "N * 1E-21". It is interpolated linearly at the value of the expression of, which may be left out
 * if the caller binds a single scalar variable. Values outside the table take the value at its nearest end.
 *
 * The value is a scalar or a vector of three components: a constant is a vector if its value is a list of three
 * numbers, and an expression has the shape of its result. A table is a scalar.
 */
class FunctionSetting
{
public:
  /**
   * @brief The JSON type of a case.
   */
  using Json = Case::Json;

  /**
   * @brief A variable bound by the caller.
   */
  using Variable = Expression::Variable;

  /**
   * @brief Disallowed constructor.
   */
  FunctionSetting() = delete;

  /**
   * @brief Read a setting. Stops the run with the errors if the setting is not valid.
   * @param[in] a_setting   The setting.
   * @param[in] a_path      Path of the setting in the case, for the messages.
   * @param[in] a_table     Functions, constants and parameters.
   * @param[in] a_variables Variables the caller binds, in the order their values are passed.
   */
  FunctionSetting(const Json&                  a_setting,
                  const std::string&           a_path,
                  const OperatorTable&         a_table,
                  const std::vector<Variable>& a_variables);

  /**
   * @brief Destructor.
   */
  virtual ~FunctionSetting() noexcept;

  /**
   * @brief Check a setting without reading its files.
   * @param[in] a_setting   The setting.
   * @param[in] a_path      Path of the setting in the case, for the messages.
   * @param[in] a_table     Functions, constants and parameters.
   * @param[in] a_variables Variables the caller binds.
   * @return One message per error. Empty if the setting is valid.
   */
  static std::vector<std::string>
  check(const Json&                  a_setting,
        const std::string&           a_path,
        const OperatorTable&         a_table,
        const std::vector<Variable>& a_variables);

  /**
   * @brief The JSON schema of a function setting.
   * @param[in] a_description Description of the setting.
   * @return The schema.
   */
  static Json
  schema(const std::string& a_description);

  /**
   * @brief Get the shape of the value.
   * @return The shape.
   */
  Expression::Shape
  shape() const noexcept;

  /**
   * @brief Evaluate a scalar function at one point.
   * @details Aborts if the value is a vector.
   * @param[in] a_inputs Values of the variables, as Expression::evaluate takes them.
   * @return The value.
   */
  Real
  operator()(const Real* a_inputs) const;

  /**
   * @brief Evaluate a function at one point.
   * @param[in]  a_inputs  Values of the variables, as Expression::evaluate takes them.
   * @param[out] a_outputs The value: one component for a scalar and three for a vector.
   */
  void
  operator()(const Real* a_inputs, Real* a_outputs) const;

protected:
  /**
   * @brief Kind of function.
   */
  std::string m_kind;

  /**
   * @brief Shape of the value.
   */
  Expression::Shape m_shape;

  /**
   * @brief Value of a constant: one component for a scalar and three for a vector.
   */
  std::array<Real, 3> m_value;

  /**
   * @brief The expression of an expression, or the abscissa of a table.
   */
  std::shared_ptr<const Expression> m_expression;

  /**
   * @brief The resampled table of a table.
   */
  LookupTable1D<Real, 1> m_table;
};

#include <CD_NamespaceFooter.H>

#endif
