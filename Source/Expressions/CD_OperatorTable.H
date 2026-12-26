/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_OperatorTable.H
 * @brief  Declaration of the operators, functions and constants of expressions.
 * @author Robert Marskar
 */

#ifndef CD_OPERATORTABLE_H
#define CD_OPERATORTABLE_H

// Std includes
#include <string>
#include <vector>

// Chombo includes
#include <REAL.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief The functions and constants that expressions may use, each declared once with its signature and description.
 * @details The table holds the built-in functions and physical constants, and the parameters of a case, which are
 * added to it. Function names, constant names and parameter names share one namespace: adding a parameter whose name
 * is taken stops the run. The reference documentation of expressions is generated from the table.
 *
 * A function whose arguments are all scalars may also be applied to vectors: it is then applied to each component,
 * and scalar arguments are used for every component.
 */
class OperatorTable
{
public:
  /**
   * @brief The shape of a value: a scalar, or a vector of three components.
   */
  enum class Shape
  {
    Scalar,
    Vector
  };

  /**
   * @brief What an entry of the table is.
   */
  enum class Kind
  {
    Function,
    Constant,
    Parameter
  };

  /**
   * @brief One function, constant or parameter.
   */
  struct Operator
  {
    /**
     * @brief Name, as written in expressions.
     */
    std::string name;

    /**
     * @brief Kind of entry.
     */
    Kind kind;

    /**
     * @brief Shapes of the arguments of a function. Empty for constants and parameters.
     */
    std::vector<Shape> arguments;

    /**
     * @brief Shape of the result.
     */
    Shape result;

    /**
     * @brief Description, for the reference documentation.
     */
    std::string description;

    /**
     * @brief Value of a constant or parameter.
     */
    Real value;

    /**
     * @brief Implementation of a function of one scalar, or nullptr.
     */
    Real (*unary)(Real);

    /**
     * @brief Implementation of a function of two scalars, or nullptr.
     */
    Real (*binary)(Real, Real);
  };

  /**
   * @brief Create a table with the built-in functions and constants.
   */
  OperatorTable();

  /**
   * @brief Destructor.
   */
  virtual ~OperatorTable() noexcept;

  /**
   * @brief Add a parameter of a case.
   * @param[in] a_name        Name.
   * @param[in] a_value       Value.
   * @param[in] a_description Description.
   */
  void
  addParameter(const std::string& a_name, const Real a_value, const std::string& a_description);

  /**
   * @brief Find an entry by name.
   * @param[in] a_name Name.
   * @return The entry, or nullptr if there is none.
   */
  const Operator*
  find(const std::string& a_name) const noexcept;

  /**
   * @brief Get every entry, in the order they were declared.
   * @return The entries.
   */
  const std::vector<Operator>&
  operators() const noexcept;

  /**
   * @brief Check whether a name is valid: letters, digits and underscores, not starting with a digit.
   * @param[in] a_name Name.
   * @return True if the name is valid.
   */
  static bool
  isValidName(const std::string& a_name) noexcept;

protected:
  /**
   * @brief The entries.
   */
  std::vector<Operator> m_operators;

  /**
   * @brief Add an entry, checking that its name is valid and free.
   * @param[in] a_operator Entry.
   */
  void
  add(const Operator& a_operator);
};

#include <CD_NamespaceFooter.H>

#endif
