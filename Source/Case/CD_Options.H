/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Options.H
 * @brief  Declaration of a class's options table.
 * @author Robert Marskar
 */

#ifndef CD_OPTIONS_H
#define CD_OPTIONS_H

// Std includes
#include <functional>
#include <string>
#include <vector>

// Chombo includes
#include <IntVect.H>
#include <RealVect.H>

// Our includes
#include <CD_Case.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief The options of a class: each option's key, type, description, default, bounds and choices, declared once.
 * @details A class declares its table once, binding each option to a member:
 *
 *     static const Options table = Options("driver", "Time stepping, output and regrids")
 *       .add(&Driver::m_maxSteps, "max_steps", "Maximum number of time steps").defaultValue(100).minimum(0)
 *       .add(&Driver::m_plotInterval, "plot_interval", "Steps between plot files").defaultValue(10).runtime();
 *
 * The modifiers after add() apply to the option added last. The table reads a block of the case into the members,
 * checks it, and writes its JSON schema.
 *
 * The types of options are bool, int, Real, std::string, std::vector of these, and RealVect and IntVect. A RealVect or
 * IntVect has three components in every dimension; in 2D the third is ignored, and a value other than 0 is reported.
 */
class Options
{
public:
  /**
   * @brief The JSON type of a case.
   */
  using Json = Case::Json;

  /**
   * @brief Disallowed constructor.
   */
  Options() = delete;

  /**
   * @brief Create an empty table.
   * @param[in] a_name        Name of the block, used in the schema.
   * @param[in] a_description Description of the block.
   */
  Options(const std::string& a_name, const std::string& a_description);

  /**
   * @brief Destructor.
   */
  virtual ~Options() noexcept;

  /**
   * @brief Add an option bound to a member.
   * @param[in] a_member      Member the option is read into.
   * @param[in] a_key         Key of the option.
   * @param[in] a_description Description of the option.
   * @return The table.
   */
  template <class C, class T>
  Options&
  add(T C::*a_member, const std::string& a_key, const std::string& a_description);

  /**
   * @brief Set the default value of the option added last. An option without a default is required.
   * @param[in] a_value Default value.
   * @return The table.
   */
  template <class T>
  Options&
  defaultValue(const T& a_value);

  /**
   * @brief Set the smallest allowed value of the option added last, or of each of its components.
   * @param[in] a_value Smallest value.
   * @return The table.
   */
  Options&
  minimum(const Real a_value);

  /**
   * @brief Set the largest allowed value of the option added last, or of each of its components.
   * @param[in] a_value Largest value.
   * @return The table.
   */
  Options&
  maximum(const Real a_value);

  /**
   * @brief Set the allowed values of the option added last, which must be a string.
   * @param[in] a_choices Allowed values.
   * @return The table.
   */
  Options&
  choices(const std::vector<std::string>& a_choices);

  /**
   * @brief Mark the option added last as one that may be changed while running.
   * @return The table.
   */
  Options&
  runtime();

  /**
   * @brief Mark the option added last as advanced, which forms show apart from the others.
   * @return The table.
   */
  Options&
  advanced();

  /**
   * @brief Set the unit of the option added last.
   * @param[in] a_unit Unit.
   * @return The table.
   */
  Options&
  unit(const std::string& a_unit);

  /**
   * @brief Get the name of the block.
   * @return The name.
   */
  const std::string&
  name() const noexcept;

  /**
   * @brief Check a block of the case against the table.
   * @details Reports keys that are not options, values of the wrong type or shape, values outside the bounds or the
   * choices, and missing options that have no default.
   * @param[in] a_block Block of the case.
   * @param[in] a_path  Path of the block in the case, for the messages.
   * @return One message per error. Empty if the block is valid.
   */
  std::vector<std::string>
  check(const Json& a_block, const std::string& a_path) const;

  /**
   * @brief Read a block of the case into the members of an object.
   * @details The block is checked first, and the run stops with the messages if it is not valid. Options that the block
   * does not set get their defaults.
   * @param[out] a_object Object whose members are read.
   * @param[in]  a_block  Block of the case.
   * @param[in]  a_path   Path of the block in the case, for the messages.
   */
  template <class C>
  void
  read(C& a_object, const Json& a_block, const std::string& a_path) const;

  /**
   * @brief Read the options that may be changed while running, after the case was re-read.
   * @details The block is checked first; if it is not valid, the messages are reported and nothing is read. A change
   * to an option that may not be changed while running is reported and has no effect.
   * @param[in,out] a_object   Object whose members are read.
   * @param[in]     a_block    Block of the case as re-read.
   * @param[in]     a_previous Block of the case as read before.
   * @param[in]     a_path     Path of the block in the case, for the messages.
   */
  template <class C>
  void
  readRuntime(C& a_object, const Json& a_block, const Json& a_previous, const std::string& a_path) const;

  /**
   * @brief The JSON schema of the block.
   * @return The schema.
   */
  Json
  schema() const;

protected:
  /**
   * @brief One option.
   */
  struct Option
  {
    /**
     * @brief Key of the option.
     */
    std::string key;

    /**
     * @brief Description of the option.
     */
    std::string description;

    /**
     * @brief The option's schema without its description, default, bounds and choices.
     */
    Json type;

    /**
     * @brief Default value, or null for a required option.
     */
    Json defaultValue;

    /**
     * @brief Smallest allowed value, or null.
     */
    Json minimum;

    /**
     * @brief Largest allowed value, or null.
     */
    Json maximum;

    /**
     * @brief Allowed values of a string option, or empty.
     */
    std::vector<std::string> choices;

    /**
     * @brief Unit, or empty.
     */
    std::string unit;

    /**
     * @brief Whether the option may be changed while running.
     */
    bool runtime;

    /**
     * @brief Whether the option is advanced.
     */
    bool advanced;

    /**
     * @brief Check a value's type and shape. Returns an empty string if the value is valid, and the error otherwise.
     */
    std::function<std::string(const Json&)> checkType;

    /**
     * @brief Convert a checked value and assign it to the member of an object.
     */
    std::function<void(void*, const Json&)> assign;
  };

  /**
   * @brief Name of the block.
   */
  std::string m_name;

  /**
   * @brief Description of the block.
   */
  std::string m_description;

  /**
   * @brief The options, in the order they were added.
   */
  std::vector<Option> m_options;

  /**
   * @brief Get the option added last.
   * @param[in] a_modifier Name of the modifier, for the error message.
   * @return The option.
   */
  Option&
  last(const std::string& a_modifier);

  /**
   * @brief Check a value against an option's bounds and choices.
   * @param[in] a_option Option.
   * @param[in] a_value  Value, of the option's type.
   * @return An empty string if the value is valid, and the error otherwise.
   */
  static std::string
  checkLimits(const Option& a_option, const Json& a_value);
};

#include <CD_NamespaceFooter.H>

#include <CD_OptionsImplem.H>

#endif
