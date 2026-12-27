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
#include <memory>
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
   * @brief Add an option that is not bound to a member. Its value is read with value().
   * @details Used by classes that derive their state from options, and by classes without instances.
   * @param[in] a_key         Key of the option.
   * @param[in] a_description Description of the option.
   * @return The table.
   */
  template <class T>
  Options&
  add(const std::string& a_key, const std::string& a_description);

  /**
   * @brief Add an option that is a list of scalars of any type, whose number and meaning the class decides, e.g.
   * ["dirichlet", 0.0]. Its value is read with value<Json>(), and its elements with token().
   * @param[in] a_key         Key of the option.
   * @param[in] a_description Description of the option.
   * @return The table.
   */
  Options&
  tokens(const std::string& a_key, const std::string& a_description);

  /**
   * @brief Read an element of a list of scalars added with tokens().
   * @details A string is parsed as T, and a number or a boolean is converted to T. Stops the
   * run if the list is too short or the element cannot be read as T.
   * @param[in] a_tokens List of scalars.
   * @param[in] a_index  Index of the element.
   * @param[in] a_what   What the list is, for the messages.
   * @return The element.
   */
  template <class T>
  static T
  token(const Json& a_tokens, const std::size_t a_index, const std::string& a_what);

  /**
   * @brief Add a nested block, which the options of another class describe and that class reads.
   * @details The block is optional. It is checked against a_table when this table checks its block.
   * @param[in] a_key   Key of the block.
   * @param[in] a_table Options of the block.
   * @return The table.
   */
  Options&
  block(const std::string& a_key, const Options& a_table);

  /**
   * @brief Add a nested block that the object it configures checks and reads, e.g. a solver or a function.
   * @details Accepts any object. Its value is read with value<Json>(). Use add<Json>() for a map whose values are
   * scalars.
   * @param[in] a_key         Key of the block.
   * @param[in] a_description Description of the block.
   * @return The table.
   */
  Options&
  object(const std::string& a_key, const std::string& a_description);

  /**
   * @brief Add a function setting, or a list of them, that the object it configures checks and reads.
   * @details Accepts an object or a list of objects. Its value is read with value<Json>().
   * @param[in] a_key         Key of the setting.
   * @param[in] a_description Description of the setting.
   * @return The table.
   */
  Options&
  functions(const std::string& a_key, const std::string& a_description);

  /**
   * @brief Add a list of blocks, each of which the options of a_table describe.
   * @details The list is empty by default. Its value is read with value<Json>(), and each element with a_table.
   * @param[in] a_key         Key of the list.
   * @param[in] a_table       Options of each block.
   * @param[in] a_description Description of the list.
   * @return The table.
   */
  Options&
  list(const std::string& a_key, const Options& a_table, const std::string& a_description);

  /**
   * @brief Change the default value of an option added before, for tables that add a group of options shared with
   * other tables.
   * @param[in] a_key   Key of the option.
   * @param[in] a_value Default value.
   * @return The table.
   */
  template <class T>
  Options&
  setDefault(const std::string& a_key, const T& a_value);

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
   * @brief Require the option added last, or each of its components, to be larger than a value.
   * @param[in] a_value Value that the option must exceed.
   * @return The table.
   */
  Options&
  exclusiveMinimum(const Real a_value);

  /**
   * @brief Set the allowed values of the option added last, which must be a string or a list of strings.
   * @param[in] a_choices Allowed values.
   * @return The table.
   */
  Options&
  choices(const std::vector<std::string>& a_choices);

  /**
   * @brief Mark the option added last as optional without a default: a block may leave it out, and the class checks
   * whether the block sets it.
   * @return The table.
   */
  Options&
  optional();

  /**
   * @brief Mark the option added last as one that may be changed while running.
   * @return The table.
   */
  Options&
  runtime();

  /**
   * @brief Mark the option added last as one that may be changed while running, where the change takes effect at the
   * next regrid.
   * @return The table.
   */
  Options&
  atRegrid();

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
   * @details The block is checked first; if it is not valid, the messages are reported, nothing is read and a_block
   * becomes a_previous. A change to an option that may not be changed while running is reported and has no effect:
   * the option keeps its previous value in a_block.
   * @param[in,out] a_object   Object whose members are read.
   * @param[in,out] a_block    Block of the case as re-read. On return, the block the object now follows.
   * @param[in]     a_previous Block of the case as read before.
   * @param[in]     a_path     Path of the block in the case, for the messages.
   */
  template <class C>
  void
  readRuntime(C& a_object, Json& a_block, const Json& a_previous, const std::string& a_path) const;

  /**
   * @brief Check a block and stop the run with the messages if it is not valid.
   * @param[in] a_block Block of the case.
   * @param[in] a_path  Path of the block in the case, for the messages.
   */
  void
  validate(const Json& a_block, const std::string& a_path) const;

  /**
   * @brief The value of an option in a checked block, or its default if the block does not set it.
   * @details Stops the run if the table does not declare the option, or if the option is optional and not set.
   * @param[in] a_block Block of the case, checked with validate() or check().
   * @param[in] a_key   Key of the option.
   * @return The value.
   */
  template <class T>
  T
  value(const Json& a_block, const std::string& a_key) const;

  /**
   * @brief Keep the values of the options that may not be changed while running.
   * @details Every such option whose value differs between the two blocks is reported, and gets its previous value
   * back in a_block, so that the change has no effect.
   * @param[in,out] a_block    Block of the case as re-read. On return the static options have their previous values.
   * @param[in]     a_previous Block of the case as read before.
   * @param[in]     a_path     Path of the block in the case, for the messages.
   */
  void
  keepStaticValues(Json& a_block, const Json& a_previous, const std::string& a_path) const;

  /**
   * @brief Whether the option at a path inside the block may be changed while running.
   * @details The path holds keys of options and nested blocks, the index of a block in a list, and, after an option
   * that is not a block, the indices of its array value.
   * @param[in] a_keys  Keys of the path.
   * @param[in] a_first Position in a_keys where the path inside this block starts.
   * @return True if the path names an option that may be changed while running, or an element of its value.
   */
  bool
  isRuntime(const std::vector<std::string>& a_keys, const std::size_t a_first) const;

  /**
   * @brief A block with the default of every option it does not set.
   * @details Nested blocks that are not optional, also those the block does not set, optional nested blocks that the
   * block sets, and the blocks of lists are resolved with their own options. Options without a default that the block
   * does not set are left out, and keys that the table does not declare are kept.
   * @param[in] a_block Block of the case, checked with validate() or check().
   * @return The resolved block.
   */
  Json
  resolve(const Json& a_block) const;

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
     * @brief Value that the option must exceed, or null.
     */
    Json exclusiveMinimum;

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
     * @brief Whether a change while running takes effect only at the next regrid.
     */
    bool atRegrid;

    /**
     * @brief Whether the option is advanced.
     */
    bool advanced;

    /**
     * @brief Whether the option is optional without a default.
     */
    bool optional;

    /**
     * @brief Options of a nested block, or nullptr if the option is not a nested block.
     */
    std::shared_ptr<const Options> nested;

    /**
     * @brief Whether the option is a list of blocks of the nested options.
     */
    bool list;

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
   * @brief Find an option.
   * @details Stops the run if the table does not declare the option.
   * @param[in] a_key Key of the option.
   * @return The option.
   */
  const Option&
  find(const std::string& a_key) const;

  /**
   * @brief Add an option without its type, checks and assignment.
   * @param[in] a_key         Key of the option.
   * @param[in] a_description Description of the option.
   * @return The option.
   */
  Option&
  addOption(const std::string& a_key, const std::string& a_description);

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
