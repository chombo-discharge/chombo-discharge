/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Case.H
 * @brief  Declaration of the case file reader.
 * @author Robert Marskar
 */

#ifndef CD_CASE_H
#define CD_CASE_H

// Std includes
#include <string>
#include <utility>
#include <vector>

// Third-party includes
#include <nlohmann/json.hpp>

// Our includes
#include <CD_NamespaceHeader.H>

class Options;

/**
 * @brief A case file: one JSON document holding every setting of a simulation.
 * @details Rank 0 reads the file and broadcasts its contents, so that every rank parses the same bytes. Objects keep
 * the order of their keys in the file. Command-line overrides are dotted paths into the document (driver.max_steps=10);
 * a value is read as JSON, and as a string if it is not valid JSON. The overrides are applied after every read, so that
 * they also hold after the file is re-read during a run.
 *
 * Every case states the format version and the dimension it is written for, and is refused by a build of another
 * dimension.
 */
class Case
{
public:
  /**
   * @brief The JSON type of a case. Objects keep the order of their keys in the file.
   */
  using Json = nlohmann::ordered_json;

  /**
   * @brief The format version this build reads.
   */
  static constexpr int version = 1;

  /**
   * @brief Disallowed constructor.
   */
  Case() = delete;

  /**
   * @brief Read a case file and apply command-line overrides.
   * @param[in] a_file      Case file.
   * @param[in] a_overrides Command-line overrides as path=value.
   */
  Case(const std::string& a_file, const std::vector<std::string>& a_overrides);

  /**
   * @brief Destructor.
   */
  virtual ~Case() noexcept;

  /**
   * @brief Read the file again if its contents changed.
   * @details The overrides are applied again. A file that cannot be read or parsed, or in which a block that a class
   * has read is no longer valid for that class, is reported, and the previous contents are kept.
   * @return True if the contents changed and were read.
   */
  bool
  reread();

  /**
   * @brief Record that a class read a block with its options, so that reread() checks the block against them.
   * @param[in] a_path    Dotted path of the block.
   * @param[in] a_options Options the block was read with. Must outlive the case.
   */
  void
  recordBlock(const std::string& a_path, const Options& a_options) const;

  /**
   * @brief Add an override and apply it.
   * @details The override is applied again after every read, as the command-line overrides are.
   * @param[in] a_override Override as path=value.
   */
  void
  addOverride(const std::string& a_override);

  /**
   * @brief Get the case file name.
   * @return The file name.
   */
  const std::string&
  file() const noexcept;

  /**
   * @brief Get the case as JSON.
   * @return The case, with the overrides applied.
   */
  const Json&
  json() const noexcept;

  /**
   * @brief Whether the case has a value at a dotted path.
   * @param[in] a_path Dotted path, e.g. geometry.params.radius.
   * @return True if every key on the path exists.
   */
  bool
  has(const std::string& a_path) const noexcept;

  /**
   * @brief Get the value at a dotted path. Stops the run if the case has no value there.
   * @param[in] a_path Dotted path, e.g. geometry.params.radius.
   * @return The value.
   */
  const Json&
  value(const std::string& a_path) const;

  /**
   * @brief Get the block of options of a class, checked against the options of the class.
   * @details A block with a type is the block of a role, whose type must be a_type, and the type is removed. The block
   * of a role that holds species has its options under "*", which is the block returned. A case without the block gives
   * an empty block, so that every option takes its default. The run stops if the block is not valid. The path is
   * recorded as read, see reportUnread().
   * @param[in] a_path    Dotted path of the block, e.g. stepper.field.
   * @param[in] a_options Options of the class.
   * @param[in] a_type    Class that reads the block, which a role must name as its type.
   * @return The block.
   */
  Json
  block(const std::string& a_path, const Options& a_options, const std::string& a_type) const;

  /**
   * @brief Record that a block was read by a reader that does not use block(), such as a function setting.
   * @param[in] a_path Dotted path of the block.
   */
  void
  markRead(const std::string& a_path) const;

  /**
   * @brief Record that a block was read together with every block it holds, by a reader that checks the whole block
   * itself, such as an inline chemistry.
   * @param[in] a_path Dotted path of the block.
   */
  void
  markTreeRead(const std::string& a_path) const;

  /**
   * @brief The case with the default of every option that it does not set, in each block that a class read with
   * block().
   * @details Blocks that a class read with block() but that the case does not hold are added with their defaults.
   * Blocks that are not read with block(), such as an inline chemistry, are as in the case.
   * @return The resolved case.
   */
  Json
  parameters() const;

  /**
   * @brief Whether the option at a JSON pointer into parameters() may be changed while running.
   * @param[in] a_pointer JSON pointer, as in a flattened parameters().
   * @return True if the pointer is inside a block that a class read with block() and names an option of that block that
   * may be changed while running, or an element of its value.
   */
  bool
  isRuntime(const std::string& a_pointer) const;

  /**
   * @brief Stop the run if the case has blocks that no class read.
   * @details Every top-level block other than version, dim, parameters and app, and every block of a role (a block with
   * a type), must have been read with block() or recorded with markRead(), itself or through a block that holds it. The
   * blocks held by a block recorded with markTreeRead() are not checked.
   */
  void
  checkUnread() const;

  /**
   * @brief Set the case the run reads, which classes read their options from.
   * @param[in] a_case The case, or nullptr.
   */
  static void
  setActive(const Case* a_case) noexcept;

  /**
   * @brief Get the case the run reads. Stops the run if there is none.
   * @return The case.
   */
  static const Case&
  active();

  /**
   * @brief Whether the run reads a case.
   * @return True if a case was set with setActive().
   */
  static bool
  hasActive() noexcept;

  /**
   * @brief The dimension of this build, as written in the dim key: "2", "3" or "RZ".
   * @return The dimension.
   */
  static std::string
  buildDimension() noexcept;

  /**
   * @brief The JSON schema of a case for this build.
   * @return The schema.
   */
  static Json
  schema();

  /**
   * @brief Set the value at a dotted path, creating objects on the way.
   * @param[in,out] a_json  Document.
   * @param[in]     a_path  Dotted path, e.g. driver.max_steps.
   * @param[in]     a_value Value, read as JSON, or as a string if it is not valid JSON.
   */
  static void
  setPath(Json& a_json, const std::string& a_path, const std::string& a_value);

protected:
  /**
   * @brief Case file name.
   */
  std::string m_file;

  /**
   * @brief Command-line overrides as path=value.
   */
  std::vector<std::string> m_overrides;

  /**
   * @brief The file contents the case was last parsed from.
   */
  std::string m_contents;

  /**
   * @brief The case, with the overrides applied.
   */
  Json m_json;

  /**
   * @brief Paths of the blocks that classes have read with block().
   */
  mutable std::vector<std::string> m_readPaths;

  /**
   * @brief Paths of the blocks recorded with markTreeRead(), whose blocks checkUnread() does not visit.
   */
  mutable std::vector<std::string> m_readTrees;

  /**
   * @brief The blocks that classes have read with block(), with the options they were read with, for parameters()
   * and for checking a re-read case.
   */
  mutable std::vector<std::pair<std::string, const Options*>> m_resolvedBlocks;

  /**
   * @brief The case the run reads, or nullptr.
   */
  static const Case* s_active;

  /**
   * @brief Whether a block was read with block() at exactly a path.
   * @param[in] a_path Dotted path.
   * @return True if the block at a_path was read.
   */
  bool
  isReadExactly(const std::string& a_path) const noexcept;

  /**
   * @brief Read the file on rank 0, compare it with earlier contents, and broadcast it if it differs.
   * @details Rank 0 decides whether the contents changed, so only a flag is broadcast while the file is unchanged.
   * @param[out] a_contents File contents; a_previous if they did not change.
   * @param[in]  a_previous Earlier contents to compare with.
   * @param[out] a_changed  Whether the contents differ from a_previous.
   * @return True if the file could be read.
   */
  bool
  readContents(std::string& a_contents, const std::string& a_previous, bool& a_changed) const;

  /**
   * @brief Parse contents, apply the overrides and check the version and dimension.
   * @param[in]  a_contents File contents.
   * @param[out] a_json     The case.
   * @param[out] a_error    Why the contents were refused.
   * @return True if the contents form a valid case.
   */
  bool
  parse(const std::string& a_contents, Json& a_json, std::string& a_error) const;
};

#include <CD_NamespaceFooter.H>

#endif
