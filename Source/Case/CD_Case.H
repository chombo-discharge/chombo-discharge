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
   * @brief The blocks that classes have read, with the options they were read with.
   */
  mutable std::vector<std::pair<std::string, const Options*>> m_resolvedBlocks;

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
