/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_JsonChecks.H
 * @brief  Declaration of key and type checks for JSON read outside of an options table, such as a chemistry.
 * @author Robert Marskar
 */

#ifndef CD_JSONCHECKS_H
#define CD_JSONCHECKS_H

// Std includes
#include <set>
#include <string>
#include <vector>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Key and type checks for JSON that a class reads itself instead of through an options table.
 * @details The functions work on any nlohmann JSON type, ordered or not.
 */
namespace JsonChecks {

/**
 * @brief Describe every key of a JSON object that is not an allowed key.
 * @details Each description names the object, the key, the allowed key it most likely misspells (if any), and all
 * the allowed keys. A key is a likely misspelling of an allowed key if it has the same words in a different order,
 * if one contains the other, or if the two are at most two edits apart. Values that are not objects have no keys,
 * and give no descriptions.
 * @param[in] a_object  JSON value to check.
 * @param[in] a_allowed The keys the reader reads from the object.
 * @param[in] a_context Path to the object, used in the descriptions.
 * @return One description per unknown key, in the order of the object.
 */
template <typename J>
std::vector<std::string>
unknownKeys(const J& a_object, const std::set<std::string>& a_allowed, const std::string& a_context);

/**
 * @brief Read a JSON value as a type, stopping the run if the value does not have that type.
 * @details A Real is any number but not a boolean. An int or long long is a number written without a fraction or
 * exponent. A bool is true or false, a std::string a string, and a std::vector<std::string> a list of strings.
 * nlohmann's own get() converts between these silently, e.g. 2.5 to the integer 2 and true to the number 1.
 * @param[in] a_value   JSON value.
 * @param[in] a_context Path to the value, used in the error.
 * @return The value.
 */
template <typename T, typename J>
T
get(const J& a_value, const std::string& a_context);

/**
 * @brief Read an optional key of a JSON object as a type, stopping the run if the value does not have that type.
 * @details The type rules are those of get().
 * @param[in] a_object  JSON object.
 * @param[in] a_key     Key in the object.
 * @param[in] a_default Value if the object does not hold the key.
 * @param[in] a_context Path to the object, used in the error.
 * @return The value of the key, or a_default.
 */
template <typename T, typename J>
T
value(const J& a_object, const std::string& a_key, const T& a_default, const std::string& a_context);
} // namespace JsonChecks

#include <CD_NamespaceFooter.H>

#include <CD_JsonChecksImplem.H>

#endif
