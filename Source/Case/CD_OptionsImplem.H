/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_OptionsImplem.H
 * @brief  Implementation of CD_Options.H
 * @author Robert Marskar
 */

#ifndef CD_OPTIONSIMPLEM_H
#define CD_OPTIONSIMPLEM_H

// Std includes
#include <cstdint>
#include <limits>
#include <sstream>
#include <type_traits>

// Chombo includes
#include <MayDay.H>
#include <parstream.H>

// Our includes
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

namespace OptionTypes {

/**
 * @brief Schema of a bool option.
 * @return The schema.
 */
inline Options::Json
schema(const bool*)
{
  return {{"type", "boolean"}};
}

/**
 * @brief Schema of an int option.
 * @return The schema.
 */
inline Options::Json
schema(const int*)
{
  return {{"type", "integer"}};
}

/**
 * @brief Schema of a Real option.
 * @return The schema.
 */
inline Options::Json
schema(const Real*)
{
  return {{"type", "number"}};
}

/**
 * @brief Schema of a string option.
 * @return The schema.
 */
inline Options::Json
schema(const std::string*)
{
  return {{"type", "string"}};
}

/**
 * @brief Schema of a RealVect option: three numbers.
 * @return The schema.
 */
inline Options::Json
schema(const RealVect*)
{
  return {{"type", "array"}, {"items", {{"type", "number"}}}, {"minItems", 3}, {"maxItems", 3}};
}

/**
 * @brief Schema of an IntVect option: three integers.
 * @return The schema.
 */
inline Options::Json
schema(const IntVect*)
{
  return {{"type", "array"}, {"items", {{"type", "integer"}}}, {"minItems", 3}, {"maxItems", 3}};
}

/**
 * @brief Schema of a map option: an object whose values are scalars or lists of scalars, under names the class reads.
 * @return The schema.
 */
inline Options::Json
schema(const Options::Json*)
{
  const Options::Json scalar = {{"type", Options::Json::array({"number", "string", "boolean"})}};

  return {
    {"type", "object"},
    {"additionalProperties", {{"anyOf", Options::Json::array({scalar, {{"type", "array"}, {"items", scalar}}})}}}};
}

/**
 * @brief Schema of a list option.
 * @return The schema.
 */
template <class T>
Options::Json
schema(const std::vector<T>*)
{
  return {{"type", "array"}, {"items", schema(static_cast<const T*>(nullptr))}};
}

/**
 * @brief Whether a value is an integer that an int holds.
 * @param[in] a_value Value.
 * @return True if the value is an integer in the range of int.
 */
inline bool
isInt(const Options::Json& a_value)
{
  if (!(a_value.is_number_integer())) {
    return false;
  }

  if (a_value.is_number_unsigned()) {
    return a_value.get<std::uint64_t>() <= static_cast<std::uint64_t>(std::numeric_limits<int>::max());
  }

  const std::int64_t value = a_value.get<std::int64_t>();

  return value >= std::numeric_limits<int>::min() && value <= std::numeric_limits<int>::max();
}

/**
 * @brief Check that a value is a bool.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const bool*)
{
  return a_value.is_boolean() ? "" : "expected true or false";
}

/**
 * @brief Check that a value is an integer.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const int*)
{
  if (!(a_value.is_number_integer())) {
    return "expected an integer";
  }

  return isInt(a_value) ? "" : "the integer is out of range";
}

/**
 * @brief Check that a value is a number.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const Real*)
{
  return a_value.is_number() ? "" : "expected a number";
}

/**
 * @brief Check that a value is a string.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const std::string*)
{
  return a_value.is_string() ? "" : "expected a string";
}

/**
 * @brief Check that a value is three numbers.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const RealVect*)
{
  const bool good = a_value.is_array() && a_value.size() == 3 && a_value[0].is_number() && a_value[1].is_number() &&
                    a_value[2].is_number();

  return good ? "" : "expected three numbers";
}

/**
 * @brief Check that a value is three integers.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const IntVect*)
{
  const bool good = a_value.is_array() && a_value.size() == 3 && isInt(a_value[0]) && isInt(a_value[1]) &&
                    isInt(a_value[2]);

  return good ? "" : "expected three integers";
}

/**
 * @brief Check that a value is a list whose elements have the element type.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
template <class T>
std::string
check(const Options::Json& a_value, const std::vector<T>*)
{
  if (!(a_value.is_array())) {
    return "expected a list";
  }

  for (std::size_t i = 0; i < a_value.size(); i++) {
    const std::string error = check(a_value[i], static_cast<const T*>(nullptr));

    if (!(error.empty())) {
      return "element " + std::to_string(i) + ": " + error;
    }
  }

  return "";
}

/**
 * @brief Check that a value is a map whose values are scalars or lists of scalars.
 * @param[in] a_value Value.
 * @return An empty string if it is, and the error otherwise.
 */
inline std::string
check(const Options::Json& a_value, const Options::Json*)
{
  if (!(a_value.is_object())) {
    return "expected an object";
  }

  for (const auto& [key, value] : a_value.items()) {
    bool valid = value.is_primitive() && !(value.is_null());

    if (value.is_array()) {
      valid = true;

      for (const auto& element : value) {
        valid = valid && element.is_primitive() && !(element.is_null());
      }
    }

    if (!valid) {
      return key + ": expected a number, a string, a boolean or a list of them";
    }
  }

  return "";
}

/**
 * @brief Convert a checked value to a bool, int, Real or string.
 * @param[in]  a_value Value.
 * @param[out] a_out   Converted value.
 */
template <class T>
void
convert(const Options::Json& a_value, T& a_out)
{
  a_out = a_value.get<T>();
}

/**
 * @brief Convert three checked numbers to a RealVect, ignoring the third in 2D.
 * @param[in]  a_value Value.
 * @param[out] a_out   Converted value.
 */
inline void
convert(const Options::Json& a_value, RealVect& a_out)
{
  for (int dir = 0; dir < SpaceDim; dir++) {
    a_out[dir] = a_value[dir].get<Real>();
  }
}

/**
 * @brief Convert three checked integers to an IntVect, ignoring the third in 2D.
 * @param[in]  a_value Value.
 * @param[out] a_out   Converted value.
 */
inline void
convert(const Options::Json& a_value, IntVect& a_out)
{
  for (int dir = 0; dir < SpaceDim; dir++) {
    a_out[dir] = a_value[dir].get<int>();
  }
}

/**
 * @brief Convert a checked list.
 * @param[in]  a_value Value.
 * @param[out] a_out   Converted value.
 */
template <class T>
void
convert(const Options::Json& a_value, std::vector<T>& a_out)
{
  a_out.resize(a_value.size());

  for (std::size_t i = 0; i < a_value.size(); i++) {
    T element;

    convert(a_value[i], element);

    a_out[i] = element;
  }
}

/**
 * @brief The JSON value of a bool, int, Real or string.
 * @param[in] a_value Value.
 * @return The JSON value.
 */
template <class T>
Options::Json
toJson(const T& a_value)
{
  return Options::Json(a_value);
}

/**
 * @brief The JSON value of a RealVect: three numbers, the third 0 in 2D.
 * @param[in] a_value Value.
 * @return The JSON value.
 */
inline Options::Json
toJson(const RealVect& a_value)
{
  Options::Json json = {0.0, 0.0, 0.0};

  for (int dir = 0; dir < SpaceDim; dir++) {
    json[dir] = a_value[dir];
  }

  return json;
}

/**
 * @brief The JSON value of an IntVect: three integers, the third 0 in 2D.
 * @param[in] a_value Value.
 * @return The JSON value.
 */
inline Options::Json
toJson(const IntVect& a_value)
{
  Options::Json json = {0, 0, 0};

  for (int dir = 0; dir < SpaceDim; dir++) {
    json[dir] = a_value[dir];
  }

  return json;
}

/**
 * @brief The JSON value of a list.
 * @param[in] a_value Value.
 * @return The JSON value.
 */
template <class T>
Options::Json
toJson(const std::vector<T>& a_value)
{
  Options::Json json = Options::Json::array();

  for (const auto& v : a_value) {
    json.push_back(toJson(v));
  }

  return json;
}
} // namespace OptionTypes

template <class C, class T>
Options&
Options::add(T C::*a_member, const std::string& a_key, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type = OptionTypes::schema(static_cast<const T*>(nullptr));

  option.checkType = [](const Json& a_value) -> std::string {
    return OptionTypes::check(a_value, static_cast<const T*>(nullptr));
  };

  option.assign = [a_member](void* a_object, const Json& a_value) -> void {
    OptionTypes::convert(a_value, static_cast<C*>(a_object)->*a_member);
  };

  return *this;
}

template <class T>
Options&
Options::add(const std::string& a_key, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type = OptionTypes::schema(static_cast<const T*>(nullptr));

  option.checkType = [](const Json& a_value) -> std::string {
    return OptionTypes::check(a_value, static_cast<const T*>(nullptr));
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

template <class T>
Options&
Options::setDefault(const std::string& a_key, const T& a_value)
{
  for (auto& option : m_options) {
    if (option.key == a_key) {
      option.defaultValue = OptionTypes::toJson(a_value);

      const std::string error = option.checkType(option.defaultValue);

      if (!(error.empty())) {
        MayDay::Error(("Options::setDefault - " + m_name + "." + a_key + ": " + error).c_str());
      }

      return *this;
    }
  }

  MayDay::Error(("Options::setDefault - " + a_key + " is not an option of " + m_name).c_str());

  return *this;
}

template <class T>
Options&
Options::defaultValue(const T& a_value)
{
  Option& option = this->last("defaultValue");

  option.defaultValue = OptionTypes::toJson(a_value);

  const std::string error = option.checkType(option.defaultValue);

  if (!(error.empty())) {
    MayDay::Error(("Options::defaultValue - " + m_name + "." + option.key + ": " + error).c_str());
  }

  return *this;
}

template <class C>
void
Options::read(C& a_object, const Json& a_block, const std::string& a_path) const
{
  this->validate(a_block, a_path);

  for (const auto& option : m_options) {
    if (option.nested != nullptr || (option.optional && !(a_block.contains(option.key)))) {
      continue;
    }

    const Json& value = a_block.contains(option.key) ? a_block[option.key] : option.defaultValue;

    option.assign(static_cast<void*>(&a_object), value);
  }
}

template <class T>
T
Options::token(const Json& a_tokens, const std::size_t a_index, const std::string& a_what)
{
  if (!(a_tokens.is_array()) || a_index >= a_tokens.size()) {
    MayDay::Error(("Options::token - " + a_what + " has no element " + std::to_string(a_index)).c_str());
  }

  const Json& element = a_tokens[a_index];

  std::string text;

  if (element.is_string()) {
    text = element.get<std::string>();
  }
  else if (element.is_boolean()) {
    text = element.get<bool>() ? "true" : "false";
  }
  else {
    text = element.dump();
  }

  if constexpr (std::is_same_v<T, std::string>) {
    return text;
  }
  else if constexpr (std::is_same_v<T, bool>) {
    if (text != "true" && text != "false") {
      MayDay::Error(
        ("Options::token - element " + std::to_string(a_index) + " of " + a_what + " is not true or false").c_str());
    }

    return text == "true";
  }
  else {
    if (element.is_number()) {
      return element.get<T>();
    }

    std::istringstream stream(text);

    T ret{};

    stream >> ret;

    if (stream.fail() || !(stream.eof())) {
      MayDay::Error(
        ("Options::token - element " + std::to_string(a_index) + " of " + a_what + " is not a number").c_str());
    }

    return ret;
  }
}

template <class T>
T
Options::value(const Json& a_block, const std::string& a_key) const
{
  const Option& option = this->find(a_key);

  T ret{};

  if (a_block.contains(a_key)) {
    OptionTypes::convert(a_block[a_key], ret);
  }
  else if (!(option.defaultValue.is_null())) {
    OptionTypes::convert(option.defaultValue, ret);
  }
  else {
    MayDay::Error(("Options::value - " + m_name + "." + a_key + " is not set").c_str());
  }

  return ret;
}

template <class C>
void
Options::readRuntime(C& a_object, Json& a_block, const Json& a_previous, const std::string& a_path) const
{
  const std::vector<std::string> errors = this->check(a_block, a_path);

  if (!(errors.empty())) {
    pout() << "Options::readRuntime - the re-read case is not valid, and the previous settings are kept:" << std::endl;

    for (const auto& error : errors) {
      pout() << "    " << error << std::endl;
    }

    a_block = a_previous;

    return;
  }

  this->keepStaticValues(a_block, a_previous, a_path);

  for (const auto& option : m_options) {
    if (option.runtime && option.nested == nullptr && !(option.optional && !(a_block.contains(option.key)))) {
      const Json& value = a_block.contains(option.key) ? a_block[option.key] : option.defaultValue;

      option.assign(static_cast<void*>(&a_object), value);
    }
  }
}

#include <CD_NamespaceFooter.H>

#endif
