/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Options.cpp
 * @brief  Implementation of CD_Options.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

Options::Options(const std::string& a_name, const std::string& a_description)
  : m_name(a_name), m_description(a_description)
{}

Options::~Options() noexcept
{}

Options::Option&
Options::last(const std::string& a_modifier)
{
  if (m_options.empty()) {
    MayDay::Error(("Options::" + a_modifier + " - " + m_name + " has no option to modify").c_str());
  }

  return m_options.back();
}

Options&
Options::minimum(const Real a_value)
{
  this->last("minimum").minimum = a_value;

  return *this;
}

Options&
Options::maximum(const Real a_value)
{
  this->last("maximum").maximum = a_value;

  return *this;
}

Options&
Options::choices(const std::vector<std::string>& a_choices)
{
  Option& option = this->last("choices");

  if (option.type["type"] != "string") {
    MayDay::Error(("Options::choices - " + m_name + "." + option.key + " is not a string option").c_str());
  }

  option.choices = a_choices;

  return *this;
}

Options&
Options::runtime()
{
  this->last("runtime").runtime = true;

  return *this;
}

Options&
Options::advanced()
{
  this->last("advanced").advanced = true;

  return *this;
}

Options&
Options::unit(const std::string& a_unit)
{
  this->last("unit").unit = a_unit;

  return *this;
}

const std::string&
Options::name() const noexcept
{
  return m_name;
}

std::string
Options::checkLimits(const Option& a_option, const Json& a_value)
{
  if (a_value.is_array()) {
    for (std::size_t i = 0; i < a_value.size(); i++) {
      const std::string error = checkLimits(a_option, a_value[i]);

      if (!(error.empty())) {
        return "element " + std::to_string(i) + ": " + error;
      }
    }
  }
  else if (a_value.is_number()) {
    if (!(a_option.minimum.is_null()) && a_value.get<Real>() < a_option.minimum.get<Real>()) {
      return "must be at least " + a_option.minimum.dump();
    }
    if (!(a_option.maximum.is_null()) && a_value.get<Real>() > a_option.maximum.get<Real>()) {
      return "must be at most " + a_option.maximum.dump();
    }
  }
  else if (a_value.is_string() && !(a_option.choices.empty())) {
    bool found = false;

    for (const auto& choice : a_option.choices) {
      found = found || (a_value.get<std::string>() == choice);
    }

    if (!found) {
      std::string list;

      for (const auto& choice : a_option.choices) {
        list += (list.empty() ? "" : ", ") + choice;
      }

      return "must be one of " + list;
    }
  }

  return "";
}

std::vector<std::string>
Options::check(const Json& a_block, const std::string& a_path) const
{
  std::vector<std::string> errors;

  if (!(a_block.is_object())) {
    errors.emplace_back(a_path + ": expected an object");

    return errors;
  }

  for (const auto& [key, value] : a_block.items()) {
    bool declared = false;

    for (const auto& option : m_options) {
      declared = declared || (option.key == key);
    }

    if (!declared) {
      errors.emplace_back(a_path + "." + key + ": not an option of " + m_name);
    }
  }

  for (const auto& option : m_options) {
    const std::string path = a_path + "." + option.key;

    if (!(a_block.contains(option.key))) {
      if (option.defaultValue.is_null()) {
        errors.emplace_back(path + ": required");
      }

      continue;
    }

    const Json& value = a_block[option.key];

    std::string error = option.checkType(value);

    if (error.empty()) {
      error = checkLimits(option, value);
    }

    if (!(error.empty())) {
      errors.emplace_back(path + ": " + error);
    }
    else if (SpaceDim < 3 && option.type.contains("maxItems") && value.is_array() && value.size() == 3 &&
             value[2] != 0) {
      pout() << "Options - " << path << ": the third component is ignored in 2D" << std::endl;
    }
  }

  return errors;
}

Options::Json
Options::schema() const
{
  Json properties = Json::object();
  Json required   = Json::array();

  for (const auto& option : m_options) {
    Json property = option.type;

    std::string description = option.description;
    if (option.runtime) {
      if (!description.empty() && description.back() != '.') {
        description += ".";
      }
      description += " Can be changed while running.";
    }
    property["description"] = description;

    if (!(option.defaultValue.is_null())) {
      property["default"] = option.defaultValue;
    }
    else {
      required.push_back(option.key);
    }

    Json& bounded = property.contains("items") ? property["items"] : property;

    if (!(option.minimum.is_null())) {
      bounded["minimum"] = option.minimum;
    }
    if (!(option.maximum.is_null())) {
      bounded["maximum"] = option.maximum;
    }
    if (!(option.choices.empty())) {
      bounded["enum"] = option.choices;
    }
    if (!(option.unit.empty())) {
      property["x-ebg-unit"] = option.unit;
    }
    if (option.advanced) {
      property["x-ebg-level"] = "advanced";
    }

    properties[option.key] = property;
  }

  Json schema = Json::object();

  schema["type"]                 = "object";
  schema["title"]                = m_name;
  schema["description"]          = m_description;
  schema["properties"]           = properties;
  schema["additionalProperties"] = false;

  if (!(required.empty())) {
    schema["required"] = required;
  }

  return schema;
}

#include <CD_NamespaceFooter.H>
