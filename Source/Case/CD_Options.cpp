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

// Chombo includes
#include <ParmParse.H>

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

Options::Option&
Options::addOption(const std::string& a_key, const std::string& a_description)
{
  for (const auto& option : m_options) {
    if (option.key == a_key) {
      MayDay::Error(("Options::add - " + m_name + "." + a_key + " is added twice").c_str());
    }
  }

  Option option;

  option.key          = a_key;
  option.description  = a_description;
  option.type         = Json::object();
  option.defaultValue = Json();
  option.minimum      = Json();
  option.maximum      = Json();
  option.runtime      = false;
  option.advanced     = false;
  option.optional     = false;
  option.nested       = nullptr;
  option.prefix       = "";

  m_options.emplace_back(option);

  return m_options.back();
}

bool
Options::declares(const std::string& a_key) const noexcept
{
  for (const auto& option : m_options) {
    if (option.key == a_key) {
      return true;
    }
  }

  return false;
}

const Options::Option&
Options::find(const std::string& a_key) const
{
  for (const auto& option : m_options) {
    if (option.key == a_key) {
      return option;
    }
  }

  MayDay::Error(("Options::find - " + a_key + " is not an option of " + m_name).c_str());

  return m_options.front();
}

Options&
Options::block(const std::string& a_key, const Options& a_table, const std::string& a_prefix)
{
  Option& option = this->addOption(a_key, a_table.m_description);

  option.type   = Json::object({{"type", "object"}});
  option.nested = std::make_shared<const Options>(a_table);
  option.prefix = a_prefix;

  option.checkType = [](const Json& a_value) -> std::string {
    return a_value.is_object() ? "" : "expected an object";
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

Options&
Options::optional()
{
  Option& option = this->last("optional");

  if (!(option.defaultValue.is_null())) {
    MayDay::Error(("Options::optional - " + m_name + "." + option.key + " has a default").c_str());
  }

  option.optional = true;

  return *this;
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
      if (option.defaultValue.is_null() && !(option.optional) && option.nested == nullptr) {
        errors.emplace_back(path + ": required");
      }

      continue;
    }

    const Json& value = a_block[option.key];

    if (option.nested != nullptr) {
      const std::vector<std::string> nestedErrors = option.nested->check(value, path);

      errors.insert(errors.end(), nestedErrors.begin(), nestedErrors.end());

      continue;
    }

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

void
Options::validate(const Json& a_block, const std::string& a_path) const
{
  const std::vector<std::string> errors = this->check(a_block, a_path);

  if (!(errors.empty())) {
    std::string message = "Options::validate - the case is not valid:";

    for (const auto& error : errors) {
      message += "\n    " + error;
    }

    MayDay::Error(message.c_str());
  }
}

void
Options::reportStaticChanges(const Json& a_block, const Json& a_previous, const std::string& a_path) const
{
  for (const auto& option : m_options) {
    const std::string path = a_path + "." + option.key;

    if (option.nested != nullptr) {
      const Json empty = Json::object();

      option.nested->reportStaticChanges(a_block.contains(option.key) ? a_block[option.key] : empty,
                                         a_previous.contains(option.key) ? a_previous[option.key] : empty,
                                         path);
    }
    else if (!(option.runtime)) {
      const Json& value    = a_block.contains(option.key) ? a_block[option.key] : option.defaultValue;
      const Json& previous = a_previous.contains(option.key) ? a_previous[option.key] : option.defaultValue;

      if (value != previous) {
        pout() << "Options - " << path << " cannot be changed while running; the change has no effect" << std::endl;
      }
    }
  }
}

Options::Json
Options::fromParmParse(const std::string& a_prefix) const
{
  Json block = Json::object();

  const ParmParse pp(a_prefix.c_str());

  for (const auto& option : m_options) {
    if (option.nested != nullptr) {
      const Json nested = option.nested->fromParmParse(option.prefix);

      if (!(nested.empty())) {
        block[option.key] = nested;
      }

      continue;
    }

    if (!(pp.contains(option.key.c_str()))) {
      continue;
    }

    const int         count = pp.countval(option.key.c_str());
    const bool        array = option.type["type"] == "array";
    const std::string type  = array ? option.type["items"]["type"].get<std::string>()
                                    : option.type["type"].get<std::string>();

    Json values = Json::array();

    for (int i = 0; i < count; i++) {
      if (type == "boolean") {
        bool value;
        pp.get(option.key.c_str(), value, i);
        values.push_back(value);
      }
      else if (type == "integer") {
        int value;
        pp.get(option.key.c_str(), value, i);
        values.push_back(value);
      }
      else if (type == "number") {
        Real value;
        pp.get(option.key.c_str(), value, i);
        values.push_back(value);
      }
      else {
        std::string value;
        pp.get(option.key.c_str(), value, i);
        values.push_back(value);
      }
    }

    if (!array) {
      if (type == "string" && count > 1) {
        std::string joined;

        for (const auto& value : values) {
          joined += (joined.empty() ? "" : " ") + value.get<std::string>();
        }

        block[option.key] = joined;
      }
      else if (count > 0) {
        block[option.key] = values[0];
      }
    }
    else {
      if (type == "string" && values.size() == 1 && values[0] == "0") {
        values = Json::array();
      }

      if (option.type.contains("maxItems") && option.type["maxItems"] == 3 && values.size() == 2) {
        if (type == "number") {
          values.push_back(0.0);
        }
        else {
          values.push_back(0);
        }
      }

      block[option.key] = values;
    }
  }

  return block;
}

Options::Json
Options::schema() const
{
  Json properties = Json::object();
  Json required   = Json::array();

  for (const auto& option : m_options) {
    if (option.nested != nullptr) {
      properties[option.key] = option.nested->schema();

      continue;
    }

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
    else if (!(option.optional)) {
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
