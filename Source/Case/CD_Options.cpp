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

// Std includes
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <sstream>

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

  option.key              = a_key;
  option.description      = a_description;
  option.type             = Json::object();
  option.defaultValue     = Json();
  option.minimum          = Json();
  option.maximum          = Json();
  option.exclusiveMinimum = Json();
  option.runtime          = false;
  option.atRegrid         = false;
  option.advanced         = false;
  option.optional         = false;
  option.nested           = nullptr;
  option.list             = false;

  m_options.emplace_back(option);

  return m_options.back();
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
Options::block(const std::string& a_key, const Options& a_table)
{
  Option& option = this->addOption(a_key, a_table.m_description);

  option.type   = Json::object({{"type", "object"}});
  option.nested = std::make_shared<const Options>(a_table);

  option.checkType = [](const Json& a_value) -> std::string {
    return a_value.is_object() ? "" : "expected an object";
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

Options&
Options::object(const std::string& a_key, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type = Json::object({{"type", "object"}});

  option.checkType = [](const Json& a_value) -> std::string {
    return a_value.is_object() ? "" : "expected an object";
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

Options&
Options::functions(const std::string& a_key, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type = Json::object({{"type", Json::array({"object", "array"})}});

  option.checkType = [](const Json& a_value) -> std::string {
    bool valid = a_value.is_object() || a_value.is_array();

    if (a_value.is_array()) {
      for (const auto& element : a_value) {
        valid = valid && element.is_object();
      }
    }

    return valid ? "" : "expected an object or a list of objects";
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

Options&
Options::list(const std::string& a_key, const Options& a_table, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type         = Json::object({{"type", "array"}});
  option.nested       = std::make_shared<const Options>(a_table);
  option.list         = true;
  option.defaultValue = Json::array();

  option.checkType = [](const Json& a_value) -> std::string {
    return a_value.is_array() ? "" : "expected a list";
  };

  option.assign = [](void*, const Json&) -> void {
  };

  return *this;
}

Options&
Options::tokens(const std::string& a_key, const std::string& a_description)
{
  Option& option = this->addOption(a_key, a_description);

  option.type = {{"type", "array"}, {"items", {{"type", Json::array({"number", "string", "boolean"})}}}};

  option.checkType = [](const Json& a_value) -> std::string {
    if (!(a_value.is_array())) {
      return "expected a list";
    }

    for (const auto& element : a_value) {
      if (!(element.is_primitive()) || element.is_null()) {
        return "expected a list of numbers, strings and booleans";
      }
    }

    return "";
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
Options::exclusiveMinimum(const Real a_value)
{
  this->last("exclusiveMinimum").exclusiveMinimum = a_value;

  return *this;
}

Options&
Options::choices(const std::vector<std::string>& a_choices)
{
  Option& option = this->last("choices");

  const bool isString     = option.type["type"] == "string";
  const bool isStringList = option.type["type"] == "array" && option.type.contains("items") &&
                            option.type["items"].is_object() && option.type["items"].value("type", "") == "string";

  if (!isString && !isStringList) {
    MayDay::Error(
      ("Options::choices - " + m_name + "." + option.key + " is not a string or string list option").c_str());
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
Options::atRegrid()
{
  Option& option = this->last("atRegrid");

  option.runtime  = true;
  option.atRegrid = true;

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
    if (!(a_option.exclusiveMinimum.is_null()) && a_value.get<Real>() <= a_option.exclusiveMinimum.get<Real>()) {
      return "must be larger than " + a_option.exclusiveMinimum.dump();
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

    if (option.list) {
      if (!(value.is_array())) {
        errors.emplace_back(path + ": expected a list");
      }
      else {
        for (std::size_t i = 0; i < value.size(); i++) {
          const std::vector<std::string> nestedErrors = option.nested->check(value[i],
                                                                             path + "[" + std::to_string(i) + "]");

          errors.insert(errors.end(), nestedErrors.begin(), nestedErrors.end());
        }
      }

      continue;
    }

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
Options::keepStaticValues(Json& a_block, const Json& a_previous, const std::string& a_path) const
{
  for (const auto& option : m_options) {
    const std::string path = a_path + "." + option.key;

    if (option.nested != nullptr && !(option.list)) {
      const Json empty = Json::object();

      Json block = a_block.contains(option.key) ? a_block[option.key] : empty;

      option.nested->keepStaticValues(block, a_previous.contains(option.key) ? a_previous[option.key] : empty, path);

      if (a_block.contains(option.key) || !(block.empty())) {
        a_block[option.key] = block;
      }
    }
    else if (!(option.runtime)) {
      const Json& value    = a_block.contains(option.key) ? a_block[option.key] : option.defaultValue;
      const Json& previous = a_previous.contains(option.key) ? a_previous[option.key] : option.defaultValue;

      if (value != previous) {
        pout() << "Options - " << path << " cannot be changed while running; the change has no effect" << std::endl;

        if (a_previous.contains(option.key)) {
          a_block[option.key] = a_previous[option.key];
        }
        else {
          a_block.erase(option.key);
        }
      }
    }
  }
}

bool
Options::isRuntime(const std::vector<std::string>& a_keys, const std::size_t a_first) const
{
  if (a_first >= a_keys.size()) {
    return false;
  }

  const auto isIndex = [](const std::string& a_key) -> bool {
    return !(a_key.empty()) && std::all_of(a_key.begin(), a_key.end(), [](const unsigned char c) -> bool {
      return std::isdigit(c) != 0;
    });
  };

  for (const auto& option : m_options) {
    if (option.key != a_keys[a_first]) {
      continue;
    }

    if (option.list) {
      return (a_first + 1 < a_keys.size()) && isIndex(a_keys[a_first + 1]) &&
             option.nested->isRuntime(a_keys, a_first + 2);
    }

    if (option.nested != nullptr) {
      return option.nested->isRuntime(a_keys, a_first + 1);
    }

    return option.runtime && std::all_of(a_keys.begin() + a_first + 1, a_keys.end(), isIndex);
  }

  return false;
}

Options::Json
Options::resolve(const Json& a_block) const
{
  Json ret = a_block.is_object() ? a_block : Json::object();

  for (const auto& option : m_options) {
    const bool isSet = ret.contains(option.key);

    if (option.list && isSet && ret[option.key].is_array()) {
      for (auto& element : ret[option.key]) {
        element = option.nested->resolve(element);
      }
    }
    else if (option.nested != nullptr && !(option.list) && (isSet || !(option.optional))) {
      ret[option.key] = option.nested->resolve(isSet ? ret[option.key] : Json::object());
    }
    else if (!isSet && !(option.defaultValue.is_null())) {
      ret[option.key] = option.defaultValue;
    }
  }

  return ret;
}

Options::Json
Options::schema() const
{
  Json properties = Json::object();
  Json required   = Json::array();

  for (const auto& option : m_options) {
    if (option.list) {
      properties[option.key] = {{"type", "array"},
                                {"items", option.nested->schema()},
                                {"description", option.description},
                                {"default", Json::array()}};

      continue;
    }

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
      description += option.atRegrid ? " Can be changed while running; takes effect at the next regrid."
                                     : " Can be changed while running.";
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
    if (!(option.exclusiveMinimum.is_null())) {
      bounded["exclusiveMinimum"] = option.exclusiveMinimum;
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
