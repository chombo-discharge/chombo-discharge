/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FunctionSetting.cpp
 * @brief  Implementation of CD_FunctionSetting.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <fstream>

// Chombo includes
#include <MayDay.H>
#include <SPMD.H>
#include <parstream.H>

// Our includes
#include <CD_FunctionSetting.H>
#include <CD_DataParser.H>
#include <CD_NamespaceHeader.H>

namespace {
/**
 * @brief The keys each kind of function setting takes.
 * @param[in] a_kind Kind.
 * @return The keys, kind included.
 */
std::vector<std::string>
keysOf(const std::string& a_kind)
{
  if (a_kind == "constant") {
    return {"kind", "value"};
  }
  else if (a_kind == "expression") {
    return {"kind", "expr"};
  }
  else if (a_kind == "table") {
    return {"kind", "file", "of", "columns", "scale", "header", "range", "spacing", "points", "dump"};
  }

  return {};
}

/**
 * @brief Get a number of a table: a number, or an expression of the constants and parameters.
 * @param[in] a_value Number or expression.
 * @param[in] a_table Functions, constants and parameters.
 * @return The number.
 */
static Real
tableNumber(const Case::Json& a_value, const OperatorTable& a_table)
{
  if (a_value.is_number()) {
    return a_value.get<Real>();
  }

  return Expression(a_value.get<std::string>(), a_table, {}).evaluate(nullptr);
}

/**
 * @brief Check a number of a table: a number, or a scalar expression of the constants and parameters.
 * @param[in] a_value Number or expression.
 * @param[in] a_table Functions, constants and parameters.
 * @return An empty string if the number is valid, and the error otherwise.
 */
static std::string
checkTableNumber(const Case::Json& a_value, const OperatorTable& a_table)
{
  if (a_value.is_number()) {
    return "";
  }

  if (!(a_value.is_string())) {
    return "expected a number or an expression";
  }

  const std::string error = Expression::validate(a_value.get<std::string>(), a_table, {});

  if (!(error.empty())) {
    return error;
  }

  if (Expression(a_value.get<std::string>(), a_table, {}).shape() != Expression::Shape::Scalar) {
    return "expected a scalar";
  }

  return "";
}

/**
 * @brief The abscissa expression of a table: its of key, or the single scalar variable.
 * @param[in] a_setting   The setting.
 * @param[in] a_variables Variables the caller binds.
 * @return The expression, or an empty string if there is none.
 */
std::string
abscissaOf(const Case::Json& a_setting, const std::vector<Expression::Variable>& a_variables)
{
  if (a_setting.contains("of") && a_setting["of"].is_string()) {
    return a_setting["of"].get<std::string>();
  }

  if (a_variables.size() == 1 && a_variables[0].second == Expression::Shape::Scalar) {
    return a_variables[0].first;
  }

  return "";
}
} // namespace

FunctionSetting::FunctionSetting(const Json&                  a_setting,
                                 const std::string&           a_path,
                                 const OperatorTable&         a_table,
                                 const std::vector<Variable>& a_variables)
  : m_shape(Expression::Shape::Scalar), m_value{0.0, 0.0, 0.0}
{
  const std::vector<std::string> errors = check(a_setting, a_path, a_table, a_variables);

  if (!(errors.empty())) {
    std::string message = "FunctionSetting - the case is not valid:";

    for (const auto& error : errors) {
      message += "\n    " + error;
    }

    MayDay::Error(message.c_str());
  }

  m_kind = a_setting["kind"].get<std::string>();

  if (m_kind == "constant") {
    if (a_setting["value"].is_array()) {
      m_shape = Expression::Shape::Vector;

      for (int i = 0; i < 3; i++) {
        m_value[i] = a_setting["value"][i].get<Real>();
      }

      if (SpaceDim < 3 && m_value[2] != 0.0) {
        pout() << "FunctionSetting - " << a_path << ".value: the third component is ignored in 2D" << std::endl;
      }
    }
    else {
      m_value[0] = a_setting["value"].get<Real>();
    }
  }
  else if (m_kind == "expression") {
    m_expression = std::make_shared<const Expression>(a_setting["expr"].get<std::string>(), a_table, a_variables);
    m_shape      = m_expression->shape();
  }
  else if (m_kind == "table") {
    m_expression = std::make_shared<const Expression>(abscissaOf(a_setting, a_variables), a_table, a_variables);

    const std::string file    = a_setting["file"].get<std::string>();
    const int         xColumn = a_setting.contains("columns") ? a_setting["columns"][0].get<int>() : 0;
    const int         yColumn = a_setting.contains("columns") ? a_setting["columns"][1].get<int>() : 1;

    const std::ifstream exists(file);

    if (!(exists.good())) {
      MayDay::Error(("FunctionSetting - " + a_path + ".file: cannot read '" + file + "'").c_str());
    }

    if (a_setting.contains("header")) {
      m_table = DataParser::fractionalFileReadASCII(file,
                                                    a_setting["header"].get<std::string>(),
                                                    "",
                                                    xColumn,
                                                    yColumn,
                                                    std::vector<char>{'#', '/'});
    }
    else {
      m_table = DataParser::simpleFileReadASCII(file, xColumn, yColumn, std::vector<char>{'#', '/'});
    }

    if (a_setting.contains("scale")) {
      m_table.scale<0>(tableNumber(a_setting["scale"][0], a_table));
      m_table.scale<1>(tableNumber(a_setting["scale"][1], a_table));
    }

    if (a_setting.contains("range")) {
      m_table.truncate(tableNumber(a_setting["range"][0], a_table), tableNumber(a_setting["range"][1], a_table), 0);
    }

    if (m_table.getRawData().size() < 2) {
      MayDay::Error(("FunctionSetting - " + a_path + ": the table from '" + file +
                     "' has fewer than two rows after reading the columns, the header and the range")
                      .c_str());
    }

    const std::string spacing = a_setting.contains("spacing") ? a_setting["spacing"].get<std::string>() : "uniform";
    const int         points  = a_setting.contains("points") ? a_setting["points"].get<int>() : 1000;

    m_table.prepareTable(0,
                         static_cast<size_t>(points),
                         spacing == "exponential" ? LookupTable::Spacing::Exponential : LookupTable::Spacing::Uniform);

    if (a_setting.contains("dump")) {
      m_table.writeStructuredData(a_setting["dump"].get<std::string>());
    }
  }
}

FunctionSetting::~FunctionSetting() noexcept
{}

std::vector<std::string>
FunctionSetting::check(const Json&                  a_setting,
                       const std::string&           a_path,
                       const OperatorTable&         a_table,
                       const std::vector<Variable>& a_variables)
{
  std::vector<std::string> errors;

  if (!(a_setting.is_object()) || !(a_setting.contains("kind")) || !(a_setting["kind"].is_string())) {
    errors.emplace_back(a_path + ": expected an object with a kind: constant, expression or table");

    return errors;
  }

  const std::string              kind = a_setting["kind"].get<std::string>();
  const std::vector<std::string> keys = keysOf(kind);

  if (keys.empty()) {
    errors.emplace_back(a_path + ".kind: '" + kind + "' is not constant, expression or table");

    return errors;
  }

  for (const auto& [key, value] : a_setting.items()) {
    if (std::find(keys.begin(), keys.end(), key) == keys.end()) {
      errors.emplace_back(a_path + "." + key + ": not a key of a " + kind + " function");
    }
  }

  if (kind == "constant") {
    const auto isVector = [&a_setting]() -> bool {
      const Json& value = a_setting["value"];

      return value.is_array() && value.size() == 3 && value[0].is_number() && value[1].is_number() &&
             value[2].is_number();
    };

    if (!(a_setting.contains("value")) || !(a_setting["value"].is_number() || isVector())) {
      errors.emplace_back(a_path + ".value: expected a number or a list of three numbers");
    }
  }
  else if (kind == "expression") {
    if (!(a_setting.contains("expr")) || !(a_setting["expr"].is_string())) {
      errors.emplace_back(a_path + ".expr: expected an expression");
    }
    else {
      const std::string error = Expression::validate(a_setting["expr"].get<std::string>(), a_table, a_variables);

      if (!(error.empty())) {
        errors.emplace_back(a_path + ".expr: " + error);
      }
    }
  }
  else if (kind == "table") {
    if (!(a_setting.contains("file")) || !(a_setting["file"].is_string())) {
      errors.emplace_back(a_path + ".file: expected a file name");
    }

    const std::string abscissa = abscissaOf(a_setting, a_variables);

    if (a_setting.contains("of") && !(a_setting["of"].is_string())) {
      errors.emplace_back(a_path + ".of: expected an expression");
    }
    else if (abscissa.empty()) {
      errors.emplace_back(a_path + ".of: expected the expression the table is a function of");
    }
    else {
      const std::string error = Expression::validate(abscissa, a_table, a_variables);

      if (!(error.empty())) {
        errors.emplace_back(a_path + ".of: " + error);
      }
      else if (Expression(abscissa, a_table, a_variables).shape() != Expression::Shape::Scalar) {
        errors.emplace_back(a_path + ".of: expected a scalar expression");
      }
    }

    if (a_setting.contains("columns") &&
        !(a_setting["columns"].is_array() && a_setting["columns"].size() == 2 &&
          a_setting["columns"][0].is_number_integer() && a_setting["columns"][1].is_number_integer() &&
          a_setting["columns"][0].get<int>() >= 0 && a_setting["columns"][1].get<int>() >= 0)) {
      errors.emplace_back(a_path + ".columns: expected two column indices of at least 0");
    }

    for (const std::string key : {"scale", "range"}) {
      if (a_setting.contains(key)) {
        if (!(a_setting[key].is_array() && a_setting[key].size() == 2)) {
          errors.emplace_back(a_path + "." + key + ": expected two numbers or expressions");
        }
        else {
          for (int i = 0; i < 2; i++) {
            const std::string error = checkTableNumber(a_setting[key][i], a_table);

            if (!(error.empty())) {
              errors.emplace_back(a_path + "." + key + "." + std::to_string(i) + ": " + error);
            }
          }
        }
      }
    }

    if (a_setting.contains("header") && !(a_setting["header"].is_string())) {
      errors.emplace_back(a_path + ".header: expected a string");
    }

    if (a_setting.contains("spacing") &&
        !(a_setting["spacing"] == "uniform" || a_setting["spacing"] == "exponential")) {
      errors.emplace_back(a_path + ".spacing: expected uniform or exponential");
    }

    if (a_setting.contains("points") &&
        !(a_setting["points"].is_number_integer() && a_setting["points"].get<int>() >= 2)) {
      errors.emplace_back(a_path + ".points: expected an integer of at least 2");
    }

    if (a_setting.contains("dump") && !(a_setting["dump"].is_string())) {
      errors.emplace_back(a_path + ".dump: expected a file name");
    }
  }

  return errors;
}

FunctionSetting::Json
FunctionSetting::schema(const std::string& a_description)
{
  const Json pair = {{"type", "array"}, {"items", {{"type", {"number", "string"}}}}, {"minItems", 2}, {"maxItems", 2}};

  const Json constant = {
    {"title", "constant"},
    {"type", "object"},
    {"properties",
     {{"kind", {{"enum", {"constant"}}}},
      {"value",
       {{"oneOf",
         {{{"type", "number"}},
          {{"type", "array"}, {"items", {{"type", "number"}}}, {"minItems", 3}, {"maxItems", 3}}}}}}}},
    {"required", {"kind", "value"}},
    {"additionalProperties", false}};

  const Json expression = {{"title", "expression"},
                           {"type", "object"},
                           {"properties", {{"kind", {{"enum", {"expression"}}}}, {"expr", {{"type", "string"}}}}},
                           {"required", {"kind", "expr"}},
                           {"additionalProperties", false}};

  Json tableProperties = Json::object();

  tableProperties["kind"]    = {{"enum", {"table"}}};
  tableProperties["file"]    = {{"type", "string"}, {"description", "Data file."}};
  tableProperties["of"]      = {{"type", "string"}, {"description", "Expression the table is a function of."}};
  tableProperties["columns"] = {{"type", "array"},
                                {"items", {{"type", "integer"}, {"minimum", 0}}},
                                {"minItems", 2},
                                {"maxItems", 2},
                                {"default", {0, 1}},
                                {"description", "Columns of the abscissa and the value."}};
  tableProperties["scale"]   = pair;
  tableProperties
    ["scale"]
    ["description"] = "Factors the two columns are multiplied by: numbers, or expressions of the constants and parameters.";
  tableProperties["header"] = {{"type", "string"}, {"description", "The data start after the line equal to this."}};
  tableProperties["range"]  = pair;
  tableProperties["range"]["description"] =
    "Rows whose scaled abscissa is outside this range are dropped: numbers, or expressions of the constants and parameters.";
  tableProperties["spacing"] = {{"enum", {"uniform", "exponential"}}, {"default", "uniform"}};
  tableProperties["points"]  = {{"type", "integer"}, {"minimum", 2}, {"default", 1000}};
  tableProperties["dump"]    = {{"type", "string"}, {"description", "File the resampled table is written to."}};

  const Json table = {{"title", "table"},
                      {"type", "object"},
                      {"properties", tableProperties},
                      {"required", {"kind", "file"}},
                      {"additionalProperties", false}};

  return {{"description", a_description}, {"oneOf", {constant, expression, table}}};
}

Expression::Shape
FunctionSetting::shape() const noexcept
{
  return m_shape;
}

Real
FunctionSetting::operator()(const Real* a_inputs) const
{
  CH_assert(m_shape == Expression::Shape::Scalar);

  if (m_kind == "constant") {
    return m_value[0];
  }
  else if (m_kind == "expression") {
    return m_expression->evaluate(a_inputs);
  }

  return m_table.interpolate<1>(m_expression->evaluate(a_inputs));
}

void
FunctionSetting::operator()(const Real* a_inputs, Real* a_outputs) const
{
  if (m_shape == Expression::Shape::Scalar) {
    a_outputs[0] = (*this)(a_inputs);
  }
  else if (m_kind == "constant") {
    for (int i = 0; i < 3; i++) {
      a_outputs[i] = m_value[i];
    }
  }
  else {
    Real* outputs[3] = {&a_outputs[0], &a_outputs[1], &a_outputs[2]};

    thread_local std::vector<const Real*> inputs;

    inputs.resize(static_cast<size_t>(m_expression->numInputs()));

    for (size_t i = 0; i < inputs.size(); i++) {
      inputs[i] = &a_inputs[i];
    }

    m_expression->evaluate(inputs.data(), outputs, 1);
  }
}

#include <CD_NamespaceFooter.H>
