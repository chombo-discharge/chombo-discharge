/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Unit test for FunctionSetting.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Our includes
#include <CD_Driver.H>
#include <CD_DataParser.H>
#include <CD_FunctionSetting.H>

using namespace ChomboDischarge;

/**
 * @brief Stop the test if a condition does not hold.
 * @param[in] a_condition Condition.
 * @param[in] a_what      What the condition checks.
 */
void
expect(const bool a_condition, const std::string& a_what)
{
  if (!a_condition) {
    MayDay::Error(("FunctionSetting test failed: " + a_what).c_str());
  }
}

/**
 * @brief Check that a setting has an error whose message contains a text.
 * @param[in] a_setting   The setting.
 * @param[in] a_table     Functions, constants and parameters.
 * @param[in] a_variables Variables the caller binds.
 * @param[in] a_text      Text one of the messages contains.
 */
void
expectError(const FunctionSetting::Json&                  a_setting,
            const OperatorTable&                          a_table,
            const std::vector<FunctionSetting::Variable>& a_variables,
            const std::string&                            a_text)
{
  const std::vector<std::string> errors = FunctionSetting::check(a_setting, "app.f", a_table, a_variables);

  bool found = false;

  for (const auto& error : errors) {
    found = found || (error.find(a_text) != std::string::npos);
  }

  expect(found, a_setting.dump() + " has an error containing '" + a_text + "'");
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  using Json = FunctionSetting::Json;
  using S    = OperatorTable::Shape;

  OperatorTable table;

  table.addParameter("U0", 15E3, "Applied voltage");
  table.addParameter("tau", 1E-9, "Rise time");

  const std::vector<FunctionSetting::Variable> time = {{"t", S::Scalar}};

  const Real t = 2.5E-9;

  // A constant.
  {
    const FunctionSetting f(Json::parse(R"j({"kind": "constant", "value": 0.01})j"), "app.f", table, time);

    expect(f(&t) == 0.01, "a constant is its value");
  }

  // An expression of the caller's variable and the case's parameters.
  {
    const FunctionSetting f(Json::parse(R"j({"kind": "expression", "expr": "U0 * (1 - exp(-t / tau))"})j"),
                            "app.f",
                            table,
                            time);

    expect(f(&t) == 15E3 * (1.0 - std::exp(-t / 1E-9)), "an expression is evaluated");
  }

  // A table with a header, columns, scale, range, exponential spacing and an abscissa expression. It is the same
  // table as one built directly.
  {
    const FunctionSetting f(Json::parse(R"j({"kind": "table", "file": "table.dat", "header": "E/N (Td)    alpha    eta",
                                            "columns": [0, 2], "scale": [1, 2], "range": [2, 500],
                                            "spacing": "exponential", "points": 50, "of": "t * 1E10"})j"),
                            "app.f",
                            table,
                            time);

    LookupTable1D<Real, 1> direct = DataParser::fractionalFileReadASCII("table.dat",
                                                                        "E/N (Td)    alpha    eta",
                                                                        "",
                                                                        0,
                                                                        2);

    direct.scale<0>(1.0);
    direct.scale<1>(2.0);
    direct.truncate(2.0, 500.0, 0);
    direct.prepareTable(0, 50, LookupTable::Spacing::Exponential);

    for (const Real x : {0.5, 2.0, 7.3, 25.0, 99.0, 250.0, 500.0, 2000.0}) {
      const Real at = x * 1E-10;

      expect(f(&at) == direct.interpolate<1>(at * 1E10),
             "a table equals the table built directly at " + std::to_string(x));
    }
  }

  // A table of the caller's only variable, with the default columns, scale, range and spacing.
  {
    const FunctionSetting f(Json::parse(R"j({"kind": "table", "file": "plain.dat"})j"), "app.f", table, time);

    LookupTable1D<Real, 1> direct = DataParser::simpleFileReadASCII("plain.dat", 0, 1);

    direct.prepareTable(0, 1000, LookupTable::Spacing::Uniform);

    for (const Real x : {-1.0, 0.0, 0.25, 1.0, 1.5, 2.0, 3.0}) {
      expect(f(&x) == direct.interpolate<1>(x), "a table of t equals the table built directly at " + std::to_string(x));
    }

    expect(f(std::vector<Real>{-1.0}.data()) == 1.0, "a table takes its first value before its start");
    expect(f(std::vector<Real>{3.0}.data()) == 7.0, "a table takes its last value after its end");
  }

  // Errors.
  const std::vector<FunctionSetting::Variable> two = {{"t", S::Scalar}, {"x", S::Scalar}};

  expectError(Json::parse(R"j(0.01)j"), table, time, "expected an object with a kind");
  expectError(Json::parse(R"j({"kind": "spline"})j"), table, time, "is not constant, expression or table");
  expectError(Json::parse(R"j({"kind": "constant", "value": 1, "expr": "t"})j"), table, time, "app.f.expr: not a key");
  expectError(Json::parse(R"j({"kind": "constant", "value": "1"})j"), table, time, "app.f.value: expected a number");
  expectError(Json::parse(R"j({"kind": "expression", "expr": "t +"})j"), table, time, "app.f.expr:");
  expectError(Json::parse(R"j({"kind": "expression", "expr": "y"})j"), table, time, "app.f.expr:");
  expectError(Json::parse(R"j({"kind": "table"})j"), table, time, "app.f.file: expected a file name");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat"})j"),
              table,
              two,
              "app.f.of: expected the expression");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "of": "q"})j"), table, time, "app.f.of:");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "columns": [0]})j"),
              table,
              time,
              "app.f.columns: expected two column indices");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "range": [0]})j"),
              table,
              time,
              "app.f.range: expected two numbers or expressions");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "range": [0, "t"]})j"),
              table,
              time,
              "app.f.range.1:");
  expect(FunctionSetting::check(Json::parse(R"j({"kind": "table", "file": "plain.dat", "range": [0, "2 * 0.5"]})j"),
                                "app.f",
                                table,
                                time)
           .empty(),
         "a table range may be a constant expression");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "spacing": "log"})j"),
              table,
              time,
              "app.f.spacing: expected uniform or exponential");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "points": 1})j"),
              table,
              time,
              "app.f.points: expected an integer of at least 2");

  expect(FunctionSetting::check(Json::parse(R"j({"kind": "table", "file": "plain.dat", "of": "t + x"})j"),
                                "app.f",
                                table,
                                two)
           .empty(),
         "a table of an expression of two variables is valid");

  const std::vector<FunctionSetting::Variable> withVector = {{"t", S::Scalar}, {"p", S::Vector}};

  expect(FunctionSetting::check(Json::parse(R"j({"kind": "table", "file": "plain.dat", "of": "p"})j"),
                                "app.f",
                                table,
                                withVector)
             .at(0)
             .find("app.f.of: expected a scalar expression") != std::string::npos,
         "a table of a vector expression is invalid");

  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "of": 5})j"),
              table,
              time,
              "app.f.of: expected an expression");
  expectError(Json::parse(R"j({"kind": "table", "file": "plain.dat", "columns": [-1, 1]})j"),
              table,
              time,
              "app.f.columns: expected two column indices of at least 0");

  // The schema has one alternative per kind.
  const Json schema = FunctionSetting::schema("Applied voltage.");

  expect(schema["oneOf"].size() == 3, "the schema has three alternatives");
  expect(schema["oneOf"][2]["properties"]["kind"]["enum"][0] == "table", "the third alternative is the table");

  pout() << "FunctionSetting test passed" << std::endl;

  ChomboDischarge::finalize();

  return 0;
}
