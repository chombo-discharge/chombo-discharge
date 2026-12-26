/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Unit test for Expression and OperatorTable.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Our includes
#include <CD_Driver.H>
#include <CD_Expression.H>
#include <CD_Units.H>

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
    MayDay::Error(("Expression test failed: " + a_what).c_str());
  }
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  using S = OperatorTable::Shape;

  OperatorTable table;

  table.addParameter("U0", 15E3, "Applied voltage");

  const std::vector<Expression::Variable> variables = {{"t", S::Scalar},
                                                       {"stepper.field.E", S::Vector},
                                                       {"e.n", S::Scalar}};

  // Values of the variables at one point: t, E (three components), e.n.
  const Real t    = 2.5E-9;
  const Real E[3] = {3.0E6, -4.0E6, 0.0};
  const Real n    = 1.0E18;

  const Real point[] = {t, E[0], E[1], E[2], n};

  const auto value = [&](const std::string& text) -> Real {
    return Expression(text, table, variables).evaluate(point);
  };

  // Precedence and associativity.
  expect(value("1 + 2 * 3 ^ 2") == 19.0, "1 + 2 * 3 ^ 2 is 19");
  expect(value("-2 ^ 2") == -4.0, "-2 ^ 2 is -4");
  expect(value("2 ^ 3 ^ 2") == 512.0, "2 ^ 3 ^ 2 is 512");
  expect(value("(1 + 2) * 3") == 9.0, "(1 + 2) * 3 is 9");
  expect(value("10 - 4 - 3") == 3.0, "10 - 4 - 3 is 3");
  expect(value("8 / 4 / 2") == 1.0, "8 / 4 / 2 is 1");

  // Comparisons, logic and if.
  expect(value("t > 1E-9") == 1.0, "t > 1E-9");
  expect(value("t > 1E-9 && e.n < 1E17") == 0.0, "t > 1E-9 && e.n < 1E17 is false");
  expect(value("t > 1E-9 || e.n < 1E17") == 1.0, "t > 1E-9 || e.n < 1E17 is true");
  expect(value("!(t > 1E-9)") == 0.0, "!(t > 1E-9) is false");
  expect(value("t != t") == 0.0, "t != t is false");
  expect(value("if(t >= 2.5E-9, 7, 8)") == 7.0, "if picks its second argument");

  // Functions give the same results as the C++ functions they call.
  expect(value("exp(-t / 1E-9)") == std::exp(-t / 1E-9), "exp");
  expect(value("log(e.n)") == std::log(n), "log");
  expect(value("sqrt(e.n)") == std::sqrt(n), "sqrt");
  expect(value("abs(stepper.field.E.y)") == std::abs(E[1]), "abs of a component");
  expect(value("step(-1) + step(0)") == 1.0, "step");
  expect(value("pow(t, 0.5)") == std::pow(t, 0.5), "pow");
  expect(value("min(1, 2) + max(1, 2)") == 3.0, "min and max");

  // Constants and parameters.
  expect(value("qe") == Units::Qe, "qe");
  expect(value("U0 * (1 - exp(-t / 1E-9))") == 15E3 * (1.0 - std::exp(-t / 1E-9)), "a voltage expression");

  // Vectors.
  expect(value("norm(stepper.field.E)") == std::sqrt(E[0] * E[0] + E[1] * E[1] + E[2] * E[2]), "norm");
  expect(value("dot(stepper.field.E, 2 * stepper.field.E)") ==
           E[0] * (2 * E[0]) + E[1] * (2 * E[1]) + E[2] * (2 * E[2]),
         "dot and scalar times vector");
  expect(Expression("stepper.field.E / 2", table, variables).shape() == S::Vector, "vector / scalar is a vector");

  // The variables an expression uses.
  const Expression uses("norm(stepper.field.E) * t", table, variables);

  expect(uses.usedVariables() == std::vector<std::string>({"t", "stepper.field.E"}), "used variables");

  // A batch gives the same result as one point at a time, bit for bit.
  const int  numPoints = 1000;
  const auto text = std::string("if(norm(stepper.field.E) > 1E6, e.n * exp(-U0 / norm(stepper.field.E)), 0) + t ^ 2");

  const Expression batch(text, table, variables);

  std::vector<std::vector<Real>> lanes(batch.numInputs(), std::vector<Real>(numPoints));

  for (int i = 0; i < numPoints; i++) {
    lanes[0][i] = 1E-9 * i;
    lanes[1][i] = 1E4 * (i - 300);
    lanes[2][i] = 3E3 * i;
    lanes[3][i] = 0.0;
    lanes[4][i] = 1E15 * (1 + i % 7);
  }

  std::vector<const Real*> inputs;

  for (const auto& lane : lanes) {
    inputs.emplace_back(lane.data());
  }

  std::vector<Real> results(numPoints);
  Real*             outputs[] = {results.data()};

  batch.evaluate(inputs.data(), outputs, numPoints);

  for (int i = 0; i < numPoints; i++) {
    const Real single[] = {lanes[0][i], lanes[1][i], lanes[2][i], lanes[3][i], lanes[4][i]};

    expect(batch.evaluate(single) == results[i], "a batch matches one point at a time");
  }

  // Errors.
  const auto expectInvalid = [&](const std::string& text, const std::string& error) {
    const std::string message = Expression::validate(text, table, variables);

    expect(message.find(error) != std::string::npos, "'" + text + "' gives '" + error + "', not '" + message + "'");
  };

  expectInvalid("t + foo", "unknown name 'foo'");
  expectInvalid("norm(t)", "norm needs vectors");
  expectInvalid("min(t)", "min takes 2 arguments, not 1");
  expectInvalid("1 +", "unexpected end");
  expectInvalid("(1 + 2", "expected ')'");
  expectInvalid("stepper.field.E > 1", "> needs scalars");
  expectInvalid("if(stepper.field.E, 1, 2)", "the condition of if must be a scalar");
  expectInvalid("t t", "unexpected 't'");
  expectInvalid("qe(1)", "'qe' is not a function");
  expectInvalid("exp", "needs arguments");

  expect(!(Expression::validate("1", table, {{"pi", S::Scalar}}).empty()), "a variable may not take a constant's name");

  pout() << "Expression test passed" << endl;

  ChomboDischarge::finalize();
}
