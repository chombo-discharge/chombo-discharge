/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Unit test for Options.
 * @author Robert Marskar
 */

// Our includes
#include <CD_Driver.H>
#include <CD_Options.H>

using namespace ChomboDischarge;

/**
 * @brief A class with one option of each type.
 */
class Example
{
public:
  /**
   * @brief Its options table.
   * @return The table.
   */
  static const Options&
  options()
  {
    static const Options table = Options("example", "Options of every type")
                                   .add(&Example::m_flag, "flag", "A bool")
                                   .defaultValue(false)
                                   .add(&Example::m_count, "count", "An int")
                                   .minimum(0)
                                   .maximum(10)
                                   .add(&Example::m_scale, "scale", "A Real")
                                   .defaultValue(1.5)
                                   .unit("m")
                                   .runtime()
                                   .add(&Example::m_method, "method", "A string")
                                   .defaultValue(std::string("mc"))
                                   .choices({"mc", "minmod", "superbee"})
                                   .advanced()
                                   .add(&Example::m_origin, "origin", "A RealVect")
                                   .defaultValue(RealVect::Zero)
                                   .add(&Example::m_cells, "cells", "An IntVect")
                                   .add(&Example::m_ratios, "ratios", "A list of ints")
                                   .defaultValue(std::vector<int>{2, 2})
                                   .minimum(2);

    return table;
  }

  /**
   * @brief A bool.
   */
  bool m_flag = true;

  /**
   * @brief An int.
   */
  int m_count = -1;

  /**
   * @brief A Real.
   */
  Real m_scale = 0.0;

  /**
   * @brief A string.
   */
  std::string m_method;

  /**
   * @brief A RealVect.
   */
  RealVect m_origin = RealVect::Unit;

  /**
   * @brief An IntVect.
   */
  IntVect m_cells = IntVect::Zero;

  /**
   * @brief A list of ints.
   */
  std::vector<int> m_ratios;
};

/**
 * @brief Options that are not bound to members, with an optional option and a nested block.
 * @return The table.
 */
const Options&
unboundOptions()
{
  static const Options nested = Options("inner", "A nested block")
                                  .add<int>("verbosity", "An int")
                                  .defaultValue(-1)
                                  .add<RealVect>("lo", "A RealVect")
                                  .defaultValue(RealVect::Zero);

  static const Options box = Options("box", "A block of a list")
                               .add<int>("depth", "An int")
                               .add<std::vector<Real>>("lo", "A list of Reals")
                               .defaultValue(std::vector<Real>{});

  static const Options table = Options("outer", "Unbound options")
                                 .add<Real>("length", "A Real")
                                 .defaultValue(2.0)
                                 .runtime()
                                 .add<int>("depth", "An optional int")
                                 .optional()
                                 .add<std::string>("name", "A string")
                                 .defaultValue(std::string("none"))
                                 .add<std::vector<int>>("sizes", "A list of ints")
                                 .defaultValue(std::vector<int>{})
                                 .block("inner", nested)
                                 .list("boxes", box, "A list of blocks")
                                 .add<Options::Json>("params", "A map")
                                 .defaultValue(Options::Json::object())
                                 .object("solver", "A block another class reads")
                                 .optional()
                                 .functions("source", "A function setting or a list of them")
                                 .optional();

  return table;
}

/**
 * @brief Stop the test if a condition does not hold.
 * @param[in] a_condition Condition.
 * @param[in] a_what      What the condition checks.
 */
void
expect(const bool a_condition, const std::string& a_what)
{
  if (!a_condition) {
    MayDay::Error(("Options test failed: " + a_what).c_str());
  }
}

/**
 * @brief Check that a block gives exactly one error, containing a given text.
 * @param[in] a_block Block.
 * @param[in] a_text  Text the error contains.
 */
void
expectError(const Options::Json& a_block, const std::string& a_text)
{
  const std::vector<std::string> errors = Example::options().check(a_block, "example");

  expect(errors.size() == 1, "one error for " + a_block.dump() + ", got " + std::to_string(errors.size()));
  expect(errors[0].find(a_text) != std::string::npos, "'" + errors[0] + "' contains '" + a_text + "'");
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  using Json = Options::Json;

  // Reading sets the given options and the defaults of the others.
  const Json block = Json::parse(R"({"count": 4, "cells": [8, 16, 32], "method": "minmod", "ratios": [2, 4]})");

  Example example;

  Example::options().read(example, block, "example");

  expect(example.m_flag == false, "flag defaults to false");
  expect(example.m_count == 4, "count is read");
  expect(example.m_scale == 1.5, "scale defaults to 1.5");
  expect(example.m_method == "minmod", "method is read");
  expect(example.m_origin == RealVect::Zero, "origin defaults to zero");
  expect(example.m_cells[0] == 8 && example.m_cells[1] == 16, "cells is read");
  expect(example.m_ratios == std::vector<int>({2, 4}), "ratios is read");

  // Errors are reported with the full path.
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 1, "colour": 1})"), "example.colour: not an option");
  expectError(Json::parse(R"({"cells": [8, 8, 8]})"), "example.count: required");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 1.5})"), "expected an integer");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 11})"), "at most 10");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 1, "flag": 1})"), "expected true or false");
  expectError(Json::parse(R"({"cells": [8, 8], "count": 1})"), "expected three integers");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 3000000000})"), "the integer is out of range");
  expectError(Json::parse(R"({"cells": [8, 8, -3000000000], "count": 1})"), "expected three integers");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 1, "method": "upwind"})"), "must be one of mc, minmod");
  expectError(Json::parse(R"({"cells": [8, 8, 8], "count": 1, "ratios": [2, 1]})"), "element 1: must be at least 2");

  // Only runtime options change when the case is re-read.
  Json changed     = block;
  changed["count"] = 5;
  changed["scale"] = 2.5;

  Example::options().readRuntime(example, changed, block, "example");

  expect(example.m_count == 4, "count is not changed while running");
  expect(example.m_scale == 2.5, "scale is changed while running");

  // The schema describes every option.
  const Json schema = Example::options().schema();

  expect(schema["additionalProperties"] == false, "the schema allows no other keys");
  expect(schema["required"] == Json::parse(R"(["count", "cells"])"), "count and cells are required");
  expect(schema["properties"]["scale"]["x-ebg-unit"] == "m", "scale has a unit");
  expect(schema["properties"]["method"]["enum"].size() == 3, "method has three choices");
  expect(schema["properties"]["method"]["x-ebg-level"] == "advanced", "method is advanced");
  expect(schema["properties"]["ratios"]["items"]["minimum"] == 2, "ratios has a minimum per element");
  expect(schema["properties"]["origin"]["default"] == Json::parse("[0.0, 0.0, 0.0]"), "origin has three components");

  // Unbound options are read with value(), optional options may be left out and nested blocks are checked.
  const Options& unbound = unboundOptions();

  const Json outer = Json::parse(R"({"depth": 3, "inner": {"verbosity": 2}})");

  unbound.validate(outer, "outer");

  expect(unbound.value<Real>(outer, "length") == 2.0, "length defaults to 2");
  expect(unbound.value<int>(outer, "depth") == 3, "depth is read");
  expect(unbound.check(Json::object(), "outer").empty(), "depth and inner may be left out");
  expect(unbound.check(Json::parse(R"({"inner": {"colour": 1}})"), "outer").size() == 1, "inner is checked");
  expect(unbound.check(Json::parse(R"({"inner": {"colour": 1}})"), "outer")[0].find("outer.inner.colour") == 0,
         "errors in inner have the full path");

  const Json outerSchema = unbound.schema();

  expect(!(outerSchema.contains("required")), "no option of outer is required");
  expect(outerSchema["properties"]["inner"]["properties"]["verbosity"]["default"] == -1, "inner has a schema");

  // A full block holds a list of blocks and a map.
  const Json full = Json::parse(R"({"length": 4.5,
                                    "name": "two words",
                                    "sizes": [1, 2, 3],
                                    "inner": {"verbosity": 5, "lo": [1.0, 2.0, 0.0]},
                                    "boxes": [{"depth": 3}, {"depth": 7, "lo": [0.5]}],
                                    "params": {"radius": 0.25, "name": "wire", "sizes": [1, 2]}})");

  expect(unbound.check(full, "outer").empty(), "the full block is valid");
  expect(unbound.value<Real>(full, "length") == 4.5, "length is read");
  expect(unbound.value<std::string>(full, "name") == "two words", "a string of several words is read");
  expect(unbound.value<std::vector<int>>(full, "sizes") == std::vector<int>({1, 2, 3}), "sizes is read");
  expect(unbound.value<Json>(full, "boxes").size() == 2, "two boxes are read");
  expect(unbound.value<Json>(full, "params")["name"] == "wire", "the map is read");
  expect(unbound.check(Json::parse(R"({"boxes": [{"lo": [1.0]}]})"), "outer")[0] == "outer.boxes[0].depth: required",
         "the blocks of a list are checked");
  expect(unbound.check(Json::parse(R"({"params": {"a": {"b": 1}}})"), "outer").size() == 1, "map values are scalars");
  expect(
    unbound.check(Json::parse(R"({"solver": {"type": "Solver", "*": {"lo": [1, 2], "inner": {"a": 1}}}})"), "outer")
      .empty(),
    "an object holds nested blocks");
  expect(unbound.check(Json::parse(R"({"solver": [1]})"), "outer").size() == 1, "an object is an object");
  expect(unbound.check(Json::parse(R"({"source": {"kind": "constant", "value": 1}})"), "outer").empty(),
         "a function setting is an object");
  expect(unbound.check(Json::parse(R"({"source": [{"kind": "constant", "value": 1}]})"), "outer").empty(),
         "function settings are a list of objects");
  expect(unbound.check(Json::parse(R"({"source": [1]})"), "outer").size() == 1, "function settings are objects");

  // A resolved block holds the default of every option it does not set, in nested blocks and the blocks of lists too.
  const Json resolved = unbound.resolve(Json::parse(R"({"depth": 3,
                                                        "inner": {"verbosity": 2},
                                                        "boxes": [{"depth": 1}],
                                                        "solver": {"type": "Solver"}})"));

  expect(resolved["length"] == 2.0 && resolved["name"] == "none", "resolve adds the defaults");
  expect(resolved["depth"] == 3, "resolve keeps what the block sets");
  expect(resolved["inner"]["verbosity"] == 2 && resolved["inner"]["lo"] == Json::parse("[0.0, 0.0, 0.0]"),
         "resolve adds the defaults of a nested block");
  expect(resolved["boxes"][0]["lo"] == Json::array(), "resolve adds the defaults of the blocks of a list");
  expect(unbound.resolve(Json::object())["inner"]["verbosity"] == -1, "resolve adds a nested block that is not set");
  expect(resolved["solver"] == Json::parse(R"({"type": "Solver"})"), "resolve keeps an object as it is");
  expect(!(resolved.contains("source")), "resolve leaves out an unset option without a default");
  expect(unbound.check(resolved, "outer").empty(), "a resolved block is valid");

  // An optional nested block is resolved if the block sets it, and left out otherwise.
  static const Options
    optionalNested = Options("holder", "A block with an optional nested block").block("inner", unbound).optional();

  expect(!(optionalNested.resolve(Json::object()).contains("inner")), "resolve leaves out an unset optional block");
  expect(optionalNested.resolve(Json::parse(R"({"inner": {}})"))["inner"]["length"] == 2.0,
         "resolve adds the defaults of a set optional block");

  // Whether a path names an option that may be changed while running.
  using Keys = std::vector<std::string>;

  expect(unbound.isRuntime(Keys{"length"}, 0), "length may be changed while running");
  expect(!(unbound.isRuntime(Keys{"name"}, 0)), "name may not be changed while running");
  expect(!(unbound.isRuntime(Keys{"length", "x"}, 0)), "a key below an option is not an option");
  expect(!(unbound.isRuntime(Keys{"sizes", "1"}, 0)), "an element of an option that is not runtime");
  expect(!(unbound.isRuntime(Keys{"boxes", "0", "depth"}, 0)), "an option of a block of a list");
  expect(!(unbound.isRuntime(Keys{"unknown"}, 0)), "an undeclared key is not runtime");
  expect(optionalNested.isRuntime(Keys{"inner", "length"}, 0), "an option of a nested block");
  expect(optionalNested.isRuntime(Keys{"holder", "inner", "length"}, 1), "a path that starts inside the keys");

  pout() << "Options test passed" << endl;

  ChomboDischarge::finalize();
}
