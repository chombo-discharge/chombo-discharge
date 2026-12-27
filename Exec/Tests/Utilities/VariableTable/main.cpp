/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Unit test for VariableTable.
 * @author Robert Marskar
 */

// Our includes
#include <CD_Driver.H>
#include <CD_VariableTable.H>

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
    MayDay::Error(("VariableTable test failed: " + a_what).c_str());
  }
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  using Kind = VariableTable::Kind;

  // Each plot function records the order it is called in and advances the component by its number of components.
  std::vector<std::string> calls;

  const auto plot = [&calls](const std::string& a_name, const int a_numComp) -> VariableTable::Plot {
    return [&calls, a_name, a_numComp](LevelData<EBCellFAB>&, int& a_comp, const std::string&, const int) -> void {
      calls.emplace_back(a_name);

      a_comp += a_numComp;
    };
  };

  VariableTable table;

  table.add("phi", "V", Kind::Multiphase, Location::Cell::Center, {}, true, plot("phi", 1));
  table.add("rho", "C/m^3", Kind::Cell, Location::Cell::Center, {}, false, plot("rho", 1));
  table.add("E", "V/m", Kind::Multiphase, Location::Cell::Center, {"x", "y", "z"}, true, plot("E", 3));
  table.add("sigma", "C/m^2", Kind::Irregular, Location::Cell::Boundary, {}, true, plot("sigma", 1));
  table.add("hidden", "1", Kind::Cell, Location::Cell::Center, {}, false, VariableTable::Plot());

  expect(table.variables().size() == 5, "the table has five variables");
  expect(table.find("E") != nullptr && table.find("E")->unit == "V/m", "E is found with its unit");
  expect(table.find("sigma")->kind == Kind::Irregular, "sigma is irregular");
  expect(table.find("sigma")->location == Location::Cell::Boundary, "sigma is stored on the boundary");
  expect(table.find("psi") == nullptr, "an unknown name is not found");

  // Only plotted variables count, in the order they were added.
  expect(table.numberOfPlotComponents() == 5, "the plotted variables have five components");

  const Vector<std::string> names = table.plotNames();

  expect(names.size() == 5, "five plot names");
  expect(names[0] == "phi" && names[1] == "E.x" && names[3] == "E.z" && names[4] == "sigma",
         "a scalar is plotted by its name and a component by the name and its label, in the order of the table");

  VariableTable prefixed;

  prefixed.append(table, "stepper");

  expect(prefixed.plotNames()[0] == "stepper.phi" && prefixed.plotNames()[1] == "stepper.E.x",
         "appended variables are plotted by their prefixed names");
  expect(static_cast<int>(VariableTable::vectorComponents().size()) == SpaceDim, "a vector has SpaceDim components");

  LevelData<EBCellFAB> output;

  int comp = 2;

  table.writePlotData(output, comp, "primal", 0);

  expect(comp == 7, "writing advances the component past the plotted components");
  expect(calls == std::vector<std::string>({"phi", "E", "sigma"}), "only plotted variables are written, in order");

  pout() << "VariableTable test passed" << std::endl;

  ChomboDischarge::finalize();

  return 0;
}
