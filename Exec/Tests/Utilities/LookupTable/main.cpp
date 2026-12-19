/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Unit test for LookupTable1D.
 * @author Robert Marskar
 */

#include <CD_Driver.H>
#include <CD_LookupTable.H>
#include <CD_Initialize.H>

using namespace ChomboDischarge;

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the LookupTable test")
                                 .add<std::string>("input_file", "")
                                 .add<int>("num_points", "");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const Case::Json app = applicationBlock();

  std::string inputFile;
  int         numPoints;

  inputFile = applicationOptions().value<std::string>(app, "input_file");
  numPoints = applicationOptions().value<int>(app, "num_points");

  // Create a standard table and regularize it
  LookupTable1D<Real, 4> table;
  for (int i = 0; i < 10; i++) {
    table.addData(1.0 + i, 1.0 + 2 * i, 1.0 + 3.0 * i, 1.0 + 4.0 * i, 1.0 + 5.0 * i);
  }

  table.prepareTable(0, numPoints, LookupTable::Spacing::Uniform);
  table.prepareTable(0, numPoints, LookupTable::Spacing::Exponential);

  // Slice the table.
  LookupTable1D<Real, 3> slicedTable = table.slice<3>(0, 2, 1, 4);

  const auto& rawData    = table.getRawData();
  const auto& slicedData = slicedTable.getRawData();

  CH_assert(rawData.size() == slicedData.size());

  slicedTable.prepareTable(1, numPoints, LookupTable::Spacing::Uniform);
  slicedTable.prepareTable(1, numPoints, LookupTable::Spacing::Exponential);

  const auto interpRow = slicedTable.interpolate(std::numeric_limits<Real>::max());

  ChomboDischarge::finalize();
}
