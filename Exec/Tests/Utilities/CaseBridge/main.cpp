/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Checks that a case flattens into the same ParmParse table as the input file it was converted from, and that
 *         the blocks of the classes that read the case equal those built from the input file.
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <tuple>
#include <utility>
#include <vector>

// Our includes
#include <CD_Driver.H>
#include <CD_Case.H>
#include <CD_ParmParseBridge.H>
#include <CD_Random.H>
#include <CD_FieldSolverMG.H>
#include <CD_CdrCTU.H>

using namespace ChomboDischarge;

/**
 * @brief The classes that read their options from the case: the path of their block, their options and their
 * ParmParse prefix. The keys under the prefixes of Realm and PhaseRealm belong to the mesh block, and those of
 * PolyhedralGeometryShop and ScanShop to the geometry block. A block with a type names the class that reads it.
 * @return The blocks.
 */
std::vector<std::tuple<std::string, const Options*, std::string>>
portedBlocks()
{
  return {{"driver", &Driver::options(), "Driver"},
          {"mesh", &AmrMesh::options(), "AmrMesh"},
          {"random", &Random::options(), "Random"},
          {"geometry", &ComputationalGeometry::options(), "ComputationalGeometry"},
          {"stepper.field", &FieldSolverMG::options(), "FieldSolverMG"},
          {"stepper.cdr", &CdrCTU::options(), "CdrCTU"}};
}

/**
 * @brief The entries of ParmParse's table, each name with the tokens of its last definition, sorted by name.
 * @return The entries.
 */
std::vector<std::pair<std::string, std::vector<std::string>>>
tableEntries()
{
  ParmParse pp;

  std::vector<std::string> names = ParmParse::unqueriedNames();

  std::sort(names.begin(), names.end());
  names.erase(std::unique(names.begin(), names.end()), names.end());

  std::vector<std::pair<std::string, std::vector<std::string>>> entries;

  for (const auto& name : names) {
    bool ported = false;

    for (const auto& prefix : {"Driver.",
                               "AmrMesh.",
                               "Random.",
                               "Realm.",
                               "PhaseRealm.",
                               "ComputationalGeometry.",
                               "PolyhedralGeometryShop.",
                               "ScanShop."}) {
      ported = ported || name.rfind(prefix, 0) == 0;
    }

    if (ported) {
      continue;
    }

    std::vector<std::string> tokens;

    pp.getarr(name.c_str(), tokens, 0, pp.countval(name.c_str()));

    entries.emplace_back(name, tokens);
  }

  return entries;
}

/**
 * @brief Check whether two tokens hold the same value: the same text, or numbers that read as the same double.
 * @param[in] a_a A token.
 * @param[in] a_b Another token.
 * @return True if the tokens hold the same value.
 */
bool
sameToken(const std::string& a_a, const std::string& a_b)
{
  if (a_a == a_b) {
    return true;
  }

  char* endA = nullptr;
  char* endB = nullptr;

  const double a = std::strtod(a_a.c_str(), &endA);
  const double b = std::strtod(a_b.c_str(), &endB);

  return *endA == '\0' && *endB == '\0' && !a_a.empty() && !a_b.empty() && a == b;
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  ParmParse pp("CaseBridge");

  // Pairs of an input file and the case converted from it.
  std::vector<std::string> pairs;

  pp.getarr("pairs", pairs, 0, pp.countval("pairs"));

  if (pairs.size() % 2 != 0) {
    MayDay::Error("CaseBridge.pairs must hold pairs of an input file and a case file");
  }

  int numFailed = 0;

  for (std::size_t i = 0; i < pairs.size(); i += 2) {
    const std::string& inputFile = pairs[i];
    const std::string& caseFile  = pairs[i + 1];

    // The input file is read as text, so that the command-line arguments are not appended to its table.
    std::ifstream     file(inputFile);
    std::stringstream contents;

    if (!file.good()) {
      MayDay::Error(("CaseBridge - could not read " + inputFile).c_str());
    }

    contents << file.rdbuf();

    pp.redefineFromText(contents.str());

    const auto expected = tableEntries();

    const Case theCase(caseFile, std::vector<std::string>());

    std::vector<std::string> differences;

    // The classes that read their options from the case get a block built from the input file, which must equal the
    // block of the case.
    for (const auto& [path, options, prefix] : portedBlocks()) {
      const Case::Json fromInputs = options->fromParmParse(prefix);
      std::string      pointer    = "/" + path;

      std::replace(pointer.begin(), pointer.end(), '.', '/');

      const Case::Json::json_pointer ptr(pointer);

      Case::Json fromCase = theCase.json().contains(ptr) ? theCase.json()[ptr] : Case::Json::object();

      fromCase.erase("type");

      // The options of a role of species apply to every species, and are under "*".
      if (fromCase.contains("*")) {
        fromCase = Case::Json(fromCase["*"]);
      }

      // The order of the keys differs between the input file and the case, so the blocks are compared without it.
      if (nlohmann::json::parse(fromInputs.dump()) != nlohmann::json::parse(fromCase.dump())) {
        differences.emplace_back(path + " differs: " + fromInputs.dump() + " from the input file, " + fromCase.dump() +
                                 " in the case");
      }
    }

    pp.redefineFromText(ParmParseBridge::flatten(theCase.json()));

    const auto flattened = tableEntries();

    for (const auto& [name, tokens] : expected) {
      // The geometry params are read from the case, not from the table; the geometry block above compares them.
      if (name.rfind("ComputationalGeometry.param.", 0) == 0) {
        continue;
      }

      const auto it = std::find_if(flattened.begin(), flattened.end(), [&name = name](const auto& e) {
        return e.first == name;
      });

      if (it == flattened.end()) {
        differences.emplace_back(name + " is missing from the case");
      }
      else if (it->second.size() != tokens.size() ||
               !std::equal(tokens.begin(), tokens.end(), it->second.begin(), sameToken)) {
        differences.emplace_back(name + " differs");
      }
    }

    for (const auto& [name, tokens] : flattened) {
      const auto it = std::find_if(expected.begin(), expected.end(), [&name = name](const auto& e) {
        return e.first == name;
      });

      if (it == expected.end()) {
        differences.emplace_back(name + " is not in the input file");
      }
    }

    pout() << inputFile << " and " << caseFile << ": " << (differences.empty() ? "same table" : "DIFFERENT TABLES")
           << endl;

    for (const auto& d : differences) {
      pout() << "    " << d << endl;
    }

    if (!differences.empty()) {
      numFailed++;
    }
  }

  if (numFailed > 0) {
    MayDay::Error(("CaseBridge - " + std::to_string(numFailed) + " case(s) flatten into a different table").c_str());
  }

  ChomboDischarge::finalize();
}
