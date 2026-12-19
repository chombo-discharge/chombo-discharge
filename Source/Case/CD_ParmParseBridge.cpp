/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ParmParseBridge.cpp
 * @brief  Implementation of CD_ParmParseBridge.H
 * @author Robert Marskar
 */

// Std includes
#include <charconv>
#include <utility>
#include <vector>

// Chombo includes
#include <MayDay.H>
#include <ParmParse.H>
#include <SPMD.H>
#include <parstream.H>

// Our includes
#include <CD_ParmParseBridge.H>
#include <CD_NamespaceHeader.H>

namespace ParmParseBridge {

/**
 * @brief The flattened keys and the case paths they came from, in the order they were written.
 */
static std::vector<std::pair<std::string, std::string>> s_keys;

/**
 * @brief Format a scalar as a ParmParse token.
 * @param[in] a_value Value.
 * @param[in] a_path  Case path of the value, for error messages.
 * @return The token.
 */
static std::string
token(const Case::Json& a_value, const std::string& a_path)
{
  if (a_value.is_boolean()) {
    return a_value.get<bool>() ? "true" : "false";
  }
  else if (a_value.is_number_integer()) {
    return a_value.dump();
  }
  else if (a_value.is_number_float()) {
    char buffer[64];

    const auto result = std::to_chars(buffer, buffer + sizeof(buffer), a_value.get<double>());

    return std::string(buffer, result.ptr);
  }
  else if (a_value.is_string()) {
    const std::string str = a_value.get<std::string>();

    if (str.empty() || str.find_first_of(" \t\n\r") != std::string::npos) {
      MayDay::Error(("ParmParseBridge - " + a_path + ": a string must be non-empty and contain no whitespace").c_str());
    }

    return str;
  }

  MayDay::Error(("ParmParseBridge - " + a_path + ": expected a number, a string or a boolean").c_str());

  return "";
}

/**
 * @brief Write a key and its value.
 * @param[in,out] a_text  Input file text.
 * @param[in]     a_key   ParmParse key.
 * @param[in]     a_value Scalar or array of scalars.
 * @param[in]     a_path  Case path of the value.
 */
static void
write(std::string& a_text, const std::string& a_key, const Case::Json& a_value, const std::string& a_path)
{
  std::string line = a_key + " =";

  if (a_value.is_array()) {
    if (a_value.empty()) {
      MayDay::Error(("ParmParseBridge - " + a_path + ": empty array").c_str());
    }

    for (std::size_t i = 0; i < a_value.size(); i++) {
      line += " " + token(a_value[i], a_path + "[" + std::to_string(i) + "]");
    }
  }
  else {
    line += " " + token(a_value, a_path);
  }

  a_text += line + "\n";

  s_keys.emplace_back(a_key, a_path);
}

/**
 * @brief Flatten a block whose scalar keys belong to one prefix.
 * @param[in,out] a_text      Input file text.
 * @param[in]     a_block     Block.
 * @param[in]     a_prefix    ParmParse prefix.
 * @param[in]     a_path      Case path of the block.
 * @param[in]     a_skip      Keys of the block that are not options of the prefix.
 */
static void
flattenBlock(std::string&                    a_text,
             const Case::Json&               a_block,
             const std::string&              a_prefix,
             const std::string&              a_path,
             const std::vector<std::string>& a_skip)
{
  if (!(a_block.is_object())) {
    MayDay::Error(("ParmParseBridge - " + a_path + " must be an object").c_str());
  }

  for (const auto& [key, value] : a_block.items()) {
    bool skip = false;

    for (const auto& s : a_skip) {
      skip = skip || (key == s);
    }

    if (skip) {
      continue;
    }

    if (value.is_object()) {
      MayDay::Error(("ParmParseBridge - " + a_path + "." + key + ": unknown block").c_str());
    }

    write(a_text, a_prefix + "." + key, value, a_path + "." + key);
  }
}

/**
 * @brief Get the class named by the type key of a block.
 * @param[in] a_block Block.
 * @param[in] a_path  Case path of the block.
 * @return The class name.
 */
static std::string
typeOf(const Case::Json& a_block, const std::string& a_path)
{
  if (!(a_block.is_object()) || !(a_block.contains("type")) || !(a_block["type"].is_string())) {
    MayDay::Error(("ParmParseBridge - " + a_path + " must be an object with a type").c_str());
  }

  return a_block["type"].get<std::string>();
}

/**
 * @brief Flatten a solver block whose options are shared by every species.
 * @param[in,out] a_text  Input file text.
 * @param[in]     a_block Block, holding type and a "*" block.
 * @param[in]     a_path  Case path of the block.
 */
static void
flattenSpeciesBlock(std::string& a_text, const Case::Json& a_block, const std::string& a_path)
{
  const std::string type = typeOf(a_block, a_path);

  for (const auto& [key, value] : a_block.items()) {
    if (key != "type" && key != "*") {
      MayDay::Error(("ParmParseBridge - " + a_path + "." + key + ": unknown key").c_str());
    }
  }

  if (a_block.contains("*")) {
    flattenBlock(a_text, a_block["*"], type, a_path + ".*", {});
  }
}

/**
 * @brief Flatten an application block, whose nested keys are joined with dots.
 * @param[in,out] a_text   Input file text.
 * @param[in]     a_block  Block.
 * @param[in]     a_prefix ParmParse prefix of the block.
 * @param[in]     a_path   Case path of the block.
 */
static void
flattenApp(std::string& a_text, const Case::Json& a_block, const std::string& a_prefix, const std::string& a_path)
{
  for (const auto& [key, value] : a_block.items()) {
    if (value.is_object()) {
      flattenApp(a_text, value, a_prefix + "." + key, a_path + "." + key);
    }
    else {
      write(a_text, a_prefix + "." + key, value, a_path + "." + key);
    }
  }
}

std::string
flatten(const Case::Json& a_case)
{
  std::string text;

  s_keys.clear();

  for (const auto& [key, value] : a_case.items()) {
    if (key == "$schema" || key == "version" || key == "dim") {
      continue;
    }
    else if (key == "driver") {
      flattenBlock(text, value, "Driver", key, {});
    }
    else if (key == "mesh") {
      flattenBlock(text, value, "AmrMesh", key, {});
    }
    else if (key == "random") {
      flattenBlock(text, value, "Random", key, {});
    }
    else if (key == "geometry") {
      flattenBlock(text, value, "ComputationalGeometry", key, {"polyhedral"});

      if (value.contains("polyhedral")) {
        flattenBlock(text, value["polyhedral"], "PolyhedralGeometryShop", "geometry.polyhedral", {});
      }
    }
    else if (key == "stepper") {
      const std::vector<std::string> roles =
        {"field", "cdr", "ito", "rte", "physics", "tagger", "surface", "tracer", "ode"};

      std::vector<std::string> skip = roles;
      skip.emplace_back("type");

      flattenBlock(text, value, typeOf(value, key), key, skip);

      for (const auto& role : roles) {
        if (!(value.contains(role))) {
          continue;
        }

        const Case::Json& block = value[role];
        const std::string path  = "stepper." + role;

        if (role == "cdr" || role == "ito" || role == "rte") {
          flattenSpeciesBlock(text, block, path);
        }
        else if (role == "surface") {
          flattenBlock(text, block, "SurfaceODESolver", path, {});
        }
        else if (role == "tracer") {
          flattenBlock(text, block, "TracerParticleSolver", path, {});
        }
        else if (role == "ode") {
          flattenBlock(text, block, "MeshODESolver", path, {});
        }
        else if (role == "field" && typeOf(block, path) == "FieldSolverMG") {
          flattenBlock(text, block, "FieldSolverMG", path, {"type", "gmg", "amg"});

          if (block.contains("gmg")) {
            flattenBlock(text, block["gmg"], "FieldSolverGMG", path + ".gmg", {});
          }
          if (block.contains("amg")) {
            flattenBlock(text, block["amg"], "FieldSolverAMG", path + ".amg", {});
          }
        }
        else {
          flattenBlock(text, block, typeOf(block, path), path, {"type"});
        }
      }
    }
    else if (key == "app") {
      if (!(value.is_object())) {
        MayDay::Error("ParmParseBridge - app must be an object");
      }

      for (const auto& [prefix, block] : value.items()) {
        if (block.is_object()) {
          flattenApp(text, block, prefix, "app." + prefix);
        }
        else {
          write(text, prefix, block, "app." + prefix);
        }
      }
    }
    else {
      MayDay::Error(("ParmParseBridge - unknown key '" + key + "'").c_str());
    }
  }

  return text;
}

void
define(const Case& a_case)
{
  ParmParse pp;

  pp.redefineFromText(flatten(a_case.json()));
}

void
reportUnread()
{
  const std::vector<std::string> unread = ParmParse::unqueriedNames();

  if (procID() != 0 || unread.empty()) {
    return;
  }

  pout() << "ParmParseBridge::reportUnread - " << unread.size() << " keys of the case were not read:" << endl;

  for (const auto& name : unread) {
    std::string path = name;

    for (const auto& [key, casePath] : s_keys) {
      if (key == name) {
        path = casePath;
      }
    }

    pout() << "    " << path << endl;
  }
}
} // namespace ParmParseBridge

#include <CD_NamespaceFooter.H>
