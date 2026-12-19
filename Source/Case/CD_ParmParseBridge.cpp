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
#include <algorithm>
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
 * @brief The case the table was last built from, or nullptr if the run reads an input file.
 */
static const Case* s_case = nullptr;

/**
 * @brief ParmParse prefixes of the classes that read their options from the case.
 */
static std::vector<std::pair<std::string, const Options*>> s_portedPrefixes;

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

  if (a_value.is_array() && a_value.empty()) {
    return;
  }

  if (a_value.is_array()) {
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

    // A function setting, or a list of them, is read from the case by the class that uses it.
    const auto isSetting = [](const Case::Json& a_value) -> bool {
      return a_value.is_object() && a_value.contains("kind");
    };

    bool isSettings = value.is_array() && !(value.empty());

    for (const auto& element : value) {
      isSettings = isSettings && isSetting(element);
    }

    if (skip || isSetting(value) || isSettings) {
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
    if (key == "$schema" || key == "version" || key == "dim" || key == "voltage" || key == "parameters") {
      continue;
    }
    else if (key == "driver") {
      flattenBlock(text, value, "Driver", key, {});
    }
    else if (key == "mesh") {
      flattenBlock(text, value, "AmrMesh", key, {"realm", "phase_realm"});

      if (value.contains("realm")) {
        flattenBlock(text, value["realm"], "Realm", "mesh.realm", {});
      }
      if (value.contains("phase_realm")) {
        flattenBlock(text, value["phase_realm"], "PhaseRealm", "mesh.phase_realm", {});
      }
    }
    else if (key == "random") {
      flattenBlock(text, value, "Random", key, {});
    }
    else if (key == "geometry") {
      // ComputationalGeometry reads the params of a case from the case, so they are not written to the table.
      flattenBlock(text, value, "ComputationalGeometry", key, {"polyhedral", "scan", "params", "tag_boxes"});

      if (value.contains("polyhedral")) {
        flattenBlock(text, value["polyhedral"], "PolyhedralGeometryShop", "geometry.polyhedral", {});
      }
      if (value.contains("scan")) {
        flattenBlock(text, value["scan"], "ScanShop", "geometry.scan", {});
      }
      if (value.contains("tag_boxes")) {
        const Case::Json& boxes = value["tag_boxes"];

        if (!(boxes.is_array())) {
          MayDay::Error("ParmParseBridge - geometry.tag_boxes must be a list");
        }

        write(text, "ComputationalGeometry.num_tag_boxes", Case::Json(boxes.size()), "geometry.tag_boxes");

        for (std::size_t i = 0; i < boxes.size(); i++) {
          const std::string path = "geometry.tag_boxes[" + std::to_string(i) + "]";

          if (!(boxes[i].is_object())) {
            MayDay::Error(("ParmParseBridge - " + path + " must be an object").c_str());
          }

          for (const auto& [boxKey, boxValue] : boxes[i].items()) {
            write(text,
                  "ComputationalGeometry.tag_box" + std::to_string(i + 1) + "_" + boxKey,
                  boxValue,
                  path + "." + boxKey);
          }
        }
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
        else if (role == "physics" && block.is_object() && !(block.contains("type"))) {
          // A physics block without a type holds options of the stepper itself.
          flattenBlock(text, block, typeOf(value, key), path, {});
        }
        else if (role == "physics") {
          // Inline chemistry is read by the physics class itself.
          flattenBlock(text, block, typeOf(block, path), path, {"type", "chemistry"});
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

  s_case = &a_case;
}

Case::Json
block(const std::string& a_path, const Options& a_options, const std::string& a_prefix)
{
  bool known = false;

  for (const auto& prefix : s_portedPrefixes) {
    known = known || (prefix.first == a_prefix);
  }

  if (!known) {
    s_portedPrefixes.emplace_back(a_prefix, &a_options);
  }

  const Case::Json* node = nullptr;

  if (s_case != nullptr) {
    node = &(s_case->json());

    std::size_t start = 0;

    while (node != nullptr && start <= a_path.size()) {
      const std::size_t end = std::min(a_path.find('.', start), a_path.size());
      const std::string key = a_path.substr(start, end - start);

      node  = (node->is_object() && node->contains(key)) ? &((*node)[key]) : nullptr;
      start = end + 1;
    }
  }

  Case::Json ret = Case::Json::object();

  if (node != nullptr) {
    ret = *node;

    // A role names the class that takes it, which must be this one.
    if (ret.is_object() && ret.contains("type")) {
      if (ret["type"] != a_prefix) {
        MayDay::Error(("ParmParseBridge - " + a_path + ".type is " + ret["type"].dump() + ", but this build uses " +
                       a_prefix + " there")
                        .c_str());
      }

      ret.erase("type");
    }

    // The options of a block of species are under "*", and apply to every species.
    if (ret.is_object() && ret.contains("*")) {
      ret = ret["*"];
    }

    s_case->recordBlock(a_path, a_options);
  }
  else {
    // An input file, or a case without the block: the block is built from the table, which holds a block that the
    // case gives elsewhere, e.g. in app.
    ret = a_options.fromParmParse(a_prefix);
  }

  a_options.validate(ret, a_path);

  return ret;
}

void
reportUnread()
{
  std::vector<std::string> unread;

  for (const auto& name : ParmParse::unqueriedNames()) {
    // A key under the prefix of a class that reads its options from a table is read if the table declares it.
    bool declared = false;

    for (const auto& [prefix, options] : s_portedPrefixes) {
      if (name.rfind(prefix + ".", 0) == 0) {
        declared = declared || options->declares(name.substr(prefix.size() + 1));
      }
    }

    if (!declared) {
      unread.emplace_back(name);
    }
  }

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
