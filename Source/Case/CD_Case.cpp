/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Case.cpp
 * @brief  Implementation of CD_Case.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <fstream>
#include <functional>
#include <sstream>

// Chombo includes
#include <MayDay.H>
#include <SPMD.H>
#include <SPACE.H>
#include <parstream.H>

// Our includes
#include <CD_Case.H>
#include <CD_Options.H>
#include <CD_FunctionSetting.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

const Case* Case::s_active = nullptr;

Case::Case(const std::string& a_file, const std::vector<std::string>& a_overrides)
  : m_file(a_file), m_overrides(a_overrides)
{
  std::string contents;
  std::string error;
  bool        changed = false;

  if (!(this->readContents(contents, std::string(), changed))) {
    MayDay::Error(("Case::Case - could not read the case file '" + m_file + "'").c_str());
  }

  if (!(this->parse(contents, m_json, error))) {
    MayDay::Error(("Case::Case - " + m_file + ": " + error).c_str());
  }

  m_contents = contents;
}

Case::~Case() noexcept
{}

bool
Case::reread()
{
  std::string contents;
  std::string error;
  Json        json;

  bool changed = false;

  if (!(this->readContents(contents, m_contents, changed))) {
    pout() << "Case::reread - could not read the case file '" << m_file << "', keeping the previous settings"
           << std::endl;

    return false;
  }

  if (!changed) {
    return false;
  }

  if (!(this->parse(contents, json, error))) {
    pout() << "Case::reread - " << m_file << ": " << error << ", keeping the previous settings" << std::endl;

    return false;
  }

  // Every block a class has read must still be valid for it; otherwise a later read of the block would stop the run.
  std::vector<std::string> errors;

  const auto blockAt = [](const Json& a_case, const std::string& a_path) -> Json {
    const Json* node = &a_case;

    std::size_t start = 0;

    while (node != nullptr && start <= a_path.size()) {
      const std::size_t end = std::min(a_path.find('.', start), a_path.size());
      const std::string key = a_path.substr(start, end - start);

      node  = (node->is_object() && node->contains(key)) ? &((*node)[key]) : nullptr;
      start = end + 1;
    }

    return (node != nullptr) ? *node : Json::object();
  };

  for (const auto& [path, options] : m_resolvedBlocks) {
    Json       block    = blockAt(json, path);
    const Json previous = blockAt(m_json, path);

    // A role names the class that takes it, which cannot change while running; block() reads the block without it.
    if (block.is_object() && block.contains("type")) {
      if (!(previous.is_object() && previous.contains("type") && previous["type"] == block["type"])) {
        errors.emplace_back(path + ".type: cannot change while running");
      }

      block.erase("type");
    }

    // The options of a block of species are under "*", as block() reads them.
    if (block.is_object() && block.contains("*")) {
      const Json species = block["*"];

      block.erase("*");

      if (!(block.empty())) {
        errors.emplace_back(path + ": holds options outside its \"*\" block");
      }

      block = species;
    }

    const std::vector<std::string> blockErrors = options->check(block, path);

    errors.insert(errors.end(), blockErrors.begin(), blockErrors.end());
  }

  if (!(errors.empty())) {
    pout() << "Case::reread - " << m_file << " is not valid, keeping the previous settings:" << std::endl;

    for (const auto& blockError : errors) {
      pout() << "    " << blockError << std::endl;
    }

    return false;
  }

  m_contents = contents;
  m_json     = json;

  return true;
}

void
Case::recordBlock(const std::string& a_path, const Options& a_options) const
{
  for (const auto& block : m_resolvedBlocks) {
    if (block.first == a_path) {
      return;
    }
  }

  m_resolvedBlocks.emplace_back(a_path, &a_options);
}

void
Case::addOverride(const std::string& a_override)
{
  const std::size_t equals = a_override.find('=');

  if (equals == std::string::npos) {
    MayDay::Error(("Case::addOverride - '" + a_override + "' is not of the form path=value").c_str());
  }

  m_overrides.emplace_back(a_override);

  Case::setPath(m_json, a_override.substr(0, equals), a_override.substr(equals + 1));
}

const std::string&
Case::file() const noexcept
{
  return m_file;
}

const Case::Json&
Case::json() const noexcept
{
  return m_json;
}

bool
Case::has(const std::string& a_path) const noexcept
{
  const Json* node = &m_json;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());
    const std::string key = a_path.substr(begin, end - begin);

    if (!(node->is_object() && node->contains(key))) {
      return false;
    }

    node  = &((*node)[key]);
    begin = end + 1;
  }

  return true;
}

const Case::Json&
Case::value(const std::string& a_path) const
{
  if (!(this->has(a_path))) {
    MayDay::Error(("Case - " + m_file + " has no value " + a_path).c_str());
  }

  const Json* node = &m_json;

  std::size_t begin = 0;

  while (begin <= a_path.size()) {
    const std::size_t end = std::min(a_path.find('.', begin), a_path.size());

    node  = &((*node)[a_path.substr(begin, end - begin)]);
    begin = end + 1;
  }

  return *node;
}

void
Case::markRead(const std::string& a_path) const
{
  if (!(this->isReadExactly(a_path))) {
    m_readPaths.emplace_back(a_path);
  }
}

void
Case::markTreeRead(const std::string& a_path) const
{
  this->markRead(a_path);

  if (std::find(m_readTrees.begin(), m_readTrees.end(), a_path) == m_readTrees.end()) {
    m_readTrees.emplace_back(a_path);
  }
}

Case::Json
Case::block(const std::string& a_path, const Options& a_options, const std::string& a_type) const
{
  this->markRead(a_path);

  Json ret = this->has(a_path) ? this->value(a_path) : Json::object();

  // A role names the class that takes it, which must be this one.
  if (ret.is_object() && ret.contains("type")) {
    if (ret["type"] != a_type) {
      MayDay::Error(
        ("Case - " + a_path + ".type is " + ret["type"].dump() + ", but this program uses " + a_type + " there")
          .c_str());
    }

    ret.erase("type");
  }

  // The options of a block of species are under "*", and apply to every species.
  if (ret.is_object() && ret.contains("*")) {
    const Json species = ret["*"];

    ret.erase("*");

    if (!(ret.empty())) {
      MayDay::Error(("Case - " + a_path + " holds options outside its \"*\" block").c_str());
    }

    ret = species;
  }

  a_options.validate(ret, a_path);

  this->recordBlock(a_path, a_options);

  return ret;
}

Case::Json
Case::parameters() const
{
  Json ret = m_json;

  for (const auto& [path, options] : m_resolvedBlocks) {
    // The JSON pointer of the dotted path.
    std::string pointer;
    std::string key;

    std::istringstream stream(path);

    while (std::getline(stream, key, '.')) {
      std::string escaped;

      for (const char c : key) {
        escaped += (c == '~') ? std::string("~0") : (c == '/') ? std::string("~1") : std::string(1, c);
      }

      pointer += "/" + escaped;
    }

    const Json::json_pointer at(pointer);

    Json node = ret.contains(at) ? ret[at] : Json::object();

    // The options of a block of species are under "*".
    if (node.is_object() && node.contains("*")) {
      node["*"] = options->resolve(node["*"]);
    }
    else {
      node = options->resolve(node);
    }

    ret[at] = node;
  }

  return ret;
}

bool
Case::isRuntime(const std::string& a_pointer) const
{
  // The unescaped keys of the pointer.
  std::vector<std::string> keys;

  std::istringstream pointerStream(a_pointer);
  std::string        token;

  std::getline(pointerStream, token, '/');

  while (std::getline(pointerStream, token, '/')) {
    std::string key;

    for (std::size_t i = 0; i < token.size(); i++) {
      if (token[i] == '~' && i + 1 < token.size()) {
        key += (token[i + 1] == '1') ? '/' : '~';
        i++;
      }
      else {
        key += token[i];
      }
    }

    keys.emplace_back(key);
  }

  for (const auto& [path, options] : m_resolvedBlocks) {
    std::vector<std::string> blockKeys;

    std::istringstream pathStream(path);

    while (std::getline(pathStream, token, '.')) {
      blockKeys.emplace_back(token);
    }

    if (blockKeys.size() > keys.size() || !std::equal(blockKeys.begin(), blockKeys.end(), keys.begin())) {
      continue;
    }

    // The options of a block of species are under "*".
    std::size_t first = blockKeys.size();

    if (first < keys.size() && keys[first] == "*") {
      first++;
    }

    if (options->isRuntime(keys, first)) {
      return true;
    }
  }

  return false;
}

void
Case::checkUnread() const
{
  std::vector<std::string> unread;

  const auto isRead = [this](const std::string& a_path) -> bool {
    for (const auto& path : m_readPaths) {
      if (path == a_path || a_path.rfind(path + ".", 0) == 0) {
        return true;
      }
    }

    return false;
  };

  // Roles nested in a block are read by the classes that take them, which read their own blocks.
  std::function<void(const Json&, const std::string&)> visit = [&](const Json& a_node, const std::string& a_path) {
    for (const auto& [key, value] : a_node.items()) {
      if (!(value.is_object())) {
        continue;
      }

      const std::string path = a_path + "." + key;

      if (value.contains("type") && !(this->isReadExactly(path))) {
        unread.emplace_back(path);
      }

      if (std::find(m_readTrees.begin(), m_readTrees.end(), path) == m_readTrees.end()) {
        visit(value, path);
      }
    }
  };

  for (const auto& [key, value] : m_json.items()) {
    if (key == "version" || key == "dim" || key == "parameters" || key == "app") {
      continue;
    }

    if (!isRead(key)) {
      unread.emplace_back(key);
    }
    else if (value.is_object()) {
      visit(value, key);
    }
  }

  if (!(unread.empty())) {
    std::string message = "Case - " + m_file + " has blocks that this program does not read:";

    for (const auto& path : unread) {
      message += " " + path;
    }

    MayDay::Error(message.c_str());
  }
}

bool
Case::isReadExactly(const std::string& a_path) const noexcept
{
  for (const auto& path : m_readPaths) {
    if (path == a_path) {
      return true;
    }
  }

  return false;
}

void
Case::setActive(const Case* a_case) noexcept
{
  s_active = a_case;
}

const Case&
Case::active()
{
  if (s_active == nullptr) {
    MayDay::Error("Case::active - this program reads a case: pass a .json file");
  }

  return *s_active;
}

bool
Case::hasActive() noexcept
{
  return s_active != nullptr;
}

std::string
Case::buildDimension() noexcept
{
#ifdef CD_RZ
  return "RZ";
#else
  return std::to_string(SpaceDim);
#endif
}

Case::Json
Case::schema()
{
  Json properties = Json::object();

  properties["$schema"] = {{"type", "string"}, {"description", "The schema of the case."}};
  properties["version"] = {{"type", "integer"},
                           {"enum", {Case::version}},
                           {"description", "Format version of the case."}};
  properties["dim"]     = {{"type", "string"},
                           {"enum", {Case::buildDimension()}},
                           {"description", "Dimension the case is written for: 2, 3, or RZ for axisymmetric."}};

  const std::vector<std::pair<std::string, std::string>> roles = {
    {"driver", "Time stepping, output and regrids."},
    {"mesh", "The AMR mesh."},
    {"geometry", "The geometry."},
    {"random", "Random numbers."},
    {"stepper", "The time stepper, with its solvers, physics and tagger."},
    {"app", "Options that the application reads itself."}};

  for (const auto& [role, description] : roles) {
    properties[role] = {{"type", "object"}, {"description", description}};
  }

  properties["voltage"]    = FunctionSetting::schema("Applied voltage, as a function of the time t.");
  properties["parameters"] = {{"type", "object"},
                              {"additionalProperties", {{"type", {"number", "string"}}}},
                              {"description",
                               "Named values that expressions in the case can use: numbers, or expressions of the "
                               "constants and the parameters before them."}};

  properties["derived"] = {{"type", "object"},
                           {"additionalProperties", {{"type", "string"}}},
                           {"description",
                            "Variables defined by expressions of the published variables, the mesh variables and the "
                            "constants and parameters, in order. They are written to the plot files."}};

  properties["diagnostics"] = {{"type", "object"},
                               {"additionalProperties", {{"type", "object"}}},
                               {"description",
                                "Named columns of diagnostics.csv: integrals over the gas volume or the embedded "
                                "boundary of scalar expressions, and values of reductions such as max_all and argmax. "
                                "A row is written for each plot file, or as driver.diagnostics_dt or "
                                "driver.diagnostics_interval give."}};

  Json schema = Json::object();

  schema["$schema"]              = "https://json-schema.org/draft/2020-12/schema";
  schema["title"]                = "chombo-discharge case";
  schema["type"]                 = "object";
  schema["properties"]           = properties;
  schema["required"]             = {"version", "dim"};
  schema["additionalProperties"] = false;

  return schema;
}

void
Case::setPath(Json& a_json, const std::string& a_path, const std::string& a_value)
{
  Json* node = &a_json;

  std::stringstream path(a_path);
  std::string       key;
  std::string       last;

  while (std::getline(path, key, '.')) {
    if (key.empty()) {
      MayDay::Error(("Case::setPath - empty key in '" + a_path + "'").c_str());
    }

    if (!last.empty()) {
      if (!(node->contains(last))) {
        (*node)[last] = Json::object();
      }
      else if (!((*node)[last].is_object())) {
        MayDay::Error(
          ("Case::setPath - '" + a_path + "' passes through '" + last + "', which is not an object").c_str());
      }

      node = &((*node)[last]);
    }

    last = key;
  }

  if (last.empty()) {
    MayDay::Error(("Case::setPath - empty path in '" + a_path + "=" + a_value + "'").c_str());
  }

  const Json value = Json::parse(a_value, nullptr, false);

  (*node)[last] = value.is_discarded() ? Json(a_value) : value;
}

bool
Case::readContents(std::string& a_contents, const std::string& a_previous, bool& a_changed) const
{
  // 0: the file cannot be read, 1: it differs from a_previous, 2: it equals a_previous.
  int status = 0;

  if (procID() == 0) {
    std::ifstream file(m_file, std::ios::binary);

    if (file.good()) {
      std::ostringstream contents;

      contents << file.rdbuf();

      a_contents = contents.str();
      status     = (a_contents == a_previous) ? 2 : 1;
    }
  }

#ifdef CH_MPI
  MPI_Bcast(&status, 1, MPI_INT, 0, Chombo_MPI::comm);

  if (status == 1) {
    unsigned long long length = a_contents.size();

    MPI_Bcast(&length, 1, MPI_UNSIGNED_LONG_LONG, 0, Chombo_MPI::comm);

    a_contents.resize(length);

    MPI_Bcast(a_contents.data(), static_cast<int>(length), MPI_CHAR, 0, Chombo_MPI::comm);
  }
#endif

  if (status == 2) {
    a_contents = a_previous;
  }

  a_changed = (status == 1);

  return status != 0;
}

bool
Case::parse(const std::string& a_contents, Json& a_json, std::string& a_error) const
{
  try {
    a_json = Json::parse(a_contents);
  } catch (const Json::parse_error& e) {
    a_error = e.what();

    return false;
  }

  if (!(a_json.is_object())) {
    a_error = "the case must be a JSON object";

    return false;
  }

  for (const auto& override : m_overrides) {
    const std::size_t equals = override.find('=');

    if (equals == std::string::npos) {
      a_error = "the command-line override '" + override + "' is not of the form path=value";

      return false;
    }

    Case::setPath(a_json, override.substr(0, equals), override.substr(equals + 1));
  }

  if (!(a_json.contains("version")) || !(a_json["version"].is_number_integer())) {
    a_error = "the case must state its format version, \"version\": " + std::to_string(Case::version);

    return false;
  }

  if (a_json["version"].get<int>() != Case::version) {
    a_error = "the case is written for format version " + a_json["version"].dump() + ", but this build reads version " +
              std::to_string(Case::version);

    return false;
  }

  if (!(a_json.contains("dim")) || !(a_json["dim"].is_string())) {
    a_error = "the case must state its dimension, \"dim\": \"2\", \"3\" or \"RZ\"";

    return false;
  }

  if (a_json["dim"].get<std::string>() != Case::buildDimension()) {
    a_error = "the case is written for dim " + a_json["dim"].dump() + ", but this is a build for dim \"" +
              Case::buildDimension() + "\"";

    return false;
  }

  return true;
}

#include <CD_NamespaceFooter.H>
