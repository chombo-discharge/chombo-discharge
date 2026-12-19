/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Expression.cpp
 * @brief  Implementation of CD_Expression.H
 * @author Robert Marskar
 */

// Std includes
#include <cctype>
#include <cstdlib>
#include <stdexcept>

// Chombo includes
#include <MayDay.H>
#include <SPACE.H>

// Our includes
#include <CD_Expression.H>
#include <CD_NamespaceHeader.H>

Expression::Expression(const std::string&           a_text,
                       const OperatorTable&         a_table,
                       const std::vector<Variable>& a_variables)
  : m_text(a_text),
    m_shape(Shape::Scalar),
    m_variables(a_variables),
    m_used(a_variables.size(), false),
    m_numInputs(0),
    m_numRegisters(0),
    m_position(0)
{
  const std::string error = this->compile(a_table);

  if (!(error.empty())) {
    MayDay::Error(("Expression - " + error).c_str());
  }
}

Expression::Expression(const std::vector<Variable>& a_variables, const std::string& a_text)
  : m_text(a_text),
    m_shape(Shape::Scalar),
    m_variables(a_variables),
    m_used(a_variables.size(), false),
    m_numInputs(0),
    m_numRegisters(0),
    m_position(0)
{}

Expression::~Expression() noexcept
{}

std::string
Expression::validate(const std::string& a_text, const OperatorTable& a_table, const std::vector<Variable>& a_variables)
{
  Expression expression(a_variables, a_text);

  return expression.compile(a_table);
}

const std::string&
Expression::text() const noexcept
{
  return m_text;
}

Expression::Shape
Expression::shape() const noexcept
{
  return m_shape;
}

std::vector<std::string>
Expression::usedVariables() const
{
  std::vector<std::string> names;

  for (std::size_t i = 0; i < m_variables.size(); i++) {
    if (m_used[i]) {
      names.emplace_back(m_variables[i].first);
    }
  }

  return names;
}

int
Expression::numInputs() const noexcept
{
  return m_numInputs;
}

Real
Expression::evaluate(const Real* a_inputs) const
{
  CH_assert(m_shape == Shape::Scalar);

  const Real* inputs[1] = {nullptr};
  Real        result    = 0.0;
  Real*       outputs[] = {&result};

  // One point: each input is an array of one value.
  thread_local std::vector<const Real*> pointers;

  pointers.resize(m_numInputs);

  for (int i = 0; i < m_numInputs; i++) {
    pointers[i] = a_inputs + i;
  }

  this->evaluate(m_numInputs > 0 ? pointers.data() : inputs, outputs, 1);

  return result;
}

inline void
Expression::execute(const Instruction& a_in, Real* a_registers, const Real* const* a_inputs, const int a_n) noexcept
{
  Real* r = a_registers;

  Real*       d = r + static_cast<std::size_t>(a_in.destination) * a_n;
  const Real* a = (a_in.code == Code::Input || a_in.code == Code::Value) ? nullptr
                                                                         : r + static_cast<std::size_t>(a_in.a) * a_n;
  const Real* b = (a_in.b >= 0) ? r + static_cast<std::size_t>(a_in.b) * a_n : nullptr;
  const Real* c = (a_in.c >= 0) ? r + static_cast<std::size_t>(a_in.c) * a_n : nullptr;

  switch (a_in.code) {
  case Code::Value: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a_in.value;
    }

    break;
  }
  case Code::Input: {
    const Real* x = a_inputs[a_in.a];

    for (int i = 0; i < a_n; i++) {
      d[i] = x[i];
    }

    break;
  }
  case Code::Copy: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a[i];
    }

    break;
  }
  case Code::Add: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a[i] + b[i];
    }

    break;
  }
  case Code::Sub: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a[i] - b[i];
    }

    break;
  }
  case Code::Mul: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a[i] * b[i];
    }

    break;
  }
  case Code::Div: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a[i] / b[i];
    }

    break;
  }
  case Code::Neg: {
    for (int i = 0; i < a_n; i++) {
      d[i] = -a[i];
    }

    break;
  }
  case Code::Not: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] == 0.0) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::Less: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] < b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::LessEqual: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] <= b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::Greater: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] > b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::GreaterEqual: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] >= b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::Equal: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] == b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::NotEqual: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] != b[i]) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::And: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] != 0.0 && b[i] != 0.0) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::Or: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] != 0.0 || b[i] != 0.0) ? 1.0 : 0.0;
    }

    break;
  }
  case Code::Select: {
    for (int i = 0; i < a_n; i++) {
      d[i] = (a[i] != 0.0) ? b[i] : c[i];
    }

    break;
  }
  case Code::Unary: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a_in.unary(a[i]);
    }

    break;
  }
  case Code::Binary: {
    for (int i = 0; i < a_n; i++) {
      d[i] = a_in.binary(a[i], b[i]);
    }

    break;
  }
  }
}

void
Expression::evaluate(const Real* const* a_inputs, Real* const* a_outputs, const int a_n) const
{
  thread_local std::vector<Real> registers;

  registers.resize(static_cast<std::size_t>(m_numRegisters) * a_n);

  Real* r = registers.data();

  for (const auto& in : m_instructions) {
    Expression::execute(in, r, a_inputs, a_n);
  }

  for (std::size_t comp = 0; comp < m_result.size(); comp++) {
    const Real* x = r + static_cast<std::size_t>(m_result[comp]) * a_n;

    for (int i = 0; i < a_n; i++) {
      a_outputs[comp][i] = x[i];
    }
  }
}

std::string
Expression::compile(const OperatorTable& a_table)
{
  m_instructions.clear();
  m_numRegisters = 0;
  m_numInputs    = 0;
  m_position     = 0;

  for (const auto& variable : m_variables) {
    if (a_table.find(variable.first) != nullptr) {
      return "the variable '" + variable.first + "' has the name of a function, constant or parameter";
    }

    m_numInputs += (variable.second == Shape::Vector) ? 3 : 1;
  }

  try {
    const std::vector<int> result = this->parseOr(a_table);

    this->skipSpace();

    if (m_position != m_text.size()) {
      this->fail("unexpected '" + m_text.substr(m_position, 1) + "'");
    }

    m_result = result;
    m_shape  = (result.size() == 3) ? Shape::Vector : Shape::Scalar;
  } catch (const std::runtime_error& e) {
    return e.what();
  }

  this->fold(a_table);

  return "";
}

void
Expression::fold(const OperatorTable& a_table) noexcept
{
  const auto pow = a_table.find("pow")->binary;

  // Replace each instruction whose operands are all known values by the value it computes, evaluated once with the
  // same arithmetic the evaluation uses.
  std::vector<bool> known(m_numRegisters, false);
  std::vector<Real> values(m_numRegisters, 0.0);

  for (auto& in : m_instructions) {
    if (in.code == Code::Input) {
      continue;
    }

    const bool operandsKnown = (in.code == Code::Value) ||
                               (known[in.a] && (in.b < 0 || known[in.b]) && (in.c < 0 || known[in.c]));

    if (operandsKnown) {
      Expression::execute(in, values.data(), nullptr, 1);

      in = Instruction{Code::Value, in.destination, -1, -1, -1, values[in.destination], nullptr, nullptr};

      known[in.destination] = true;
    }
    else if (in.code == Code::Binary && in.binary == pow && known[in.b] && values[in.b] == 2.0) {
      // A square is a product, as C++ compilers also evaluate pow(x, 2).
      in = Instruction{Code::Mul, in.destination, in.a, in.a, -1, 0.0, nullptr, nullptr};
    }
  }

  // Remove the instructions whose results are not read.
  std::vector<bool> read(m_numRegisters, false);

  for (const int reg : m_result) {
    read[reg] = true;
  }

  std::vector<bool> keep(m_instructions.size(), false);

  for (int i = static_cast<int>(m_instructions.size()) - 1; i >= 0; i--) {
    const Instruction& in = m_instructions[i];

    if (read[in.destination]) {
      keep[i] = true;

      if (in.code != Code::Value && in.code != Code::Input) {
        for (const int reg : {in.a, in.b, in.c}) {
          if (reg >= 0) {
            read[reg] = true;
          }
        }
      }
    }
  }

  std::vector<Instruction> kept;

  for (std::size_t i = 0; i < m_instructions.size(); i++) {
    if (keep[i]) {
      kept.emplace_back(m_instructions[i]);
    }
  }

  m_instructions = std::move(kept);
}

int
Expression::emit(const Code a_code, const int a_a, const int a_b, const int a_c, const Real a_value)
{
  m_instructions.emplace_back(Instruction{a_code, m_numRegisters, a_a, a_b, a_c, a_value, nullptr, nullptr});

  return m_numRegisters++;
}

int
Expression::emitUnary(Real (*a_function)(Real), const int a_a)
{
  m_instructions.emplace_back(Instruction{Code::Unary, m_numRegisters, a_a, -1, -1, 0.0, a_function, nullptr});

  return m_numRegisters++;
}

int
Expression::emitBinary(Real (*a_function)(Real, Real), const int a_a, const int a_b)
{
  m_instructions.emplace_back(Instruction{Code::Binary, m_numRegisters, a_a, a_b, -1, 0.0, nullptr, a_function});

  return m_numRegisters++;
}

std::vector<int>
Expression::componentwise(const Code              a_code,
                          const std::vector<int>& a_a,
                          const std::vector<int>& a_b,
                          const std::string&      a_what)
{
  const std::size_t n = std::max(a_a.size(), a_b.size());

  std::vector<int> result;

  for (std::size_t comp = 0; comp < n; comp++) {
    const int a = a_a[a_a.size() == 1 ? 0 : comp];
    const int b = a_b[a_b.size() == 1 ? 0 : comp];

    result.emplace_back(this->emit(a_code, a, b, -1, 0.0));
  }

  if (n == 3 && a_code >= Code::Less && a_code <= Code::Or) {
    this->fail(a_what + " needs scalars");
  }

  return result;
}

void
Expression::skipSpace()
{
  while (m_position < m_text.size() && std::isspace(static_cast<unsigned char>(m_text[m_position]))) {
    m_position++;
  }
}

bool
Expression::accept(const std::string& a_token)
{
  this->skipSpace();

  if (m_text.compare(m_position, a_token.size(), a_token) == 0) {
    m_position += a_token.size();

    return true;
  }

  return false;
}

void
Expression::fail(const std::string& a_message) const
{
  throw std::runtime_error("'" + m_text + "' at position " + std::to_string(m_position + 1) + ": " + a_message);
}

std::vector<int>
Expression::parseOr(const OperatorTable& a_table)
{
  std::vector<int> a = this->parseAnd(a_table);

  while (this->accept("||")) {
    a = this->componentwise(Code::Or, a, this->parseAnd(a_table), "||");
  }

  return a;
}

std::vector<int>
Expression::parseAnd(const OperatorTable& a_table)
{
  std::vector<int> a = this->parseComparison(a_table);

  while (this->accept("&&")) {
    a = this->componentwise(Code::And, a, this->parseComparison(a_table), "&&");
  }

  return a;
}

std::vector<int>
Expression::parseComparison(const OperatorTable& a_table)
{
  const std::vector<int> a = this->parseSum(a_table);

  const std::vector<std::pair<std::string, Code>> comparisons = {{"<=", Code::LessEqual},
                                                                 {">=", Code::GreaterEqual},
                                                                 {"==", Code::Equal},
                                                                 {"!=", Code::NotEqual},
                                                                 {"<", Code::Less},
                                                                 {">", Code::Greater}};

  for (const auto& [token, code] : comparisons) {
    if (this->accept(token)) {
      return this->componentwise(code, a, this->parseSum(a_table), token);
    }
  }

  return a;
}

std::vector<int>
Expression::parseSum(const OperatorTable& a_table)
{
  std::vector<int> a = this->parseProduct(a_table);

  while (true) {
    if (this->accept("+")) {
      a = this->componentwise(Code::Add, a, this->parseProduct(a_table), "+");
    }
    else if (this->accept("-")) {
      a = this->componentwise(Code::Sub, a, this->parseProduct(a_table), "-");
    }
    else {
      return a;
    }
  }
}

std::vector<int>
Expression::parseProduct(const OperatorTable& a_table)
{
  std::vector<int> a = this->parseUnary(a_table);

  while (true) {
    if (this->accept("*")) {
      a = this->componentwise(Code::Mul, a, this->parseUnary(a_table), "*");
    }
    else if (this->accept("/")) {
      a = this->componentwise(Code::Div, a, this->parseUnary(a_table), "/");
    }
    else {
      return a;
    }
  }
}

std::vector<int>
Expression::parseUnary(const OperatorTable& a_table)
{
  if (this->accept("-")) {
    std::vector<int> a = this->parseUnary(a_table);

    for (auto& r : a) {
      r = this->emit(Code::Neg, r, -1, -1, 0.0);
    }

    return a;
  }
  else if (this->accept("+")) {
    return this->parseUnary(a_table);
  }
  else if (!(m_text.compare(m_position, 2, "!=") == 0) && this->accept("!")) {
    std::vector<int> a = this->parseUnary(a_table);

    if (a.size() != 1) {
      this->fail("! needs a scalar");
    }

    a[0] = this->emit(Code::Not, a[0], -1, -1, 0.0);

    return a;
  }

  return this->parsePower(a_table);
}

std::vector<int>
Expression::parsePower(const OperatorTable& a_table)
{
  const std::vector<int> a = this->parsePrimary(a_table);

  if (this->accept("^")) {
    const std::vector<int> b = this->parseUnary(a_table);

    std::vector<int> result;

    for (std::size_t comp = 0; comp < std::max(a.size(), b.size()); comp++) {
      result.emplace_back(
        this->emitBinary(a_table.find("pow")->binary, a[a.size() == 1 ? 0 : comp], b[b.size() == 1 ? 0 : comp]));
    }

    return result;
  }

  return a;
}

std::vector<int>
Expression::parsePrimary(const OperatorTable& a_table)
{
  this->skipSpace();

  if (m_position >= m_text.size()) {
    this->fail("unexpected end of the expression");
  }

  const char first = m_text[m_position];

  // Parenthesized expression.
  if (this->accept("(")) {
    const std::vector<int> a = this->parseOr(a_table);

    if (!(this->accept(")"))) {
      this->fail("expected ')'");
    }

    return a;
  }

  // Number.
  if (std::isdigit(static_cast<unsigned char>(first)) || first == '.') {
    const char* begin = m_text.c_str() + m_position;
    char*       end   = nullptr;

    const Real value = std::strtod(begin, &end);

    if (end == begin) {
      this->fail("expected a number");
    }

    m_position += static_cast<std::size_t>(end - begin);

    return {this->emit(Code::Value, -1, -1, -1, value)};
  }

  // Name or function call. A name is identifiers joined by dots.
  if (std::isalpha(static_cast<unsigned char>(first)) || first == '_') {
    const std::size_t start = m_position;

    while (m_position < m_text.size()) {
      const char c = m_text[m_position];

      const bool identifier = std::isalnum(static_cast<unsigned char>(c)) || c == '_';
      const bool dot        = (c == '.') && m_position + 1 < m_text.size() &&
                       (std::isalpha(static_cast<unsigned char>(m_text[m_position + 1])) ||
                        m_text[m_position + 1] == '_');

      if (!(identifier || dot)) {
        break;
      }

      m_position++;
    }

    const std::string word = m_text.substr(start, m_position - start);

    if (this->accept("(")) {
      const OperatorTable::Operator* function = a_table.find(word);

      if (function == nullptr || function->kind != OperatorTable::Kind::Function) {
        this->fail("'" + word + "' is not a function");
      }

      std::vector<std::vector<int>> arguments;

      if (!(this->accept(")"))) {
        do {
          arguments.emplace_back(this->parseOr(a_table));
        } while (this->accept(","));

        if (!(this->accept(")"))) {
          this->fail("expected ')' or ','");
        }
      }

      return this->call(*function, arguments, a_table);
    }

    return this->name(word, a_table);
  }

  this->fail("unexpected '" + std::string(1, first) + "'");
}

std::vector<int>
Expression::call(const OperatorTable::Operator&       a_function,
                 const std::vector<std::vector<int>>& a_arguments,
                 const OperatorTable&                 a_table)
{
  const std::string& name = a_function.name;

  if (a_arguments.size() != a_function.arguments.size()) {
    this->fail(name + " takes " + std::to_string(a_function.arguments.size()) + " arguments, not " +
               std::to_string(a_arguments.size()));
  }

  // Functions of vectors.
  if (name == "norm" || name == "dot" || name == "cross") {
    for (const auto& argument : a_arguments) {
      if (argument.size() != 3) {
        this->fail(name + " needs vectors");
      }
    }

    const std::vector<int>& u = a_arguments[0];
    const std::vector<int>& v = (name == "norm") ? a_arguments[0] : a_arguments[1];

    if (name == "cross") {
      if (SpaceDim != 3) {
        this->fail("cross is defined in 3D only");
      }

      const auto component = [this, &u, &v](const int i, const int j) -> int {
        return this->emit(Code::Sub,
                          this->emit(Code::Mul, u[i], v[j], -1, 0.0),
                          this->emit(Code::Mul, u[j], v[i], -1, 0.0),
                          -1,
                          0.0);
      };

      return {component(1, 2), component(2, 0), component(0, 1)};
    }

    int sum = this->emit(Code::Mul, u[0], v[0], -1, 0.0);

    sum = this->emit(Code::Add, sum, this->emit(Code::Mul, u[1], v[1], -1, 0.0), -1, 0.0);
    sum = this->emit(Code::Add, sum, this->emit(Code::Mul, u[2], v[2], -1, 0.0), -1, 0.0);

    if (name == "norm") {
      sum = this->emitUnary(a_table.find("sqrt")->unary, sum);
    }

    return {sum};
  }

  // if(c, a, b): c is a scalar, and a and b are applied to each component.
  if (name == "if") {
    if (a_arguments[0].size() != 1) {
      this->fail("the condition of if must be a scalar");
    }

    const std::vector<int>& a = a_arguments[1];
    const std::vector<int>& b = a_arguments[2];

    std::vector<int> result;

    for (std::size_t comp = 0; comp < std::max(a.size(), b.size()); comp++) {
      result.emplace_back(
        this->emit(Code::Select, a_arguments[0][0], a[a.size() == 1 ? 0 : comp], b[b.size() == 1 ? 0 : comp], 0.0));
    }

    return result;
  }

  // Functions of scalars, applied to each component.
  std::size_t n = 1;

  for (const auto& argument : a_arguments) {
    n = std::max(n, argument.size());
  }

  std::vector<int> result;

  for (std::size_t comp = 0; comp < n; comp++) {
    if (a_function.unary != nullptr) {
      const std::vector<int>& a = a_arguments[0];

      result.emplace_back(this->emitUnary(a_function.unary, a[a.size() == 1 ? 0 : comp]));
    }
    else {
      const std::vector<int>& a = a_arguments[0];
      const std::vector<int>& b = a_arguments[1];

      result.emplace_back(
        this->emitBinary(a_function.binary, a[a.size() == 1 ? 0 : comp], b[b.size() == 1 ? 0 : comp]));
    }
  }

  return result;
}

std::vector<int>
Expression::name(const std::string& a_name, const OperatorTable& a_table)
{
  int offset = 0;

  for (std::size_t i = 0; i < m_variables.size(); i++) {
    const std::string& variable = m_variables[i].first;
    const bool         isVector = m_variables[i].second == Shape::Vector;

    if (a_name == variable) {
      m_used[i] = true;

      if (isVector) {
        return {this->emit(Code::Input, offset, -1, -1, 0.0),
                this->emit(Code::Input, offset + 1, -1, -1, 0.0),
                this->emit(Code::Input, offset + 2, -1, -1, 0.0)};
      }

      return {this->emit(Code::Input, offset, -1, -1, 0.0)};
    }

    if (isVector && a_name.size() == variable.size() + 2 && a_name.compare(0, variable.size(), variable) == 0 &&
        a_name[variable.size()] == '.') {
      const char component = a_name.back();

      if (component == 'x' || component == 'y' || component == 'z') {
        m_used[i] = true;

        return {this->emit(Code::Input, offset + (component - 'x'), -1, -1, 0.0)};
      }
    }

    offset += isVector ? 3 : 1;
  }

  const OperatorTable::Operator* op = a_table.find(a_name);

  if (op != nullptr && op->kind != OperatorTable::Kind::Function) {
    return {this->emit(Code::Value, -1, -1, -1, op->value)};
  }

  if (op != nullptr) {
    this->fail("the function '" + a_name + "' needs arguments");
  }

  this->fail("unknown name '" + a_name + "'");
}

#include <CD_NamespaceFooter.H>
