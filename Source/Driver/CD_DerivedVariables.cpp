/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DerivedVariables.cpp
 * @brief  Implementation of CD_DerivedVariables.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <limits>
#include <regex>

// Chombo includes
#include <BoxIterator.H>
#include <MayDay.H>

// Our includes
#include <CD_DerivedVariables.H>
#include <CD_DataOps.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_NamespaceHeader.H>

const std::vector<std::string> DerivedVariables::s_nameOperators =
  {"grad", "div", "max_all", "min_all", "argmax", "argmin"};

const std::vector<std::string> DerivedVariables::s_meshVariables =
  {"pos", "x", "y", "z", "t", "dx", "dx_max", "dx_min", "level", "n"};

DerivedVariables::DerivedVariables(const Case::Json& a_block, const OperatorTable& a_operators)
  : m_operators(a_operators)
{
  CH_TIME("DerivedVariables::DerivedVariables");

  if (!(a_block.is_object())) {
    MayDay::Error("DerivedVariables - the derived block must map names to expressions");
  }

  for (const auto& [name, value] : a_block.items()) {
    const std::string path = "derived." + name;

    const bool isMeshVariable = std::find(s_meshVariables.begin(), s_meshVariables.end(), name) !=
                                s_meshVariables.end();
    const bool isNameOperator = std::find(s_nameOperators.begin(), s_nameOperators.end(), name) !=
                                s_nameOperators.end();

    if (!(OperatorTable::isValidName(name))) {
      MayDay::Error(("DerivedVariables - " + path + ": not a valid name").c_str());
    }
    if (isMeshVariable || isNameOperator || m_operators.find(name) != nullptr) {
      MayDay::Error(("DerivedVariables - " + path +
                     ": the name is taken by a mesh variable, constant, parameter or "
                     "operator")
                      .c_str());
    }
    if (!(value.is_string())) {
      MayDay::Error(("DerivedVariables - " + path + ": expected an expression").c_str());
    }

    m_expressions.emplace_back(name, value.get<std::string>());
    m_plotted.emplace_back(true);
    m_value.emplace_back(false);
  }
}

void
DerivedVariables::addHidden(const std::string& a_name, const std::string& a_text)
{
  m_expressions.emplace_back(a_name, a_text);
  m_plotted.emplace_back(false);
  m_value.emplace_back(false);
  m_shapes.clear();
}

void
DerivedVariables::addValue(const std::string& a_name, const std::string& a_text)
{
  m_expressions.emplace_back(a_name, a_text);
  m_plotted.emplace_back(false);
  m_value.emplace_back(true);
  m_shapes.clear();
}

bool
DerivedVariables::isScalar(const std::string& a_name) const
{
  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    if (m_expressions[i].first == a_name) {
      return i < static_cast<int>(m_shapes.size()) && m_shapes[i] == Shape::Scalar;
    }
  }

  return false;
}

bool
DerivedVariables::isVector(const std::string& a_name) const
{
  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    if (m_expressions[i].first == a_name) {
      return i < static_cast<int>(m_shapes.size()) && m_shapes[i] == Shape::Vector;
    }
  }

  return false;
}

DerivedVariables::~DerivedVariables() noexcept
{}

bool
DerivedVariables::shapeOf(const VariableTable::Variable& a_variable, Shape& a_shape) noexcept
{
  const int numComp = VariableTable::numberOfComponents(a_variable);

  if (!(a_variable.plot) || a_variable.kind == VariableTable::Kind::Irregular) {
    return false;
  }

  if (numComp == 1) {
    a_shape = Shape::Scalar;

    return true;
  }

  if (a_variable.components == VariableTable::vectorComponents()) {
    a_shape = Shape::Vector;

    return true;
  }

  return false;
}

std::vector<Expression::Variable>
DerivedVariables::variablesBefore(const VariableTable& a_variables, const int a_derived) const
{
  std::vector<Expression::Variable> variables;

  for (const auto& variable : a_variables.variables()) {
    Shape shape;

    if (DerivedVariables::shapeOf(variable, shape)) {
      variables.emplace_back(variable.name, shape);
    }
  }

  variables.emplace_back("pos", Shape::Vector);
  variables.emplace_back("x", Shape::Scalar);
  variables.emplace_back("y", Shape::Scalar);
  variables.emplace_back("z", Shape::Scalar);
  variables.emplace_back("t", Shape::Scalar);
  variables.emplace_back("dx", Shape::Vector);
  variables.emplace_back("dx_max", Shape::Scalar);
  variables.emplace_back("dx_min", Shape::Scalar);
  variables.emplace_back("level", Shape::Scalar);
  variables.emplace_back("n", Shape::Vector);

  for (int i = 0; i < a_derived; i++) {
    variables.emplace_back(m_expressions[i].first, m_shapes[i]);
  }

  return variables;
}

std::string
DerivedVariables::substitute(const std::string&                                                        a_path,
                             const std::string&                                                        a_text,
                             std::vector<std::pair<std::string, std::pair<std::string, std::string>>>& a_calls)
{
  static const std::regex call(
    R"(\b(grad|div|max_all|min_all|argmax|argmin)\s*\(\s*([A-Za-z_]\w*(?:\.[A-Za-z_]\w*)*)\s*\))");
  static const std::regex anyCall(R"(\b(grad|div|max_all|min_all|argmax|argmin)\s*\()");

  std::string ret;
  std::size_t last = 0;

  for (auto it = std::sregex_iterator(a_text.begin(), a_text.end(), call); it != std::sregex_iterator(); ++it) {
    const std::smatch& match = *it;

    const std::string op      = match[1].str();
    const std::string operand = match[2].str();

    ret += a_text.substr(last, static_cast<std::size_t>(match.position(0)) - last);

    // The name holds a dot, which the name of a derived variable cannot, and differs between operands, so that equal
    // calls share one result.
    const std::string name = op + "." + operand;

    const bool known = std::find_if(
                         a_calls.begin(),
                         a_calls.end(),
                         [&name](const std::pair<std::string, std::pair<std::string, std::string>>& a_call) -> bool {
                           return a_call.first == name;
                         }) != a_calls.end();

    if (!known) {
      a_calls.emplace_back(name, std::make_pair(op, operand));
    }

    ret += name;

    last = static_cast<std::size_t>(match.position(0) + match.length(0));
  }

  ret += a_text.substr(last);

  if (std::regex_search(ret, anyCall)) {
    MayDay::Error(("DerivedVariables - " + a_path +
                   ": grad, div, max_all, min_all, argmax and argmin take the name of a variable, not an expression")
                    .c_str());
  }

  return ret;
}

DerivedVariables::Shape
DerivedVariables::callShape(const std::string&                       a_path,
                            const std::string&                       a_op,
                            const std::string&                       a_operand,
                            const std::vector<Expression::Variable>& a_variables)
{
  const auto lookup = [&a_variables](const std::string& a_name) {
    return std::find_if(a_variables.begin(), a_variables.end(), [&a_name](const Expression::Variable& a_variable) {
      return a_variable.first == a_name;
    });
  };

  // The operand is a variable, or a component of a vector variable.
  std::string base  = a_operand;
  auto        found = lookup(a_operand);
  Shape       shape = Shape::Scalar;

  if (found != a_variables.end()) {
    shape = found->second;
  }
  else {
    const std::size_t size        = a_operand.size();
    const bool        isComponent = size > 2 && a_operand[size - 2] == '.' &&
                             (a_operand.back() == 'x' || a_operand.back() == 'y' || a_operand.back() == 'z');

    if (isComponent) {
      base  = a_operand.substr(0, size - 2);
      found = lookup(base);
    }

    if (found == a_variables.end() || (isComponent && found->second != Shape::Vector)) {
      MayDay::Error(
        ("DerivedVariables - " + a_path + ": " + a_op + " of the unknown variable '" + a_operand + "'").c_str());
    }
  }

  if (std::find(s_meshVariables.begin(), s_meshVariables.end(), base) != s_meshVariables.end()) {
    MayDay::Error(("DerivedVariables - " + a_path + ": " + a_op +
                   " takes a published or derived variable, not the mesh variable '" + base + "'")
                    .c_str());
  }

  // grad, argmax and argmin take a scalar, div a vector, and max_all and min_all either.
  const bool wantsScalar = (a_op == "grad" || a_op == "argmax" || a_op == "argmin");
  const bool wantsVector = (a_op == "div");

  if ((wantsScalar && shape != Shape::Scalar) || (wantsVector && shape != Shape::Vector)) {
    const std::string hint = (a_op == "argmax" || a_op == "argmin")
                               ? " (use the norm of the vector in a derived variable, or a component such as " +
                                   a_operand + ".x)"
                               : "";

    MayDay::Error(("DerivedVariables - " + a_path + ": " + a_op + " takes a " + (wantsVector ? "vector" : "scalar") +
                   ", but '" + a_operand + "' is not one" + hint)
                    .c_str());
  }

  if (a_op == "grad" || a_op == "argmax" || a_op == "argmin") {
    return Shape::Vector;
  }
  if (a_op == "div") {
    return Shape::Scalar;
  }

  return shape;
}

void
DerivedVariables::check(const VariableTable& a_variables) const
{
  CH_TIME("DerivedVariables::check");

  m_shapes.clear();

  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    const std::string& name = m_expressions[i].first;
    const std::string  path = m_plotted[i] ? "derived." + name : name;

    if (a_variables.find(name) != nullptr) {
      MayDay::Error(("DerivedVariables - " + path + ": the name is taken by a published variable").c_str());
    }

    const std::vector<Expression::Variable> variables = this->variablesBefore(a_variables, i);

    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> calls;

    const std::string text = DerivedVariables::substitute(path, m_expressions[i].second, calls);

    // A value is evaluated once, so it reads the time and the results of its calls, but no cell variables.
    std::vector<Expression::Variable> bound = m_value[i] ? std::vector<Expression::Variable>{{"t", Shape::Scalar}}
                                                         : variables;

    for (const auto& [callName, call] : calls) {
      const Shape shape = DerivedVariables::callShape(path, call.first, call.second, variables);

      if (m_value[i] && (call.first == "grad" || call.first == "div")) {
        MayDay::Error(("DerivedVariables - " + path + ": a value is a single number or vector, so it takes no " +
                       call.first + "; use " + call.first + " in a derived variable and reduce that")
                        .c_str());
      }

      bound.emplace_back(callName, shape);
    }

    std::string error = Expression::validate(text, m_operators, bound);

    if (!(error.empty())) {
      if (m_value[i]) {
        error += " (a value uses variables only through max_all, min_all, argmax and argmin)";
      }

      MayDay::Error(("DerivedVariables - " + path + ": " + error).c_str());
    }

    m_shapes.emplace_back(Expression(text, m_operators, bound).shape());
  }
}

bool
DerivedVariables::empty() const noexcept
{
  return m_expressions.empty();
}

int
DerivedVariables::numberOfPlotComponents() const noexcept
{
  int numComp = 0;

  for (int i = 0; i < static_cast<int>(m_shapes.size()); i++) {
    if (m_plotted[i]) {
      numComp += (m_shapes[i] == Shape::Vector) ? SpaceDim : 1;
    }
  }

  return numComp;
}

Vector<std::string>
DerivedVariables::plotNames() const noexcept
{
  Vector<std::string> names;

  for (int i = 0; i < static_cast<int>(m_shapes.size()); i++) {
    const std::string& name = m_expressions[i].first;

    if (!(m_plotted[i])) {
      continue;
    }

    if (m_shapes[i] == Shape::Vector) {
      for (const auto& component : VariableTable::vectorComponents()) {
        names.push_back(name + "." + component);
      }
    }
    else {
      names.push_back(name);
    }
  }

  return names;
}

EBAMRCellData*
DerivedVariables::find(const std::string& a_name) noexcept
{
  for (auto& data : m_data) {
    if (data.first == a_name) {
      return &(data.second);
    }
  }

  return nullptr;
}

const EBAMRCellData*
DerivedVariables::data(const std::string& a_name) const noexcept
{
  for (const auto& data : m_data) {
    if (data.first == a_name) {
      return &(data.second);
    }
  }

  return nullptr;
}

const std::vector<Real>*
DerivedVariables::value(const std::string& a_name) const noexcept
{
  for (const auto& value : m_values) {
    if (value.first == a_name) {
      return &(value.second);
    }
  }

  return nullptr;
}

void
DerivedVariables::clear() noexcept
{
  m_data.clear();
  m_values.clear();
}

EBAMRCellData&
DerivedVariables::fill(const VariableTable&          a_variables,
                       const std::string&            a_name,
                       const RefCountedPtr<AmrMesh>& a_amr,
                       const std::string&            a_realm)
{
  CH_TIME("DerivedVariables::fill");

  EBAMRCellData* existing = this->find(a_name);

  if (existing != nullptr) {
    return *existing;
  }

  const VariableTable::Variable* variable = a_variables.find(a_name);

  EBAMRCellData data;

  if (variable == nullptr) {
    MayDay::Error(("DerivedVariables::fill - no variable named '" + a_name + "'").c_str());
  }
  else {
    a_amr->allocate(data, a_realm, phase::gas, VariableTable::numberOfComponents(*variable));

    DataOps::setValue(data, 0.0);

    for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
      int comp = 0;

      variable->plot(*data[lvl], comp, a_realm, lvl);
    }
  }

  m_data.emplace_back(a_name, data);

  return m_data.back().second;
}

EBAMRCellData&
DerivedVariables::operand(const VariableTable&          a_variables,
                          const std::string&            a_name,
                          const RefCountedPtr<AmrMesh>& a_amr,
                          const std::string&            a_realm)
{
  CH_TIME("DerivedVariables::operand");

  EBAMRCellData* existing = this->find(a_name);

  if (existing != nullptr) {
    return *existing;
  }

  const std::size_t size        = a_name.size();
  const bool        isComponent = a_variables.find(a_name) == nullptr && size > 2 && a_name[size - 2] == '.' &&
                           (a_name.back() == 'x' || a_name.back() == 'y' || a_name.back() == 'z');

  if (!isComponent) {
    return this->fill(a_variables, a_name, a_amr, a_realm);
  }

  // A copy of the vector's data refers to the same levels, and stays valid when the pass adds data.
  const EBAMRCellData vector = this->fill(a_variables, a_name.substr(0, size - 2), a_amr, a_realm);
  const int           comp   = a_name.back() - 'x';

  EBAMRCellData component;

  a_amr->allocate(component, a_realm, phase::gas, 1);

  DataOps::setValue(component, 0.0);

  if (comp < SpaceDim) {
    DataOps::copy(component, vector, Interval(0, 0), Interval(comp, comp));
  }

  m_data.emplace_back(a_name, component);

  return m_data.back().second;
}

EBAMRCellData
DerivedVariables::stencil(const std::string&            a_op,
                          EBAMRCellData&                a_operand,
                          const RefCountedPtr<AmrMesh>& a_amr,
                          const std::string&            a_realm)
{
  CH_TIME("DerivedVariables::stencil");

  // The gradient reaches into the ghost cells and across refinement boundaries.
  a_amr->conservativeAverage(a_operand, a_realm, phase::gas);
  a_amr->interpGhostMG(a_operand, a_realm, phase::gas);

  EBAMRCellData result;

  if (a_op == "grad") {
    a_amr->allocate(result, a_realm, phase::gas, SpaceDim);

    a_amr->computeGradient(result, a_operand, a_realm, phase::gas);
  }
  else {
    EBAMRCellData component;
    EBAMRCellData gradient;

    a_amr->allocate(result, a_realm, phase::gas, 1);
    a_amr->allocate(component, a_realm, phase::gas, 1);
    a_amr->allocate(gradient, a_realm, phase::gas, SpaceDim);

    DataOps::setValue(result, 0.0);

    for (int dir = 0; dir < SpaceDim; dir++) {
      DataOps::copy(component, a_operand, Interval(0, 0), Interval(dir, dir));

      a_amr->interpGhostMG(component, a_realm, phase::gas);
      a_amr->computeGradient(gradient, component, a_realm, phase::gas);

      for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
        const DataIterator& dit  = a_amr->getGrids(a_realm)[lvl].dataIterator();
        const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          (*result[lvl])[din].plus((*gradient[lvl])[din], dir, 0, 1);
        }
      }
    }

    // In axisymmetric coordinates the divergence has the term v_r/r. Cell centers lie off the axis.
    if (Measure::axisymmetric) {
      for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
        const DataIterator& dit  = a_amr->getGrids(a_realm)[lvl].dataIterator();
        const int           nbox = dit.size();
        const Real          dr   = a_amr->getDx()[lvl][0];
        const Real          rLow = a_amr->getProbLo()[0];

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          FArrayBox&       div = (*result[lvl])[din].getFArrayBox();
          const FArrayBox& v   = (*a_operand[lvl])[din].getFArrayBox();

          for (BoxIterator bit(div.box()); bit.ok(); ++bit) {
            const IntVect iv = bit();
            const Real    r  = rLow + (iv[0] + 0.5) * dr;

            div(iv, 0) += v(iv, 0) / r;
          }
        }
      }
    }
  }

  for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
    const DataIterator& dit  = a_amr->getGrids(a_realm)[lvl].dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      for (int comp = 0; comp < result[lvl]->nComp(); comp++) {
        (*result[lvl])[din].setCoveredCellVal(0.0, comp);
      }
    }
  }

  a_amr->conservativeAverage(result, a_realm, phase::gas);

  return result;
}

std::vector<Real>
DerivedVariables::reduce(const std::string&            a_op,
                         const EBAMRCellData&          a_operand,
                         const RefCountedPtr<AmrMesh>& a_amr,
                         const std::string&            a_realm)
{
  CH_TIME("DerivedVariables::reduce");

  const AMRMask& mask   = a_amr->getValidCells(a_realm);
  const RealVect probLo = a_amr->getProbLo();

  if (a_op == "max_all" || a_op == "min_all") {
    const bool isMax   = (a_op == "max_all");
    const int  numComp = a_operand[0]->nComp();

    std::vector<Real> ret;

    for (int comp = 0; comp < numComp; comp++) {
      Real extremum = isMax ? -std::numeric_limits<Real>::max() : std::numeric_limits<Real>::max();

      for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl  = a_amr->getGrids(a_realm)[lvl];
        const DataIterator&      dit  = dbl.dataIterator();
        const int                nbox = dit.size();

        Real levelMax = -std::numeric_limits<Real>::max();
        Real levelMin = std::numeric_limits<Real>::max();

#pragma omp parallel for schedule(runtime) reduction(max : levelMax) reduction(min : levelMin)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          const EBCellFAB&     fab     = (*a_operand[lvl])[din];
          const EBISBox&       ebisbox = fab.getEBISBox();
          const FArrayBox&     values  = fab.getFArrayBox();
          const BaseFab<bool>& isValid = (*mask[lvl])[din];

          for (BoxIterator bit(dbl[din]); bit.ok(); ++bit) {
            const IntVect iv = bit();

            if (isValid(iv) && !(ebisbox.isCovered(iv))) {
              levelMax = std::max(levelMax, values(iv, comp));
              levelMin = std::min(levelMin, values(iv, comp));
            }
          }
        }

        extremum = isMax ? std::max(extremum, levelMax) : std::min(extremum, levelMin);
      }

      ret.emplace_back(isMax ? ParallelOps::max(extremum) : ParallelOps::min(extremum));
    }

    if (numComp > 1 && SpaceDim == 2) {
      ret.emplace_back(0.0);
    }

    return ret;
  }

  // argmax and argmin: the first cell of the extremum, in level and box order, so that threads do not change it.
  const bool isMax = (a_op == "argmax");

  Real     extremum = isMax ? -std::numeric_limits<Real>::max() : std::numeric_limits<Real>::max();
  RealVect position = RealVect::Zero;

  for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl  = a_amr->getGrids(a_realm)[lvl];
    const DataIterator&      dit  = dbl.dataIterator();
    const int                nbox = dit.size();
    const RealVect           dx   = a_amr->getDx()[lvl];

    std::vector<Real>     boxExtremum(nbox, extremum);
    std::vector<RealVect> boxPosition(nbox, RealVect::Zero);
    std::vector<bool>     boxFound(nbox, false);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const EBCellFAB&     fab     = (*a_operand[lvl])[din];
      const EBISBox&       ebisbox = fab.getEBISBox();
      const FArrayBox&     values  = fab.getFArrayBox();
      const BaseFab<bool>& isValid = (*mask[lvl])[din];

      Real    best  = isMax ? -std::numeric_limits<Real>::max() : std::numeric_limits<Real>::max();
      IntVect where = IntVect::Zero;
      bool    found = false;

      for (BoxIterator bit(dbl[din]); bit.ok(); ++bit) {
        const IntVect iv = bit();

        if (isValid(iv) && !(ebisbox.isCovered(iv))) {
          const Real v = values(iv, 0);

          if (!found || (isMax ? v > best : v < best)) {
            best  = v;
            where = iv;
            found = true;
          }
        }
      }

      boxExtremum[mybox] = best;
      boxPosition[mybox] = probLo + (RealVect(where) + 0.5 * RealVect::Unit) * dx;
      boxFound[mybox]    = found;
    }

    for (int mybox = 0; mybox < nbox; mybox++) {
      if (boxFound[mybox] && (isMax ? boxExtremum[mybox] > extremum : boxExtremum[mybox] < extremum)) {
        extremum = boxExtremum[mybox];
        position = boxPosition[mybox];
      }
    }
  }

  const std::pair<Real, RealVect> global = isMax ? ParallelOps::max(extremum, position)
                                                 : ParallelOps::min(extremum, position);

  return {global.second[0], global.second[1], SpaceDim == 3 ? global.second[SpaceDim - 1] : 0.0};
}

void
DerivedVariables::evaluate(const VariableTable&          a_variables,
                           const RefCountedPtr<AmrMesh>& a_amr,
                           const std::string&            a_realm,
                           const Real                    a_time)
{
  CH_TIME("DerivedVariables::evaluate");

  if (m_shapes.size() != m_expressions.size()) {
    this->check(a_variables);
  }

  m_data.clear();
  m_values.clear();

  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    const std::string& name = m_expressions[i].first;
    const std::string  path = m_plotted[i] ? "derived." + name : name;

    // Stencils become variables of their own, and reductions numbers, each bound to the name its call stands for.
    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> calls;

    const std::string text = DerivedVariables::substitute(path, m_expressions[i].second, calls);

    const std::vector<Expression::Variable> before = this->variablesBefore(a_variables, i);

    std::vector<Expression::Variable> variables = m_value[i] ? std::vector<Expression::Variable>{{"t", Shape::Scalar}}
                                                             : before;

    for (const auto& [callName, call] : calls) {
      const std::string& op = call.first;

      // A call that an earlier expression of the pass made is computed once.
      if (this->find(callName) == nullptr && this->value(callName) == nullptr) {
        EBAMRCellData& data = this->operand(a_variables, call.second, a_amr, a_realm);

        if (op == "grad" || op == "div") {
          EBAMRCellData result = DerivedVariables::stencil(op, data, a_amr, a_realm);

          m_data.emplace_back(callName, result);
        }
        else {
          std::vector<Real> result = DerivedVariables::reduce(op, data, a_amr, a_realm);

          m_values.emplace_back(callName, result);
        }
      }

      variables.emplace_back(callName, DerivedVariables::callShape(path, op, call.second, before));
    }

    // A value is evaluated once, from the time and its reductions.
    if (m_value[i]) {
      const Expression expression(text, m_operators, variables);

      std::vector<Real> inputs;

      for (const auto& variable : variables) {
        if (variable.first == "t") {
          inputs.emplace_back(a_time);
        }
        else {
          const std::vector<Real>* reduced = this->value(variable.first);

          inputs.insert(inputs.end(), reduced->begin(), reduced->end());
        }
      }

      std::vector<const Real*> pointers;

      for (const Real& input : inputs) {
        pointers.emplace_back(&input);
      }

      std::vector<Real>  result(expression.shape() == Shape::Vector ? 3 : 1, 0.0);
      std::vector<Real*> outputs;

      for (Real& component : result) {
        outputs.emplace_back(&component);
      }

      expression.evaluate(pointers.data(), outputs.data(), 1);

      m_values.emplace_back(name, result);

      continue;
    }

    // The expression reads only the variables it uses, in the order they are declared.
    std::vector<Expression::Variable> used;

    {
      const Expression               all(text, m_operators, variables);
      const std::vector<std::string> names = all.usedVariables();

      for (const auto& variable : variables) {
        if (std::find(names.begin(), names.end(), variable.first) != names.end()) {
          used.emplace_back(variable);
        }
      }
    }

    const Expression expression(text, m_operators, used);

    const bool usesNormal = std::find_if(used.begin(), used.end(), [](const Expression::Variable& a_variable) {
                              return a_variable.first == "n";
                            }) != used.end();

    // Fill the inputs before taking their addresses, since filling adds to the data of the pass. Reductions are
    // numbers.
    for (const auto& variable : used) {
      const bool isMeshVariable = std::find(s_meshVariables.begin(), s_meshVariables.end(), variable.first) !=
                                  s_meshVariables.end();

      if (!isMeshVariable && this->value(variable.first) == nullptr) {
        this->fill(a_variables, variable.first, a_amr, a_realm);
      }
    }

    std::vector<const EBAMRCellData*> inputs;

    for (const auto& variable : used) {
      inputs.emplace_back(this->find(variable.first));
    }

    const int numComp = (expression.shape() == Shape::Vector) ? SpaceDim : 1;

    EBAMRCellData result;

    a_amr->allocate(result, a_realm, phase::gas, numComp);

    for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
      const DataIterator& dit    = a_amr->getGrids(a_realm)[lvl].dataIterator();
      const int           nbox   = dit.size();
      const RealVect      dx     = a_amr->getDx()[lvl];
      const RealVect      probLo = a_amr->getProbLo();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        FArrayBox& output = (*result[lvl])[din].getFArrayBox();

        const Box box = output.box();
        const int n   = box.numPts();

        // The cell centers of the box, in the order of the data.
        std::vector<std::vector<Real>> position(3, std::vector<Real>(n, 0.0));

        int cell = 0;

        for (BoxIterator bit(box); bit.ok(); ++bit, ++cell) {
          for (int dir = 0; dir < SpaceDim; dir++) {
            position[dir][cell] = probLo[dir] + (bit()[dir] + 0.5) * dx[dir];
          }
        }

        // The normal of the cut cells, out of the gas, and zero elsewhere. A cell with several volumes takes the
        // normal of its first.
        std::vector<std::vector<Real>> normal(3, std::vector<Real>(n, 0.0));

        if (usesNormal) {
          const EBISBox& ebisbox = (*result[lvl])[din].getEBISBox();
          const Box      valid   = a_amr->getGrids(a_realm)[lvl][din];

          cell = 0;

          for (BoxIterator bit(box); bit.ok(); ++bit, ++cell) {
            if (valid.contains(bit()) && ebisbox.isIrregular(bit())) {
              const RealVect normalVector = ebisbox.normal(VolIndex(bit(), 0));

              for (int dir = 0; dir < SpaceDim; dir++) {
                normal[dir][cell] = -normalVector[dir];
              }
            }
          }
        }

        const Real dxMax = dx[dx.maxDir(false)];
        const Real dxMin = dx[dx.minDir(false)];

        std::vector<std::vector<Real>> constants;
        std::vector<const Real*>       pointers;

        const auto constant = [&constants, n](const Real a_value) -> const Real* {
          constants.emplace_back(n, a_value);

          return constants.back().data();
        };

        constants.reserve(16);

        for (int j = 0; j < static_cast<int>(used.size()); j++) {
          const std::string& variable = used[j].first;

          if (variable == "pos") {
            pointers.insert(pointers.end(), {position[0].data(), position[1].data(), position[2].data()});
          }
          else if (variable == "x" || variable == "y" || variable == "z") {
            pointers.emplace_back(position[variable[0] - 'x'].data());
          }
          else if (variable == "t") {
            pointers.emplace_back(constant(a_time));
          }
          else if (variable == "dx") {
            const Real* xyz[3] = {constant(dx[0]), constant(dx[1]), constant(SpaceDim == 3 ? dx[SpaceDim - 1] : 0.0)};

            pointers.insert(pointers.end(), {xyz[0], xyz[1], xyz[2]});
          }
          else if (variable == "dx_max") {
            pointers.emplace_back(constant(dxMax));
          }
          else if (variable == "dx_min") {
            pointers.emplace_back(constant(dxMin));
          }
          else if (variable == "level") {
            pointers.emplace_back(constant(Real(lvl)));
          }
          else if (variable == "n") {
            pointers.insert(pointers.end(), {normal[0].data(), normal[1].data(), normal[2].data()});
          }
          else if (const std::vector<Real>* reduced = this->value(variable)) {
            for (const Real component : *reduced) {
              pointers.emplace_back(constant(component));
            }
          }
          else {
            const FArrayBox& input = (*(*inputs[j])[lvl])[din].getFArrayBox();

            for (int comp = 0; comp < input.nComp(); comp++) {
              pointers.emplace_back(input.dataPtr(comp));
            }

            if (used[j].second == Shape::Vector && SpaceDim == 2) {
              pointers.emplace_back(constant(0.0));
            }
          }
        }

        // A vector's third component is discarded in 2D.
        std::vector<Real>  discard(n);
        std::vector<Real*> outputs;

        for (int comp = 0; comp < numComp; comp++) {
          outputs.emplace_back(output.dataPtr(comp));
        }

        if (expression.shape() == Shape::Vector && SpaceDim == 2) {
          outputs.emplace_back(discard.data());
        }

        expression.evaluate(pointers.data(), outputs.data(), n);

        for (int comp = 0; comp < numComp; comp++) {
          (*result[lvl])[din].setCoveredCellVal(0.0, comp);
        }
      }
    }

    // Plotted variables are averaged onto the coarser cells that finer levels cover. Hidden expressions keep the value
    // of each level.
    if (m_plotted[i]) {
      a_amr->conservativeAverage(result, a_realm, phase::gas);
    }

    m_data.emplace_back(name, result);
  }
}

void
DerivedVariables::writePlotData(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const
{
  CH_TIME("DerivedVariables::writePlotData");

  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    const std::string& name = m_expressions[i].first;

    if (!(m_plotted[i])) {
      continue;
    }

    const EBAMRCellData* derived = this->data(name);

    if (derived == nullptr) {
      MayDay::Error(("DerivedVariables::writePlotData - '" + name + "' was not evaluated").c_str());
    }
    else {
      const int numComp = (*derived)[a_level]->nComp();

      (*derived)[a_level]->localCopyTo(Interval(0, numComp - 1), a_output, Interval(a_comp, a_comp + numComp - 1));

      a_comp += numComp;
    }
  }
}

#include <CD_NamespaceFooter.H>
