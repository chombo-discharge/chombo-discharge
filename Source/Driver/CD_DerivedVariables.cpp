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
#include <iomanip>
#include <limits>
#include <regex>
#include <sstream>

// Chombo includes
#include <BoxIterator.H>
#include <MayDay.H>

// Our includes
#include <CD_DerivedVariables.H>
#include <CD_DataOps.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_NamespaceHeader.H>

const std::vector<std::string> DerivedVariables::s_nameOperators = {"grad", "div", "max_all", "min_all"};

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
  }
}

void
DerivedVariables::addHidden(const std::string& a_name, const std::string& a_text)
{
  m_expressions.emplace_back(a_name, a_text);
  m_plotted.emplace_back(false);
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
DerivedVariables::substitute(const std::string&                                                             a_name,
                             const std::string&                                                             a_text,
                             std::vector<std::pair<std::string, std::pair<std::string, std::string>>>&      a_stencils,
                             const std::function<Real(const std::string& a_op, const std::string& a_name)>& a_reduce)
{
  static const std::regex call(R"(\b(grad|div|max_all|min_all)\s*\(\s*([A-Za-z_]\w*(?:\.[A-Za-z_]\w*)*)\s*\))");
  static const std::regex anyCall(R"(\b(grad|div|max_all|min_all)\s*\()");

  std::string ret;
  std::size_t last = 0;

  for (auto it = std::sregex_iterator(a_text.begin(), a_text.end(), call); it != std::sregex_iterator(); ++it) {
    const std::smatch& match = *it;

    const std::string op      = match[1].str();
    const std::string operand = match[2].str();

    ret += a_text.substr(last, static_cast<std::size_t>(match.position(0)) - last);

    if (op == "grad" || op == "div") {
      // The name holds a dot, which the name of a derived variable cannot, and differs between operands, so that equal
      // calls share one result.
      const std::string name = op + "." + operand;

      const bool known = std::find_if(
                           a_stencils.begin(),
                           a_stencils.end(),
                           [&name](
                             const std::pair<std::string, std::pair<std::string, std::string>>& a_stencil) -> bool {
                             return a_stencil.first == name;
                           }) != a_stencils.end();

      if (!known) {
        a_stencils.emplace_back(name, std::make_pair(op, operand));
      }

      ret += name;
    }
    else {
      std::ostringstream value;

      value << std::setprecision(std::numeric_limits<Real>::max_digits10) << a_reduce(op, operand);

      ret += "(" + value.str() + ")";
    }

    last = static_cast<std::size_t>(match.position(0) + match.length(0));
  }

  ret += a_text.substr(last);

  if (std::regex_search(ret, anyCall)) {
    MayDay::Error(("DerivedVariables - derived." + a_name +
                   ": grad, div, max_all and min_all take the name of a variable, not an expression")
                    .c_str());
  }

  return ret;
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

    std::vector<Expression::Variable> variables = this->variablesBefore(a_variables, i);

    // The shape an operand must have, or an error.
    const auto operand = [&variables, &path](const std::string& a_op, const std::string& a_operand) -> void {
      const Shape wanted = (a_op == "div") ? Shape::Vector : Shape::Scalar;

      const auto it = std::find_if(variables.begin(),
                                   variables.end(),
                                   [&a_operand](const Expression::Variable& a_variable) -> bool {
                                     return a_variable.first == a_operand;
                                   });

      const bool isMeshVariable = std::find(s_meshVariables.begin(), s_meshVariables.end(), a_operand) !=
                                  s_meshVariables.end();

      if (it == variables.end()) {
        MayDay::Error(
          ("DerivedVariables - " + path + ": " + a_op + " of the unknown variable '" + a_operand + "'").c_str());
      }
      if (isMeshVariable) {
        MayDay::Error(("DerivedVariables - " + path + ": " + a_op +
                       " takes a published or derived variable, not the mesh variable '" + a_operand + "'")
                        .c_str());
      }
      if (it->second != wanted) {
        MayDay::Error(("DerivedVariables - " + path + ": " + a_op + " takes a " +
                       (wanted == Shape::Vector ? "vector" : "scalar") + ", but '" + a_operand + "' is not one")
                        .c_str());
      }
    };

    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> stencils;

    const std::string text = DerivedVariables::substitute(
      name,
      m_expressions[i].second,
      stencils,
      [&operand](const std::string& a_op, const std::string& a_operand) -> Real {
        operand(a_op, a_operand);

        return 0.0;
      });

    for (const auto& [stencilName, call] : stencils) {
      operand(call.first, call.second);

      variables.emplace_back(stencilName, call.first == "grad" ? Shape::Vector : Shape::Scalar);
    }

    const std::string error = Expression::validate(text, m_operators, variables);

    if (!(error.empty())) {
      MayDay::Error(("DerivedVariables - " + path + ": " + error).c_str());
    }

    m_shapes.emplace_back(Expression(text, m_operators, variables).shape());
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

void
DerivedVariables::clear() noexcept
{
  m_data.clear();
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

    // In axisymmetric coordinates the divergence has the term v_r/r. Cell centres lie off the axis.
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

Real
DerivedVariables::reduce(const std::string&            a_op,
                         const EBAMRCellData&          a_operand,
                         const RefCountedPtr<AmrMesh>& a_amr,
                         const std::string&            a_realm)
{
  CH_TIME("DerivedVariables::reduce");

  const bool isMax = (a_op == "max_all");

  Real ret = isMax ? -std::numeric_limits<Real>::max() : std::numeric_limits<Real>::max();

  for (int lvl = 0; lvl <= a_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl  = a_amr->getGrids(a_realm)[lvl];
    const DataIterator&      dit  = dbl.dataIterator();
    const int                nbox = dit.size();
    const AMRMask&           mask = a_amr->getValidCells(a_realm);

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
          levelMax = std::max(levelMax, values(iv, 0));
          levelMin = std::min(levelMin, values(iv, 0));
        }
      }
    }

    ret = isMax ? std::max(ret, levelMax) : std::min(ret, levelMin);
  }

  return isMax ? ParallelOps::max(ret) : ParallelOps::min(ret);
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

  for (int i = 0; i < static_cast<int>(m_expressions.size()); i++) {
    const std::string& name = m_expressions[i].first;

    // Reductions become numbers, and stencils variables of their own.
    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> stencils;

    const auto reduction = [this, &a_variables, &a_amr, &a_realm](const std::string& a_op,
                                                                  const std::string& a_operand) -> Real {
      return DerivedVariables::reduce(a_op, this->fill(a_variables, a_operand, a_amr, a_realm), a_amr, a_realm);
    };

    const std::string text = DerivedVariables::substitute(name, m_expressions[i].second, stencils, reduction);

    std::vector<Expression::Variable> variables = this->variablesBefore(a_variables, i);

    for (const auto& [stencilName, call] : stencils) {
      // A stencil that an earlier expression of the pass used is computed once.
      if (this->find(stencilName) == nullptr) {
        EBAMRCellData result = DerivedVariables::stencil(call.first,
                                                         this->fill(a_variables, call.second, a_amr, a_realm),
                                                         a_amr,
                                                         a_realm);

        m_data.emplace_back(stencilName, result);
      }

      variables.emplace_back(stencilName, call.first == "grad" ? Shape::Vector : Shape::Scalar);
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

    // Fill the inputs before taking their addresses, since filling adds to the data of the pass.
    for (const auto& variable : used) {
      const bool isMeshVariable = std::find(s_meshVariables.begin(), s_meshVariables.end(), variable.first) !=
                                  s_meshVariables.end();

      if (!isMeshVariable) {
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

        // The cell centres of the box, in the order of the data.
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
