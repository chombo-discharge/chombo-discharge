/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_VariableTable.cpp
 * @brief  Implementation of CD_VariableTable.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

VariableTable::VariableTable() noexcept
{}

VariableTable::~VariableTable() noexcept
{}

void
VariableTable::add(const std::string&              a_name,
                   const std::string&              a_unit,
                   const Kind                      a_kind,
                   const Location::Cell            a_location,
                   const std::vector<std::string>& a_components,
                   const bool                      a_plotted,
                   const Plot&                     a_plot)
{
  if (this->find(a_name) != nullptr) {
    MayDay::Error(("VariableTable::add - the table already has a variable named '" + a_name + "'").c_str());
  }

  if (a_plotted && !a_plot) {
    MayDay::Error(("VariableTable::add - variable '" + a_name + "' is plotted but has no plot function").c_str());
  }

  m_variables.emplace_back(Variable{a_name, a_unit, a_kind, a_location, a_components, a_plotted, a_plot});
}

void
VariableTable::append(const VariableTable& a_table, const std::string& a_prefix)
{
  for (const auto& variable : a_table.m_variables) {
    this->add(a_prefix + "." + variable.name,
              variable.unit,
              variable.kind,
              variable.location,
              variable.components,
              variable.plotted,
              variable.plot);
  }
}

const VariableTable::Variable*
VariableTable::find(const std::string& a_name) const noexcept
{
  for (const auto& variable : m_variables) {
    if (variable.name == a_name) {
      return &variable;
    }
  }

  return nullptr;
}

const std::vector<VariableTable::Variable>&
VariableTable::variables() const noexcept
{
  return m_variables;
}

std::vector<std::string>
VariableTable::vectorComponents() noexcept
{
  std::vector<std::string> components = {"x", "y"};

  if (SpaceDim == 3) {
    components.emplace_back("z");
  }

  return components;
}

int
VariableTable::numberOfComponents(const Variable& a_variable) noexcept
{
  return a_variable.components.empty() ? 1 : static_cast<int>(a_variable.components.size());
}

int
VariableTable::numberOfPlotComponents() const noexcept
{
  int numComp = 0;

  for (const auto& variable : m_variables) {
    if (variable.plotted) {
      numComp += VariableTable::numberOfComponents(variable);
    }
  }

  return numComp;
}

Vector<std::string>
VariableTable::plotNames() const noexcept
{
  Vector<std::string> names;

  for (const auto& variable : m_variables) {
    if (variable.plotted) {
      if (variable.components.empty()) {
        names.push_back(variable.name);
      }

      for (const auto& component : variable.components) {
        names.push_back(variable.name + "." + component);
      }
    }
  }

  return names;
}

void
VariableTable::writePlotData(LevelData<EBCellFAB>& a_output,
                             int&                  a_comp,
                             const std::string&    a_outputRealm,
                             const int             a_level) const
{
  for (const auto& variable : m_variables) {
    if (variable.plotted) {
      const int first = a_comp;

      variable.plot(a_output, a_comp, a_outputRealm, a_level);

      if (a_comp - first != VariableTable::numberOfComponents(variable)) {
        MayDay::Error(("VariableTable::writePlotData - variable '" + variable.name + "' wrote " +
                       std::to_string(a_comp - first) + " components but has " +
                       std::to_string(VariableTable::numberOfComponents(variable)))
                        .c_str());
      }
    }
  }
}

#include <CD_NamespaceFooter.H>
