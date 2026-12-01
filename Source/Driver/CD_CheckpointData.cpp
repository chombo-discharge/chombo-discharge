/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CheckpointData.cpp
 * @brief  Implementation of CD_CheckpointData.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_CheckpointData.H>
#include <CD_DischargeIO.H>
#include <CD_NamespaceHeader.H>

CheckpointData::CheckpointData(const RefCountedPtr<AmrMesh>& a_amr,
                               const int                     a_level,
                               const bool                    a_perVariableFormat) noexcept
{
  CH_TIME("CheckpointData::CheckpointData");

  CH_assert(!(a_amr.isNull()));
  CH_assert(a_level >= 0);

  m_amr               = a_amr;
  m_level             = a_level;
  m_perVariableFormat = a_perVariableFormat;
}

CheckpointData::~CheckpointData() noexcept
{}

int
CheckpointData::getLevel() const noexcept
{
  return m_level;
}

void
CheckpointData::writeVariable(const std::string&          a_name,
                              const std::string&          a_realm,
                              const phase::which_phase    a_phase,
                              const LevelData<EBCellFAB>& a_data) noexcept
{
  this->addVariable(Variable{a_name, a_realm, a_phase, &a_data, nullptr, RefCountedPtr<LevelData<EBCellFAB>>()});
}

void
CheckpointData::writeVariable(const std::string&                         a_name,
                              const std::string&                         a_realm,
                              const phase::which_phase                   a_phase,
                              const RefCountedPtr<LevelData<EBCellFAB>>& a_storage) noexcept
{
  CH_assert(!(a_storage.isNull()));

  this->addVariable(Variable{a_name, a_realm, a_phase, &(*a_storage), nullptr, a_storage});
}

void
CheckpointData::readVariable(const std::string&       a_name,
                             const std::string&       a_realm,
                             const phase::which_phase a_phase,
                             LevelData<EBCellFAB>&    a_data) noexcept
{
  this->addVariable(Variable{a_name, a_realm, a_phase, nullptr, &a_data, RefCountedPtr<LevelData<EBCellFAB>>()});
}

void
CheckpointData::readVariable(const std::string&                         a_name,
                             const std::string&                         a_realm,
                             const phase::which_phase                   a_phase,
                             const RefCountedPtr<LevelData<EBCellFAB>>& a_storage) noexcept
{
  CH_assert(!(a_storage.isNull()));

  this->addVariable(Variable{a_name, a_realm, a_phase, nullptr, &(*a_storage), a_storage});
}

void
CheckpointData::afterRead(const std::function<void()>& a_action) noexcept
{
  m_afterRead.emplace_back(a_action);
}

void
CheckpointData::addVariable(const Variable& a_variable) noexcept
{
  CH_TIME("CheckpointData::addVariable");

  this->checkName(a_variable.m_name);

  m_variables.emplace_back(a_variable);

#ifdef CH_USE_HDF5
  // In the per-variable format, every variable is written or read on its own, in the order of the declarations.
  if (m_perVariableFormat) {
    const Variable               variable = a_variable;
    const RefCountedPtr<AmrMesh> amr      = m_amr;
    const int                    level    = m_level;

    m_transfers.emplace_back([variable, amr, level](HDF5Handle& a_handle) -> void {
      if (variable.m_source != nullptr) {
        write(a_handle, *variable.m_source, variable.m_name);
      }
      else {
        const int nComp = variable.m_destination->nComp();

        const int status = read<EBCellFAB>(a_handle,
                                           *variable.m_destination,
                                           variable.m_name,
                                           amr->getGrids(variable.m_realm)[level],
                                           Interval(0, nComp - 1),
                                           false);

        if (status != 0) {
          MayDay::Error(
            ("CheckpointData - could not read variable '" + variable.m_name + "' from the checkpoint file").c_str());
        }
      }
    });
  }
#endif
}

void
CheckpointData::checkName(const std::string& a_name) noexcept
{
  CH_TIME("CheckpointData::checkName");

  for (const auto& name : m_names) {
    if (name == a_name) {
      MayDay::Error(("CheckpointData::checkName - '" + a_name + "' is declared twice").c_str());
    }
  }

  m_names.emplace_back(a_name);
}

void
CheckpointData::checkComponentNames(const std::vector<std::string>& a_names) noexcept
{
  CH_TIME("CheckpointData::checkComponentNames");

  for (std::size_t i = 0; i < a_names.size(); i++) {
    for (std::size_t j = i + 1; j < a_names.size(); j++) {
      if (a_names[i] == a_names[j]) {
        MayDay::Error(("CheckpointData::checkComponentNames - component '" + a_names[i] +
                       "' belongs to two variables of the same realm and phase")
                        .c_str());
      }
    }
  }
}

std::string
CheckpointData::getGroupName(const std::string& a_realm, const phase::which_phase a_phase) noexcept
{
  return "mesh_variables_" + a_realm + ((a_phase == phase::gas) ? "_gas" : "_solid");
}

std::vector<std::string>
CheckpointData::getComponentNames(const std::string& a_name, const int a_nComp) noexcept
{
  std::vector<std::string> names;

  if (a_nComp == 1) {
    names.emplace_back(a_name);
  }
  else {
    for (int comp = 0; comp < a_nComp; comp++) {
      names.emplace_back(a_name + "_" + std::to_string(comp));
    }
  }

  return names;
}

#ifdef CH_USE_HDF5
void
CheckpointData::writeToFile(HDF5Handle& a_handle) const
{
  CH_TIME("CheckpointData::writeToFile");

  for (const auto& variable : m_variables) {
    if (variable.m_source == nullptr) {
      MayDay::Error(
        ("CheckpointData::writeToFile - variable '" + variable.m_name + "' was declared for reading").c_str());
    }
  }

  // In the batched format, the variables of every realm and phase go into one data set, in the order of the realm and
  // phase's first declared variable.
  if (!m_perVariableFormat) {
    std::vector<bool> done(m_variables.size(), false);

    for (std::size_t i = 0; i < m_variables.size(); i++) {
      if (!done[i]) {
        const std::string&       realm = m_variables[i].m_realm;
        const phase::which_phase phase = m_variables[i].m_phase;

        std::vector<const LevelData<EBCellFAB>*> data;
        std::vector<std::string>                 names;

        for (std::size_t j = i; j < m_variables.size(); j++) {
          if (m_variables[j].m_realm == realm && m_variables[j].m_phase == phase) {
            const std::vector<std::string> componentNames = this->getComponentNames(m_variables[j].m_name,
                                                                                    m_variables[j].m_source->nComp());

            data.emplace_back(m_variables[j].m_source);
            names.insert(names.end(), componentNames.begin(), componentNames.end());

            done[j] = true;
          }
        }

        this->checkComponentNames(names);

        DischargeIO::writeCheckpointVariables(a_handle,
                                              this->getGroupName(realm, phase),
                                              data,
                                              names,
                                              m_amr->getEBISLayout(realm, phase)[m_level]);
      }
    }
  }

  for (const auto& transfer : m_transfers) {
    transfer(a_handle);
  }
}

void
CheckpointData::readFromFile(HDF5Handle& a_handle)
{
  CH_TIME("CheckpointData::readFromFile");

  for (const auto& variable : m_variables) {
    if (variable.m_destination == nullptr) {
      MayDay::Error(
        ("CheckpointData::readFromFile - variable '" + variable.m_name + "' was declared for writing").c_str());
    }
  }

  // In the batched format, the variables of every realm and phase are read from one data set.
  if (!m_perVariableFormat) {
    std::vector<bool> done(m_variables.size(), false);

    for (std::size_t i = 0; i < m_variables.size(); i++) {
      if (!done[i]) {
        const std::string&       realm = m_variables[i].m_realm;
        const phase::which_phase phase = m_variables[i].m_phase;

        std::vector<LevelData<EBCellFAB>*> data;
        std::vector<std::string>           names;

        for (std::size_t j = i; j < m_variables.size(); j++) {
          if (m_variables[j].m_realm == realm && m_variables[j].m_phase == phase) {
            const std::vector<std::string> componentNames = this->getComponentNames(
              m_variables[j].m_name,
              m_variables[j].m_destination->nComp());

            data.emplace_back(m_variables[j].m_destination);
            names.insert(names.end(), componentNames.begin(), componentNames.end());

            done[j] = true;
          }
        }

        this->checkComponentNames(names);

        DischargeIO::readCheckpointVariables(a_handle,
                                             this->getGroupName(realm, phase),
                                             data,
                                             names,
                                             m_amr->getEBISLayout(realm, phase)[m_level]);
      }
    }
  }

  for (const auto& transfer : m_transfers) {
    transfer(a_handle);
  }

  for (const auto& action : m_afterRead) {
    action();
  }
}
#endif

#include <CD_NamespaceFooter.H>
