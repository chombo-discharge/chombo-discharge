/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Solver.cpp
 * @brief  Implementation of CD_Solver.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_Solver.H>
#include <CD_Case.H>
#include <CD_NamespaceHeader.H>

void
Solver::setCasePath(const std::string& a_casePath) noexcept
{
  m_casePath = a_casePath;
}

const std::string&
Solver::getCasePath() const noexcept
{
  return m_casePath;
}

void
Solver::readCaseBlock()
{
  CH_TIME("Solver::readCaseBlock()");

  CH_assert(m_optionsTable != nullptr);

  const Case::Json block = Case::active().block(m_casePath, *m_optionsTable, m_className);

  if (!(m_caseBlock.is_null())) {
    m_optionsTable->reportStaticChanges(block, m_caseBlock, m_casePath);
  }

  m_caseBlock = block;
}

#include <CD_NamespaceFooter.H>
