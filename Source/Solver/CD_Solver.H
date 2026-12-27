/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Solver.H
 * @brief  Declaration of the abstract base class of the solvers.
 * @author Robert Marskar
 */

#ifndef CD_SOLVER_H
#define CD_SOLVER_H

// Std includes
#include <string>

// Chombo includes
#include <RefCountedPtr.H>

// Our includes
#include <CD_AmrMesh.H>
#include <CD_Case.H>
#include <CD_CheckpointData.H>
#include <CD_Options.H>
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Abstract base class of the solvers that time steppers hold.
 * @details A solver lives on a realm of an AmrMesh, reads its options from a block of the case, allocates and regrids
 * its data, writes and reads its data in checkpoint files, and publishes its variables. A time stepper lists its
 * solvers with TimeStepper::solvers(), and the defaults of TimeStepper act on them in the order of that list.
 */
class Solver
{
public:
  /**
   * @brief Constructor.
   */
  Solver() = default;

  /**
   * @brief Destructor.
   */
  virtual ~Solver() = default;

  /**
   * @brief Get the name of the solver.
   * @return The name.
   */
  virtual std::string
  getName() const = 0;

  /**
   * @brief Get the realm where the solver lives.
   * @return The realm.
   */
  virtual std::string
  getRealm() const = 0;

  /**
   * @brief Set the realm where the solver lives.
   * @param[in] a_realm Realm.
   */
  virtual void
  setRealm(const std::string& a_realm) = 0;

  /**
   * @brief Set the AmrMesh.
   * @param[in] a_amr AmrMesh.
   */
  virtual void
  setAmr(const RefCountedPtr<AmrMesh>& a_amr) = 0;

  /**
   * @brief Set the verbosity.
   * @param[in] a_verbosity Verbosity.
   */
  virtual void
  setVerbosity(const int a_verbosity) = 0;

  /**
   * @brief Set the time step number, the time and the time step.
   * @param[in] a_step Time step number.
   * @param[in] a_time Time.
   * @param[in] a_dt   Time step.
   */
  virtual void
  setTime(const int a_step, const Real a_time, const Real a_dt) = 0;

  /**
   * @brief Set the dotted path of the block of the case that the solver reads its options from.
   * @details Each kind of solver has a default path, e.g. stepper.field. An application that builds more than one
   * solver of a kind gives each of the others a block of its own, e.g. in app. Call this before parseOptions().
   * @param[in] a_casePath Dotted path of the block.
   */
  void
  setCasePath(const std::string& a_casePath) noexcept;

  /**
   * @brief Get the dotted path of the block of the case that the solver reads its options from.
   * @return The path.
   */
  const std::string&
  getCasePath() const noexcept;

  /**
   * @brief Read the options of the solver.
   */
  virtual void
  parseOptions() = 0;

  /**
   * @brief Read the options of the solver that can change while running.
   */
  virtual void
  parseRuntimeOptions() = 0;

  /**
   * @brief Allocate the data of the solver.
   */
  virtual void
  allocate() = 0;

  /**
   * @brief Register the operators the solver needs with the AmrMesh.
   */
  virtual void
  registerOperators() = 0;

  /**
   * @brief Prepare for a regrid, storing the data that the regrid needs.
   * @param[in] a_lbase          Coarsest level that changes.
   * @param[in] a_oldFinestLevel Finest level before the regrid.
   */
  virtual void
  preRegrid(const int a_lbase, const int a_oldFinestLevel) = 0;

  /**
   * @brief Regrid the data of the solver.
   * @param[in] a_lmin           Coarsest level that changed.
   * @param[in] a_oldFinestLevel Finest level before the regrid.
   * @param[in] a_newFinestLevel Finest level after the regrid.
   */
  virtual void
  regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) = 0;

#ifdef CH_USE_HDF5
  /**
   * @brief Declare the data that the solver writes to a level of a checkpoint file.
   * @param[in,out] a_checkpoint Data of the level.
   * @param[in]     a_level      Grid level.
   */
  virtual void
  writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const = 0;

  /**
   * @brief Declare the data that the solver reads from a level of a checkpoint file.
   * @param[in,out] a_checkpoint Data of the level.
   * @param[in]     a_level      Grid level.
   */
  virtual void
  readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) = 0;
#endif

  /**
   * @brief The variables the solver publishes.
   * @return The variables.
   */
  virtual VariableTable
  variables() const = 0;

protected:
  /**
   * @brief Class name, which is also the prefix of the options in an input file.
   */
  std::string m_className;

  /**
   * @brief Path of the block of the solver in the case, e.g. stepper.cdr.
   */
  std::string m_casePath;

  /**
   * @brief The options the solver reads its block with.
   */
  const Options* m_optionsTable = nullptr;

  /**
   * @brief The block of the solver, as last read.
   */
  Case::Json m_caseBlock;

  /**
   * @brief Read the block of the solver into m_caseBlock. Options that cannot change while running keep their previous
   * values, and their changes are reported.
   */
  void
  readCaseBlock();

  /**
   * @brief Get an option from the block of the solver.
   * @param[in] a_key Key of the option.
   * @return The value.
   */
  template <class T>
  T
  option(const std::string& a_key) const;
};

template <class T>
T
Solver::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
