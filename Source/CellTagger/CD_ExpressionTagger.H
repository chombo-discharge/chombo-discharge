/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ExpressionTagger.H
 * @brief  Declaration of a cell tagger that refines and coarsens by conditions on expressions.
 * @author Robert Marskar
 */

#ifndef CD_EXPRESSIONTAGGER_H
#define CD_EXPRESSIONTAGGER_H

// Std includes
#include <string>
#include <vector>

// Chombo includes
#include <RefCountedPtr.H>

// Our includes
#include <CD_CellTagger.H>
#include <CD_AmrMesh.H>
#include <CD_TimeStepper.H>
#include <CD_DerivedVariables.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Cell tagger that refines and coarsens cells by conditions on expressions of the variables of the time stepper.
 * @details The block holds two lists of conditions, refine and coarsen. A condition is an expression, value, with a
 * threshold, above or below, and the levels it is checked on. A cell is refined if any refine condition holds, and
 * coarsened if every coarsen condition holds and no refine condition does. Expressions use the variables the time
 * stepper publishes, under stepper, the derived variables of the case, and the mesh variables, operators, functions,
 * constants and parameters of derived variables, see DerivedVariables. The tag boxes restrict the conditions; the
 * refinement boxes refine as for every tagger. The conditions are evaluated on the primal realm, with the values the
 * variables plot, so the time stepper's prePlot() and postPlot() run around each evaluation.
 */
class ExpressionTagger : public CellTagger
{
public:
  /**
   * @brief Disallowed constructor.
   */
  ExpressionTagger() = delete;

  /**
   * @brief Constructor.
   * @param[in] a_amr     The AMR mesh.
   * @param[in] a_stepper The time stepper whose variables the conditions use.
   */
  ExpressionTagger(const RefCountedPtr<AmrMesh>& a_amr, const RefCountedPtr<TimeStepper>& a_stepper) noexcept;

  /**
   * @brief Destructor.
   */
  virtual ~ExpressionTagger() noexcept;

  /**
   * @brief The options of the tagger.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief The options of a condition.
   * @return The options.
   */
  static const Options&
  conditionOptions();

  /**
   * @brief Read the block of the tagger.
   * @details Stops the run if a condition gives both or neither of above and below.
   */
  void
  parseOptions() override;

  /**
   * @brief Read the options that may be changed while running: the verbosity and the buffer.
   */
  void
  parseRuntimeOptions() override;

  /**
   * @brief Regrid. The tagger keeps no mesh data between calls.
   */
  void
  regrid() override;

  /**
   * @brief Tag cells by the conditions and the refinement boxes.
   * @param[in,out] a_tags Tags on the levels.
   * @return True if the tags changed.
   */
  bool
  tagCells(EBAMRTags& a_tags) override;

protected:
  /**
   * @brief The AMR mesh.
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief The time stepper.
   */
  RefCountedPtr<TimeStepper> m_stepper;

  /**
   * @brief The expressions of the conditions, named by their paths in the case.
   */
  RefCountedPtr<DerivedVariables> m_expressions;

  /**
   * @brief Whether each condition is a refine condition rather than a coarsen condition.
   */
  std::vector<bool> m_refine;

  /**
   * @brief Name of each condition, or its path in the case if it has none. It names its expression in m_expressions.
   */
  std::vector<std::string> m_names;

  /**
   * @brief Whether each condition holds above its threshold rather than below it.
   */
  std::vector<bool> m_above;

  /**
   * @brief Threshold of each condition.
   */
  std::vector<Real> m_threshold;

  /**
   * @brief Coarsest level each condition is checked on.
   */
  std::vector<int> m_minLevel;

  /**
   * @brief Finest level each condition is checked on, or -1 for no limit.
   */
  std::vector<int> m_maxLevel;

  /**
   * @brief Whether the expressions are checked against the variables of the time stepper.
   */
  bool m_checked;

  /**
   * @brief Read one list of conditions.
   * @param[in] a_key    Key of the list, refine or coarsen.
   * @param[in] a_refine Whether the conditions are refine conditions.
   */
  void
  parseConditions(const std::string& a_key, const bool a_refine);
};

#include <CD_NamespaceFooter.H>

#endif
