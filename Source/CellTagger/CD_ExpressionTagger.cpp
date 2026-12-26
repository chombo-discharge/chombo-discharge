/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ExpressionTagger.cpp
 * @brief  Implementation of CD_ExpressionTagger.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_ExpressionTagger.H>
#include <CD_BuildContext.H>
#include <CD_ParallelOps.H>
#include <CD_Realm.H>
#include <CD_NamespaceHeader.H>

ExpressionTagger::ExpressionTagger(const RefCountedPtr<AmrMesh>&     a_amr,
                                   const RefCountedPtr<TimeStepper>& a_stepper) noexcept
  : m_amr(a_amr), m_stepper(a_stepper), m_checked(false)
{
  CH_TIME("ExpressionTagger::ExpressionTagger");

  m_name = "ExpressionTagger";
}

ExpressionTagger::~ExpressionTagger() noexcept
{
  CH_TIME("ExpressionTagger::~ExpressionTagger");
}

const Options&
ExpressionTagger::conditionOptions()
{
  static const Options table = Options("condition", "A condition on an expression")
                                 .add<std::string>("value", "Scalar expression")
                                 .add<Real>("above", "The condition holds where the value is above this")
                                 .optional()
                                 .add<Real>("below", "The condition holds where the value is below this")
                                 .optional()
                                 .add<std::string>("name",
                                                   "Name of the condition, used in messages. Names must be unique; "
                                                   "without one, the condition is known by its path in the case")
                                 .optional()
                                 .add<int>("min_level", "Coarsest level the condition is checked on")
                                 .defaultValue(0)
                                 .minimum(0)
                                 .add<int>("max_level",
                                           "Finest level the condition is checked on. -1 means every level")
                                 .defaultValue(-1);

  return table;
}

const Options&
ExpressionTagger::options()
{
  static const Options
    table = CellTagger::baseOptions("ExpressionTagger", "Refines and coarsens cells by conditions on expressions")
              .list("refine",
                    ExpressionTagger::conditionOptions(),
                    "A cell is refined if any of these conditions holds")
              .list("coarsen",
                    ExpressionTagger::conditionOptions(),
                    "A cell is coarsened if every one of these conditions holds and no refine condition does");

  return table;
}

void
ExpressionTagger::parseOptions()
{
  CH_TIME("ExpressionTagger::parseOptions");

  this->readCaseBlock(ExpressionTagger::options(), "ExpressionTagger");
  this->parseVerbosity();
  this->parseBuffer();
  this->parseTagBoxes();
  this->parseRefinementBoxes();

  // The conditions may use the derived variables of the case, which the tagger evaluates itself at every regrid.
  const Case::Json derived = Case::active().has("derived") ? Case::active().value("derived") : Case::Json::object();

  m_expressions = RefCountedPtr<DerivedVariables>(
    new DerivedVariables(derived, BuildContext::makeOperators(Case::active().json())));

  m_refine.clear();
  m_names.clear();
  m_above.clear();
  m_threshold.clear();
  m_minLevel.clear();
  m_maxLevel.clear();

  this->parseConditions("refine", true);
  this->parseConditions("coarsen", false);

  m_checked = false;
}

void
ExpressionTagger::parseRuntimeOptions()
{
  CH_TIME("ExpressionTagger::parseRuntimeOptions");

  this->readCaseBlock(ExpressionTagger::options(), "ExpressionTagger");
  this->parseVerbosity();
  this->parseBuffer();
}

void
ExpressionTagger::parseConditions(const std::string& a_key, const bool a_refine)
{
  CH_TIME("ExpressionTagger::parseConditions");

  const Options&   table      = ExpressionTagger::conditionOptions();
  const Case::Json conditions = this->option<Case::Json>(a_key);

  int index = 0;

  for (const auto& condition : conditions) {
    const std::string path = "stepper.tagger." + a_key + "[" + std::to_string(index) + "]";

    if (condition.contains("above") == condition.contains("below")) {
      MayDay::Error(("ExpressionTagger - " + path + " must give one of above and below").c_str());
    }

    const bool above = condition.contains("above");

    // The condition is known by its name if it has one, and by its path otherwise.
    const std::string name = condition.contains("name") ? table.value<std::string>(condition, "name") : path;

    if (std::find(m_names.begin(), m_names.end(), name) != m_names.end()) {
      MayDay::Error(("ExpressionTagger - two conditions are named '" + name + "'").c_str());
    }

    m_refine.emplace_back(a_refine);
    m_names.emplace_back(name);
    m_above.emplace_back(above);
    m_threshold.emplace_back(table.value<Real>(condition, above ? "above" : "below"));
    m_minLevel.emplace_back(table.value<int>(condition, "min_level"));
    m_maxLevel.emplace_back(table.value<int>(condition, "max_level"));

    m_expressions->addHidden(m_names.back(), table.value<std::string>(condition, "value"));

    index++;
  }
}

void
ExpressionTagger::regrid()
{
  CH_TIME("ExpressionTagger::regrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid()" << endl;
  }
}

bool
ExpressionTagger::tagCells(EBAMRTags& a_tags)
{
  CH_TIME("ExpressionTagger::tagCells");
  if (m_verbosity > 5) {
    pout() << m_name + "::tagCells(EBAMRTags)" << endl;
  }

  CH_assert(!m_amr.isNull());

  const int numConditions = static_cast<int>(m_names.size());

  VariableTable variables;

  variables.append(m_stepper->variables(), "stepper");

  if (!m_checked) {
    m_expressions->check(variables);

    for (int i = 0; i < numConditions; i++) {
      if (!(m_expressions->isScalar(m_names[i]))) {
        MayDay::Error(("ExpressionTagger - the value of " + m_names[i] + " is not a scalar").c_str());
      }
    }

    m_checked = true;
  }

  if (numConditions > 0) {
    m_stepper->prePlot();
    m_expressions->evaluate(variables, m_amr, Realm::Primal, m_stepper->getTime());
  }

  std::vector<const EBAMRCellData*> values;

  for (int i = 0; i < numConditions; i++) {
    values.emplace_back(m_expressions->data(m_names[i]));
  }

  const RealVect probLo = m_amr->getProbLo();

  int changed = 0;

  // Tags on a level ask for the next finer level, so there are none on the finest allowed level.
  const int numTagLevels = std::min(std::min(static_cast<int>(a_tags.size()), m_amr->getMaxDomainDepth()),
                                    m_amr->getFinestLevel() + 1);

  for (int lvl = 0; lvl < numTagLevels; lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(Realm::Primal)[lvl];
    const EBISLayout&        ebisl = m_amr->getEBISLayout(Realm::Primal, phase::gas)[lvl];
    const RealVect           dx    = m_amr->getDx()[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const int                nbox  = dit.size();

    // The conditions that are checked on this level.
    std::vector<int> active;

    bool hasCoarsen = false;

    for (int i = 0; i < numConditions; i++) {
      if (lvl >= m_minLevel[i] && (m_maxLevel[i] < 0 || lvl <= m_maxLevel[i])) {
        active.emplace_back(i);

        hasCoarsen = hasCoarsen || !(m_refine[i]);
      }
    }

#pragma omp parallel for schedule(runtime) reduction(max : changed)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const Box        box     = dbl[din];
      const EBISBox&   ebisbox = ebisl[din];

      DenseIntVectSet refineCells(box, false);
      DenseIntVectSet coarsenCells(box, false);

      for (BoxIterator bit(box); bit.ok(); ++bit) {
        const IntVect  iv  = bit();
        const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

        bool refine  = this->getManualRefinementLevel(pos) > lvl;
        bool coarsen = hasCoarsen;

        if (!(ebisbox.isCovered(iv)) && this->insideTagBox(pos)) {
          for (const int i : active) {
            const Real value = (*(*values[i])[lvl])[din].getFArrayBox()(iv, 0);
            const bool holds = m_above[i] ? (value > m_threshold[i]) : (value < m_threshold[i]);

            if (m_refine[i]) {
              refine = refine || holds;
            }
            else {
              coarsen = coarsen && holds;
            }
          }
        }
        else {
          coarsen = false;
        }

        if (refine) {
          refineCells |= iv;
        }
        else if (coarsen) {
          coarsenCells |= iv;
        }
      }

      DenseIntVectSet& tags = (*a_tags[lvl])[din];

      DenseIntVectSet before = tags;

      tags -= coarsenCells;
      tags |= refineCells;

      DenseIntVectSet added   = tags;
      DenseIntVectSet removed = before;

      added -= before;
      removed -= tags;

      if (added.numPts() != 0 || removed.numPts() != 0) {
        changed = 1;
      }
    }
  }

  if (numConditions > 0) {
    m_expressions->clear();
    m_stepper->postPlot();
  }

  return ParallelOps::max(changed) > 0;
}

#include <CD_NamespaceFooter.H>
