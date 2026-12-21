/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CellTagger.cpp
 * @brief  Implementation of CD_CellTagger.H
 * @author Robert Marskar
 */

// Std includes
#include <string>

// Our includes
#include <CD_CellTagger.H>
#include <CD_RefinementBoxTagger.H>
#include <CD_ExpressionTagger.H>
#include <CD_Realm.H>
#include <CD_NamespaceHeader.H>

Registry<CellTagger, BuildContext&>&
CellTagger::registry()
{
  // The library's taggers are added when the registry is first used.
  static Registry<CellTagger, BuildContext&> registry = []() -> Registry<CellTagger, BuildContext&> {
    Registry<CellTagger, BuildContext&> taggers("tagger");

    taggers.add("RefinementBoxTagger", &RefinementBoxTagger::options(), [](BuildContext& a_context) -> CellTagger* {
      return new RefinementBoxTagger(a_context.amr(), Realm::Primal);
    });

    taggers.add("ExpressionTagger", &ExpressionTagger::options(), [](BuildContext& a_context) -> CellTagger* {
      return new ExpressionTagger(a_context.amr(), a_context.stepper());
    });

    return taggers;
  }();

  return registry;
}

CellTagger::CellTagger() : m_name("CellTagger"), m_verbosity(-1), m_buffer(0)
{
  CH_TIME("CellTagger::CellTagger()");

  // Defaeult settings
}

CellTagger::~CellTagger()
{
  CH_TIME("CellTagger::~CellTagger()");
}

void
CellTagger::preRegrid() noexcept
{
  CH_TIME("CellTagger::preRegrid()");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid()" << endl;
  }
}

void
CellTagger::prePlot() const noexcept
{
  CH_TIME("CellTagger::prePlot()");
  if (m_verbosity > 5) {
    pout() << m_name + "::prePlot()" << endl;
  }
}

VariableTable
CellTagger::variables() const
{
  CH_TIME("CellTagger::variables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::variables()" << endl;
  }

  return VariableTable();
}

int
CellTagger::getNumberOfPlotVariables() const
{
  CH_TIME("CellTagger::getNumberOfPlotVariables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getNumberOfPlotVariables()" << endl;
  }

  return this->variables().numberOfPlotComponents();
}

Vector<std::string>
CellTagger::getPlotVariableNames() const
{
  CH_TIME("CellTagger::getPlotVariableNames)");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPlotVariableNames" << endl;
  }

  return this->variables().plotNames();
}

void
CellTagger::writePlotData(LevelData<EBCellFAB>& a_output,
                          int&                  a_icomp,
                          const std::string&    a_outputRealm,
                          const int             a_level) const
{
  CH_TIME("CellTagger::writePlotData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotData" << endl;
  }

  this->variables().writePlotData(a_output, a_icomp, a_outputRealm, a_level);
}

int
CellTagger::getBuffer() const
{
  CH_TIME("CellTagger::getBuffer()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getBuffer()" << endl;
  }

  return (m_buffer);
}

void
CellTagger::parseRuntimeOptions()
{
  CH_TIME("CellTagger::parseRunTimeOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions()" << endl;
  }
}

const Options&
CellTagger::tagBoxOptions()
{
  static const Options table = Options("tag_box", "A box outside which the tagger tags no cells")
                                 .add<RealVect>("lo", "Lower corner of the box. The third component is ignored in 2D")
                                 .unit("m")
                                 .add<RealVect>("hi", "Upper corner of the box. The third component is ignored in 2D")
                                 .unit("m");

  return table;
}

const Options&
CellTagger::refBoxOptions()
{
  static const Options table = Options("ref_box", "A box that is refined to at least a given level")
                                 .add<RealVect>("lo", "Lower corner of the box. The third component is ignored in 2D")
                                 .unit("m")
                                 .add<RealVect>("hi", "Upper corner of the box. The third component is ignored in 2D")
                                 .unit("m")
                                 .add<int>("level", "Level that the box is refined to")
                                 .minimum(0);

  return table;
}

Options
CellTagger::baseOptions(const std::string& a_name, const std::string& a_description)
{
  return Options(a_name, a_description)
    .add<int>("verbosity", "Amount of diagnostic output from the cell tagger; above 5 every function call is traced")
    .defaultValue(-1)
    .runtime()
    .add<int>("buffer",
              "Number of cells by which the tagged region is grown on each level before the finer grids are built. "
              "Larger values keep features inside the refined region for longer between regrids")
    .defaultValue(0)
    .minimum(0)
    .runtime()
    .list("tag_boxes",
          CellTagger::tagBoxOptions(),
          "Regions, given by their lower and upper corners, outside which the tagger's own criteria tag no cells. "
          "Without boxes it may tag anywhere. The refinement boxes are not restricted by them")
    .list("ref_boxes",
          CellTagger::refBoxOptions(),
          "Regions, given by their lower and upper corners, that are always refined to at least the given level, "
          "whatever the tagger's own criteria say");
}

void
CellTagger::readCaseBlock(const Options& a_options, const std::string& a_type)
{
  CH_TIME("CellTagger::readCaseBlock()");

  m_optionsTable = &a_options;
  m_caseBlock    = Case::active().block("stepper.tagger", a_options, a_type);
}

void
CellTagger::parseTagBoxes()
{
  CH_TIME("CellTagger::parseTagBoxes()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseTagBoxes()" << endl;
  }

  // The boxes restrict where tagCells(...) may tag. Without boxes, it tags everywhere.
  const Case::Json boxes = this->option<Case::Json>("tag_boxes");

  m_tagBoxes.resize(0);

  for (const auto& box : boxes) {
    const RealVect lo = CellTagger::tagBoxOptions().value<RealVect>(box, "lo");
    const RealVect hi = CellTagger::tagBoxOptions().value<RealVect>(box, "hi");

    m_tagBoxes.push_back(RealBox(lo, hi));
  }
}

void
CellTagger::parseRefinementBoxes()
{
  CH_TIME("CellTagger::parseRefinementBoxes()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRefinementBoxes()" << endl;
  }

  // Each box is refined to its level. A box of level 0 refines nothing.
  const Case::Json boxes = this->option<Case::Json>("ref_boxes");

  m_refBoxes.resize(0);

  for (const auto& box : boxes) {
    const Options& table = CellTagger::refBoxOptions();

    const RealVect lo    = table.value<RealVect>(box, "lo");
    const RealVect hi    = table.value<RealVect>(box, "hi");
    const int      level = table.value<int>(box, "level");

    if (level > 0) {
      m_refBoxes.emplace_back(RealBox(lo, hi), level);
    }
  }
}

void
CellTagger::parseBuffer()
{
  CH_TIME("CellTagger::parseBuffer()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseBuffer()" << endl;
  }

  m_buffer = this->option<int>("buffer");
}

void
CellTagger::parseVerbosity()
{
  CH_TIME("CellTagger::parseVerbosity()");

  m_verbosity = this->option<int>("verbosity");

  if (m_verbosity > 5) {
    pout() << m_name + "::parseVerbosity()" << endl;
  }
}

bool
CellTagger::insideTagBox(const RealVect& a_pos) const
{
  bool doThisRefine = (m_tagBoxes.size() > 0) ? false : true; // If we don't have any boxes, everything goes.

  for (int ibox = 0; ibox < m_tagBoxes.size(); ibox++) {
    const RealVect lo = m_tagBoxes[ibox].getLo();
    const RealVect hi = m_tagBoxes[ibox].getHi();

    // In this case a_pos is inside the tag box and we permit cell tagging.
    if (a_pos >= lo && a_pos <= hi) {
      doThisRefine = true;
    }
  }

  return doThisRefine;
}

int
CellTagger::getManualRefinementLevel(const RealVect& a_pos) const
{
  int refToThisLevel = -1;

  for (const auto& m_refBoxe : m_refBoxes) {
    const RealBox& refBox = m_refBoxe.first;
    const int&     refLvl = m_refBoxe.second;

    const RealVect lo = refBox.getLo();
    const RealVect hi = refBox.getHi();

    if (a_pos >= lo && a_pos <= hi) {
      refToThisLevel = std::max(refToThisLevel, refLvl);
    }
  }

  return refToThisLevel;
}

#include <CD_NamespaceFooter.H>
