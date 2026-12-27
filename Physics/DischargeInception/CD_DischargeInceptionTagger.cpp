/*
 * SPDX-FileCopyrightText: 2022-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DischargeInceptionTagger.cpp
 * @brief  Implementation of CD_DischargeInceptionTagger.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_DischargeInceptionTagger.H>
#include <CD_DataOps.H>
#include <CD_ParallelOps.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::DischargeInception;

DischargeInceptionTagger::DischargeInceptionTagger(
  const RefCountedPtr<AmrMesh>&                              a_amrMesh,
  const EBAMRCellData* const                                 a_electricField,
  const std::function<Real(const Real E, const RealVect x)>& a_alphaEff,
  const phase::which_phase                                   a_phase)
  : m_amr(a_amrMesh), m_electricField(a_electricField), m_alphaEff(a_alphaEff), m_phase(a_phase), m_plot(true)
{
  CH_TIME("DischargeInceptionTagger::DischargeInceptionTagger()");

  m_verbosity = -1;
  m_buffer    = 0;
  m_name      = "DischargeInceptionTagger";
}

DischargeInceptionTagger::~DischargeInceptionTagger()
{
  CH_TIME("DischargeInceptionTagger::~DischargeInceptionTagger()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::~DischargeInceptionTagger" << endl;
  }
}

const Options&
DischargeInceptionTagger::options()
{
  static const Options
    table = CellTagger::baseOptions("DischargeInceptionTagger",
                                    "Refines where the ionization coefficient resolves poorly")
              .add<Real>(
                "refine_alpha",
                "Refine where alpha dx, the effective ionization coefficient at max_voltage times the largest grid "
                "spacing, exceeds this value")
              .defaultValue(1.0)
              .minimum(0.0)
              .runtime()
              .add<Real>("max_voltage", "Voltage at which the ionization coefficient used for tagging is computed")
              .unit("V")
              .add<bool>("plot", "Write the tagging field alpha dx to plot files")
              .defaultValue(false);

  return table;
}

void
DischargeInceptionTagger::parseOptions()
{
  CH_TIME("DischargeInceptionTagger::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::parseOptions()" << endl;
  }

  this->readCaseBlock(DischargeInceptionTagger::options(), "DischargeInceptionTagger");
  this->parseVerbosity();
  this->parseBuffer();
  this->parseTagBoxes();
  this->parseRefinementBoxes();

  m_refAlpha   = this->option<Real>("refine_alpha");
  m_maxVoltage = this->option<Real>("max_voltage");
  m_plot       = this->option<bool>("plot");
}

void
DischargeInceptionTagger::parseRuntimeOptions()
{
  CH_TIME("DischargeInceptionTagger::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock(DischargeInceptionTagger::options(), "DischargeInceptionTagger");
  this->parseVerbosity();
  this->parseBuffer();

  m_refAlpha = this->option<Real>("refine_alpha");
}

void
DischargeInceptionTagger::regrid()
{
  CH_TIME("DischargeInceptionTagger::regrid()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::regrid()" << endl;
  }

  CH_assert(m_electricField != nullptr);

  m_realm = m_electricField->getRealm();

  m_amr->allocate(m_tracerField, m_realm, m_phase, 1);

  DataOps::setValue(m_tracerField, 0.0);
}

bool
DischargeInceptionTagger::tagCells(EBAMRTags& a_tags)
{
  CH_TIME("DischargeInceptionTagger::tagCells()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::tagCells()" << endl;
  }

  this->computeTracerField();

  int foundTags = 0;

  const int finestLevel    = m_amr->getFinestLevel();
  const int maxLevel       = m_amr->getMaxDomainDepth();
  const int finestTagLevel = (finestLevel == maxLevel) ? maxLevel - 1 : finestLevel;

  const RealVect probLo = m_amr->getProbLo();

  for (int lvl = 0; lvl <= finestTagLevel; lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const RealVect           dx    = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(max : foundTags)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const EBISBox& ebisbox = ebisl[din];

      DenseIntVectSet& tags = (*a_tags[lvl])[din];

      const EBCellFAB& tracerField    = (*m_tracerField[lvl])[din];
      const FArrayBox& tracerFieldReg = tracerField.getFArrayBox();

      // The criterion applies inside the tag boxes; the refinement boxes refine everywhere.
      auto regularKernel = [&](const IntVect& iv) -> void {
        const RealVect physPos = probLo + (iv + 0.5 * RealVect::Unit) * dx;

        if (ebisbox.isRegular(iv) && tracerFieldReg(iv, 0) >= m_refAlpha && this->insideTagBox(physPos)) {
          foundTags = 1;

          tags |= iv;
        }

        if (this->getManualRefinementLevel(physPos) > lvl) {
          foundTags = 1;

          tags |= iv;
        }
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const RealVect physPos = probLo + (vof.gridIndex() + 0.5 * RealVect::Unit) * dx;

        if (tracerField(vof, 0) >= m_refAlpha && this->insideTagBox(physPos)) {
          foundTags = 1;

          tags |= vof.gridIndex();
        }
      };

      // Run the kernels.
      Box          cellBox = dbl[din];
      VoFIterator& vofit   = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Execute the kernels. Not vectorizable: data-dependent DenseIntVectSet insertion (tags |= iv) +
      // out-of-line getManualRefinementLevel call + control flow. One-time tagging (per regrid).
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  return (ParallelOps::max(foundTags) > 0) ? true : false;
}

VariableTable
DischargeInceptionTagger::variables() const
{
  CH_TIME("DischargeInceptionTagger::variables()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::variables()" << endl;
  }

  VariableTable table;

  // The criterion is computed on every level for each level that is plotted.
  table.add(
    "alpha_criterion",
    "1",
    VariableTable::Kind::Cell,
    Location::Cell::Center,
    {},
    m_plot,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->computeTracerField();

      m_amr->copyData(a_output,
                      *m_tracerField[a_level],
                      a_level,
                      a_outputRealm,
                      m_tracerField.getRealm(),
                      Interval(a_comp, a_comp),
                      Interval(0, 0));

      a_comp++;
    });

  return table;
}

void
DischargeInceptionTagger::computeTracerField() const noexcept
{
  CH_TIME("DischargeInceptionTagger::computeTracerField()");
  if (m_verbosity > 5) {
    pout() << "DischargeInceptionTagger::computeTracerField()" << endl;
  }

  CH_assert(m_electricField != nullptr);

  const RealVect probLo = m_amr->getProbLo();

  // Compute alphaEff * dx on all grid levels.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const EBCellFAB& electricField    = (*(*m_electricField)[lvl])[din];
      const FArrayBox& electricFieldReg = electricField.getFArrayBox();

      EBCellFAB& tracerField    = (*m_tracerField[lvl])[din];
      FArrayBox& tracerFieldReg = tracerField.getFArrayBox();

      const EBISBox& ebisbox = electricField.getEBISBox();

      auto regularKernel = [&](const IntVect& iv) -> void {
        const RealVect x  = probLo + dx * (0.5 * RealVect::Unit + RealVect(iv));
        const RealVect EE = RealVect(D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));
        const Real     E  = EE.vectorLength();

        tracerFieldReg(iv, 0) = m_alphaEff(m_maxVoltage * E, x) * dx[dx.maxDir(false)];
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const RealVect x  = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, dx);
        const RealVect EE = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));
        const Real     E  = EE.vectorLength();

        tracerField(vof, 0) = m_alphaEff(m_maxVoltage * E, x) * dx[dx.maxDir(false)];
      };

      Box          cellBox = dbl[din];
      VoFIterator& vofit   = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Not vectorizable: m_alphaEff (effective Townsend coefficient) is a std::function call per cell.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  m_amr->conservativeAverage(m_tracerField, m_realm, m_phase);
}

#include <CD_NamespaceFooter.H>
