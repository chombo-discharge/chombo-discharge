/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AmrMesh.cpp
 * @brief  Implementation of CD_AmrMesh.H
 * @author Robert Marskar
 */

// Std includes
#include <limits>
#include <memory>
#include <sstream>

// Chombo includes
#include <BRMeshRefine.H>
#include <BaseIFFactory.H>
#include <BaseIVFactory.H>
#include <EBCellFactory.H>
#include <EBFluxFactory.H>

// Our includes
#include <CD_AmrMesh.H>
#include <CD_MultifluidAlias.H>
#include <CD_LoadBalancing.H>
#include <CD_Case.H>
#include <CD_Timer.H>
#include <CD_Loads.H>
#include <CD_DomainFluxIFFABFactory.H>
#include <CD_TiledMeshRefine.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

AmrMesh::AmrMesh() : m_finestLevel(0), m_oldFinestLevel(-1), m_hasGrids(false)
{

  // Default things
  this->parseOptions();

  // Some things might require a vector which is just a tiny bit longer.
  m_refinementRatios.resize(std::max(m_maxEbDepth, m_maxSimulationDepth));
  m_refinementRatios.push_back(2);
}

AmrMesh::~AmrMesh() = default;

EBAMRCellData
AmrMesh::slice(EBAMRCellData& a_original, const Interval a_variables) const noexcept
{
  CH_TIME("AmrMesh::alias(phase::which_phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(phase::which_phase, MFAMRCellData)" << endl;
  }

  CH_assert(a_original.size() > 0);
  EBAMRCellData ret;
  this->allocatePointer(ret, a_original.getRealm(), a_original.size() - 1);

  for (int i = 0; i < a_original.size(); i++) {
    CH_assert(a_variables.end() < a_original[i]->nComp());

    aliasLevelData<EBCellFAB>(*ret[i], &(*a_original[i]), a_variables);
  }

  return ret;
}

EBAMRCellData
AmrMesh::slice(const EBAMRCellData& a_original, const Interval a_variables) const noexcept
{
  CH_TIME("AmrMesh::alias(phase::which_phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(phase::which_phase, MFAMRCellData)" << endl;
  }

  CH_assert(a_original.size() > 0);
  EBAMRCellData ret;
  this->allocatePointer(ret, a_original.getRealm(), a_original.size() - 1);

  for (int i = 0; i < a_original.size(); i++) {
    CH_assert(a_variables.end() < a_original[i]->nComp());

    aliasLevelData<EBCellFAB>(*ret[i], &(*a_original[i]), a_variables);
  }

  return ret;
}

EBAMRCellData
AmrMesh::alias(const phase::which_phase a_phase, const MFAMRCellData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(phase::which_phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(phase::which_phase, MFAMRCellData)" << endl;
  }

  EBAMRCellData ret;

  const int finestLevel = a_mfdata.size() - 1;

  this->allocatePointer(ret, a_mfdata.getRealm(), finestLevel);

  this->alias(ret, a_phase, a_mfdata, finestLevel);

  ret.setRealm(a_mfdata.getRealm());

  return ret;
}

EBAMRFluxData
AmrMesh::alias(const phase::which_phase a_phase, const MFAMRFluxData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(phase::which_phase, MFAMRFluxData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(phase::which_phase, MFAMRFluxData)" << endl;
  }

  EBAMRFluxData ret;

  const int finestLevel = a_mfdata.size() - 1;

  this->allocatePointer(ret, a_mfdata.getRealm(), finestLevel);

  this->alias(ret, a_phase, a_mfdata, finestLevel);

  ret.setRealm(a_mfdata.getRealm());

  return ret;
}

EBAMRIVData
AmrMesh::alias(const phase::which_phase a_phase, const MFAMRIVData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(phase, mfamrivdata)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(phase, mfamrivdata)" << endl;
  }

  EBAMRIVData ret;

  this->allocatePointer(ret, a_mfdata.getRealm());

  this->alias(ret, a_phase, a_mfdata);

  ret.setRealm(a_mfdata.getRealm());

  return ret;
}

void
AmrMesh::alias(EBAMRCellData&           a_data,
               const phase::which_phase a_phase,
               const MFAMRCellData&     a_mfdata,
               const int                a_finestLevel) const
{
  CH_TIME("AmrMesh::alias(EBAMRCellData, phase::which_phase, MFAMRCellData, int))");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(EBAMRCellData, phase::which_phase, MFAMRCellData, int)" << endl;
  }

  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    MultifluidAlias::aliasMF(*a_data[lvl], a_phase, *a_mfdata[lvl]);
  }
}

void
AmrMesh::alias(EBAMRFluxData&           a_data,
               const phase::which_phase a_phase,
               const MFAMRFluxData&     a_mfdata,
               const int                a_finestLevel) const
{
  CH_TIME("AmrMesh::alias(EBAMRFluxData, phase::which_phase, EBAMRFluxData, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(hardcap)" << endl;
  }

  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    MultifluidAlias::aliasMF(*a_data[lvl], a_phase, *a_mfdata[lvl]);
  }
}

void
AmrMesh::alias(EBAMRCellData& a_data, const phase::which_phase a_phase, const MFAMRCellData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(EBAMRCellData, phase::which_phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(EBAMRCellData, phase::which_phase, MFAMRCellData)" << endl;
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    MultifluidAlias::aliasMF(*a_data[lvl], a_phase, *a_mfdata[lvl]);
  }
}

void
AmrMesh::alias(EBAMRFluxData& a_data, const phase::which_phase a_phase, const MFAMRFluxData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(EBAMRFluxData, phase::which_phase, MFAMRFluxData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(EBAMRFluxData, phase::which_phase, MFAMRFluxData)" << endl;
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    MultifluidAlias::aliasMF(*a_data[lvl], a_phase, *a_mfdata[lvl]);
  }
}

void
AmrMesh::alias(EBAMRIVData& a_data, const phase::which_phase a_phase, const MFAMRIVData& a_mfdata) const
{
  CH_TIME("AmrMesh::alias(EBAMRIVData, phase::which_phase, MFAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::alias(EBAMRIVData, phase::which_phase, MFAMRIVData)" << endl;
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    MultifluidAlias::aliasMF(*a_data[lvl], a_phase, *a_mfdata[lvl]);
  }
}

void
AmrMesh::allocate(EBAMRCellData&           a_data,
                  const std::string&       a_realm,
                  const phase::which_phase a_phase,
                  const int                a_nComp,
                  const int                a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRCellData, string, phase::which_phase, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRCellData, string, phase::which_phase, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  // This allocates data on a specific realm and phase with specified number of components and ghost cells. If a_ghost <
  // 0 we use the default number of ghost cells in AmrMesh.

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::allocate(EBAMRCellData, string, phase::which_phase, int, int) - could not find realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl   = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<EBCellFAB>>(
      new LevelData<EBCellFAB>(dbl, a_nComp, ghost * IntVect::Unit, EBCellFactory(ebisl)));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(LevelData<EBCellFAB>&    a_data,
                  const std::string&       a_realm,
                  const phase::which_phase a_phase,
                  const int                a_level,
                  const int                a_nComp,
                  const int                a_ghost) const
{
  CH_TIME("AmrMesh::allocate(LD<EBCellFAB>");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(LD<EBCellFAB>)" << endl;
  }

  CH_assert(a_nComp > 0);
  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_finestLevel);

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::allocate(LD<EBCellFB>) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  const DisjointBoxLayout& dbl   = m_realms[a_realm]->getGrids()[a_level];
  const EBISLayout&        ebisl = m_realms[a_realm]->getEBISLayout(a_phase)[a_level];

  a_data.define(dbl, a_nComp, ghost * IntVect::Unit, EBCellFactory(ebisl));
}

void
AmrMesh::allocate(EBAMRFluxData&           a_data,
                  const std::string&       a_realm,
                  const phase::which_phase a_phase,
                  const int                a_nComp,
                  const int                a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRFluxData, string, phase::which_phase, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRFluxData, string, phase::which_phase, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  // This allocates data on a specific realm and phase with specified number of components and ghost cells. If a_ghost <
  // 0 we use the default number of ghost cells in AmrMesh.

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::allocate(EBAMRFluxData, string, phase::which_phase, int, int) - could not find realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl   = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<EBFluxFAB>>(
      new LevelData<EBFluxFAB>(dbl, a_nComp, ghost * IntVect::Unit, EBFluxFactory(ebisl)));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(EBAMRIVData&             a_data,
                  const std::string&       a_realm,
                  const phase::which_phase a_phase,
                  const int                a_nComp,
                  const int                a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRIVData, string, phase::which_phase, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRIVData, string, phase::which_phase, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  // This allocates data on a specific realm and phase with specified number of components and ghost cells. If a_ghost <
  // 0 we use the default number of ghost cells in AmrMesh.

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::allocate(EBAMRIVData, string, phase::which_phase, int, int) - could not find realm '" + a_realm +
            "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl    = m_realms[a_realm]->getGrids()[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const EBISLayout&        ebisl  = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];
    const ProblemDomain&     domain = m_realms[a_realm]->getDomains()[lvl];

    LayoutData<IntVectSet> irregCells(dbl);

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex din = dit[mybox];
      const Box       box = grow(dbl[din], ghost) & domain;

      irregCells[din] = ebisl[din].getIrregIVS(box);
    }

    a_data[lvl] = RefCountedPtr<LevelData<BaseIVFAB<Real>>>(
      new LevelData<BaseIVFAB<Real>>(dbl, a_nComp, ghost * IntVect::Unit, BaseIVFactory<Real>(ebisl, irregCells)));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(EBAMRIFData&             a_data,
                  const std::string&       a_realm,
                  const phase::which_phase a_phase,
                  const int                a_nComp,
                  const int                a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRIFData, string, phase::which_phase, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRIFData, string, phase::which_phase, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  // This allocates data on a specific realm and phase with specified number of components and ghost cells. If a_ghost <
  // 0 we use the default number of ghost cells in AmrMesh.

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(EBAMRIFData, string, phase::which_phase, int, int) - could not find realm '" +
                      a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl    = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl  = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];
    const ProblemDomain&     domain = m_realms[a_realm]->getDomains()[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<DomainFluxIFFAB>>(
      new LevelData<DomainFluxIFFAB>(dbl, a_nComp, ghost * IntVect::Unit, DomainFluxIFFABFactory(ebisl, domain)));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(EBAMRBool& a_data, const std::string& a_realm, const int a_nComp, const int a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRBool, string, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRBool, string, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(EBAMRBool, string, int, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<BaseFab<bool>>>(
      new LevelData<BaseFab<bool>>(dbl, a_nComp, ghost * IntVect::Unit));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(EBAMRFAB& a_data, const std::string& a_realm, const int a_nComp, const int a_ghost) const
{
  CH_TIME("AmrMesh::allocate(EBAMRFAB, string, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(EBAMRFAB, string, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(EBAMRFAB, string, int, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost = (a_ghost < 0) ? m_numGhostCells : a_ghost;

  a_data.resize(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<FArrayBox>>(new LevelData<FArrayBox>(dbl, a_nComp, ghost * IntVect::Unit));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(MFAMRCellData& a_data, const std::string& a_realm, const int a_nComp, const int a_ghost) const
{
  CH_TIME("AmrMesh::allocate(MFAMRCellData, string, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(MFAMRCellData, string, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(MFAMRCellData, string, int, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost   = (a_ghost < 0) ? m_numGhostCells : a_ghost;
  const int ignored = a_nComp; // Strange but true thing -- number of components come in through the factory.
  const int nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace> ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace> ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, a_nComp);

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFCellFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFCellFAB>>(
      new LevelData<MFCellFAB>(dbl, ignored, ghost * IntVect::Unit, factory));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(MFAMRFluxData& a_data, const std::string& a_realm, const int a_nComp, const int a_ghost) const
{
  CH_TIME("AmrMesh::allocate(MFAMRFluxData, string, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(MFAMRFluxData, string, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(MFAMRFluxData, string, int, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost   = (a_ghost < 0) ? m_numGhostCells : a_ghost;
  const int ignored = a_nComp; // Strange but true thing -- number of components come in through the factory.
  const int nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, a_nComp);

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFFluxFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFFluxFAB>>(
      new LevelData<MFFluxFAB>(dbl, ignored, ghost * IntVect::Unit, factory));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::allocate(MFAMRIVData& a_data, const std::string& a_realm, const int a_nComp, const int a_ghost) const
{
  CH_TIME("AmrMesh::allocate(MFAMRIVData, string, int, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(MFAMRIVData, string, int, int)" << endl;
  }

  CH_assert(a_nComp > 0);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::allocate(MFAMRIVData, string, int, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const int ghost   = (a_ghost < 0) ? m_numGhostCells : a_ghost;
  const int ignored = a_nComp;
  const int nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, a_nComp);

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFBaseIVFABFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFBaseIVFAB>>(
      new LevelData<MFBaseIVFAB>(dbl, ignored, ghost * IntVect::Unit, factory));
  }

  a_data.setRealm(a_realm);
}

void
AmrMesh::reallocate(EBAMRCellData& a_data, const phase::which_phase a_phase, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(EBAMRCellData, phase::which_phase, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(EBAMRCellData, phase::which_phase, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  // clang-format off
  // TLDR: This reallocates data from a_lmin on the same realm as before. Phase needs to be specified because EBAMRCellData does not know about phases.
  //       Data under a_lmin is not touched.
  // clang-format on

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(EBAMRCellData, phase::which_phase, int) - could not find realm '" + a_realm +
                      "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost = a_data[0]->ghostVect();
  const int     nComp = a_data[0]->nComp();

  a_data.resize(1 + m_finestLevel);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl   = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<EBCellFAB>>(
      new LevelData<EBCellFAB>(dbl, nComp, ghost, EBCellFactory(ebisl)));
  }
}

void
AmrMesh::reallocate(EBAMRFluxData& a_data, const phase::which_phase a_phase, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(EBAMRFluxData, phase::which_phase, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(EBAMRFluxData, phase::which_phase, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(EBAMRFluxData, phase::which_phase, int) - could not find realm '" + a_realm +
                      "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost = a_data[0]->ghostVect();
  const int     nComp = a_data[0]->nComp();

  a_data.resize(1 + m_finestLevel);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl   = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<EBFluxFAB>>(
      new LevelData<EBFluxFAB>(dbl, nComp, ghost, EBFluxFactory(ebisl)));
  }
}

void
AmrMesh::reallocate(EBAMRIVData& a_data, const phase::which_phase a_phase, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(EBAMRIVData, phase::which_phase, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(EBAMRIVData, phase::which_phase, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(EBAMRIVData, phase::which_phase, int) - could not find realm '" + a_realm +
                      "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost = a_data[0]->ghostVect();
  const int     nComp = a_data[0]->nComp();

  a_data.resize(1 + m_finestLevel);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl    = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl  = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];
    const ProblemDomain&     domain = m_realms[a_realm]->getDomains()[lvl];
    const DataIterator&      dit    = dbl.dataIterator();

    LayoutData<IntVectSet> irregCells(dbl);

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex din = dit[mybox];
      const Box       box = grow(dbl[din], ghost) & domain;

      irregCells[din] = ebisl[din].getIrregIVS(box);
    }

    a_data[lvl] = RefCountedPtr<LevelData<BaseIVFAB<Real>>>(
      new LevelData<BaseIVFAB<Real>>(dbl, nComp, ghost, BaseIVFactory<Real>(ebisl, irregCells)));
  }
}

void
AmrMesh::reallocate(EBAMRIFData& a_data, const phase::which_phase a_phase, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(EBAMRIFData, phase::which_phase, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(EBAMRIFData, phase::which_phase, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(EBAMRIFData, phase::which_phase, int) - could not find realm '" + a_realm +
                      "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost = a_data[0]->ghostVect();
  const int     nComp = a_data[0]->nComp();

  a_data.resize(1 + m_finestLevel);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl    = m_realms[a_realm]->getGrids()[lvl];
    const EBISLayout&        ebisl  = m_realms[a_realm]->getEBISLayout(a_phase)[lvl];
    const ProblemDomain&     domain = m_realms[a_realm]->getDomains()[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<DomainFluxIFFAB>>(
      new LevelData<DomainFluxIFFAB>(dbl, nComp, ghost, DomainFluxIFFABFactory(ebisl, domain)));
  }
}

void
AmrMesh::reallocate(EBAMRBool& a_data, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(EBAMRBool, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(EBAMRBool, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(EBAMRBool, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost = a_data[0]->ghostVect();
  const int     nComp = a_data[0]->nComp();

  a_data.resize(1 + m_finestLevel);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    a_data[lvl] = RefCountedPtr<LevelData<BaseFab<bool>>>(new LevelData<BaseFab<bool>>(dbl, nComp, ghost));
  }
}

void
AmrMesh::reallocate(MFAMRCellData& a_data, const int a_lmin) const
{
  CH_TIME("AmrMesh::reallocate(MFAMRCellData, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::reallocate(MFAMRCellData, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(MFAMRCellData,int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost   = a_data[0]->ghostVect();
  const int     nComp   = a_data[0]->nComp();
  const int     ignored = nComp;
  const int     nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, nComp);

    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFCellFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFCellFAB>>(new LevelData<MFCellFAB>(dbl, ignored, ghost, factory));
  }
}

void
AmrMesh::reallocate(MFAMRFluxData& a_data, const int a_lmin) const
{
  CH_TIME("AmrMesh::allocate(MFAMRFluxData, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(MFAMRFluxData, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(MFAMRFluxData, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost   = a_data[0]->ghostVect();
  const int     nComp   = a_data[0]->nComp();
  const int     ignored = nComp;
  const int     nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, nComp);

    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFFluxFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFFluxFAB>>(new LevelData<MFFluxFAB>(dbl, ignored, ghost, factory));
  }
}

void
AmrMesh::reallocate(MFAMRIVData& a_data, const int a_lmin) const
{
  CH_TIME("AmrMesh::allocate(MFAMRIVData, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::allocate(MFAMRIVData, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  const std::string a_realm = a_data.getRealm();

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::reallocate(MFAMRIVData, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const IntVect ghost   = a_data[0]->ghostVect();
  const int     nComp   = a_data[0]->nComp();
  const int     ignored = nComp;
  const int     nphases = m_multifluidIndexSpace->numPhases();

  a_data.resize(1 + m_finestLevel);

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    Vector<EBISLayout> ebisl(nphases);
    Vector<int>        comps(nphases, nComp);

    const DisjointBoxLayout& dbl = m_realms[a_realm]->getGrids()[lvl];

    if (!ebisGas.isNull()) {
      ebisl[phase::gas] = m_realms[a_realm]->getEBISLayout(phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      ebisl[phase::solid] = m_realms[a_realm]->getEBISLayout(phase::solid)[lvl];
    }

    MFBaseIVFABFactory factory(ebisl, comps);

    a_data[lvl] = RefCountedPtr<LevelData<MFBaseIVFAB>>(new LevelData<MFBaseIVFAB>(dbl, ignored, ghost, factory));
  }
}

void
AmrMesh::setMultifluidIndexSpace(const RefCountedPtr<MultiFluidIndexSpace>& a_multiFluidIndexSpace)
{
  CH_TIME("AmrMesh::setMultifluidIndexSpace(RefCountedPtr<MultifluidIndexSpace>");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::setMultifluidIndexSpace(RefCountedPtr<MultifluidIndexSpace>)" << endl;
  }

  CH_assert(!a_multiFluidIndexSpace.isNull());

  m_multifluidIndexSpace = a_multiFluidIndexSpace;
}

void
AmrMesh::setBaseImplicitFunction(const phase::which_phase a_phase, const RefCountedPtr<BaseIF>& a_baseIF)
{
  CH_TIME("AmrMesh::setBaseImplicitFunction(phase::which_phase, RefCountedPtr<BaseIF>)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::setBaseImplicitFunction(phase::which_phase, RefCountedPtr<BaseIF>)" << endl;
  }

  m_baseif.emplace(a_phase, a_baseIF);
}

const Options&
AmrMesh::options()
{
  static const Options
    table = Options("mesh", "The AMR mesh")
              .add<RealVect>("lo_corner",
                             "Lower corner of the domain. In RZ the first component is the radius, at least 0; 0 puts "
                             "the axis on the domain's low side")
              .unit("m")
              .add<RealVect>("hi_corner",
                             "Upper corner of the domain. With coarsest_domain it sets the grid spacing, which must be "
                             "the same in every direction unless driver.geometry_generation is 'polyhedral'")
              .unit("m")
              .add<int>("verbosity",
                        "How much AmrMesh writes to pout; 0 or less writes nothing, higher values trace more of its "
                        "work")
              .defaultValue(-1)
              .runtime()
              .add<IntVect>("coarsest_domain",
                            "Number of cells in each direction on the coarsest level. Each must be a multiple of "
                            "min_block_size; powers of two allow the most multigrid coarsening. The third component is "
                            "not used in 2D and RZ")
              .add<int>("max_eb_depth",
                        "Finest level on which the geometry is generated. It bounds the geometric refinement "
                        "(driver.refine_*) and is the default finest simulation level. 0 gives a single level")
              .defaultValue(0)
              .minimum(0)
              .add<int>("max_sim_depth",
                        "Finest level the simulation may refine to; negative means max_eb_depth. Can be lowered while "
                        "running, but not raised beyond its value at the start. Finer than max_eb_depth only with the "
                        "polyhedral geometry generator")
              .defaultValue(-1)
              .atRegrid()
              .add<Real>("fill_ratio",
                         "With grid_algorithm 'br', the smallest fraction of tagged cells in a box; lower values give "
                         "fewer, larger boxes. Not used by the tiled algorithm")
              .defaultValue(1.0)
              .minimum(0.0)
              .maximum(1.0)
              .atRegrid()
              .add<int>("buffer_size",
                        "With grid_algorithm 'br', the number of cells kept between a finer level and the edge of the "
                        "next coarser level. Not used by the tiled algorithm")
              .defaultValue(2)
              .minimum(0)
              .atRegrid()
              .add<std::string>("grid_algorithm",
                                "How grids are made from tags: 'tiled' covers the tags with min_block_size tiles, and "
                                "'br' uses Berger-Rigoutsos clustering, which gives fewer, larger boxes")
              .defaultValue(std::string("tiled"))
              .choices({"br", "tiled"})
              .atRegrid()
              .add<std::string>("box_sorting",
                                "Order of the boxes before they are distributed to ranks: along a Morton or Hilbert "
                                "space-filling curve, which keeps neighbouring boxes on the same rank, lexicographic "
                                "('std'), random ('shuffle') or as generated ('none')")
              .defaultValue(std::string("morton"))
              .choices({"none", "std", "shuffle", "morton", "hilbert"})
              .atRegrid()
              .advanced()
              .add<int>("min_block_size",
                        "Smallest box edge, in cells, and the tile size of the tiled algorithm. Must be a multiple of "
                        "every refinement ratio, larger than num_ghost, and divide coarsest_domain. Smaller values "
                        "refine more tightly around the tags, with more boxes")
              .defaultValue(8)
              .atRegrid()
              .add<int>("max_block_size",
                        "Largest box edge, in cells; a multiple of min_block_size. Equal to min_block_size gives boxes "
                        "of one size")
              .defaultValue(16)
              .atRegrid()
              .add<int>("max_ebis_box",
                        "With the 'chombo' and 'chombo-discharge' geometry generators, the largest box the geometry is "
                        "generated on. Even, and at least 4. Not used by the polyhedral generator")
              .defaultValue(16)
              .advanced()
              .add<int>("eb_min_block_size",
                        "With the polyhedral geometry generator, the tile size of the geometry grids. At least twice "
                        "eb_ghost")
              .defaultValue(8)
              .advanced()
              .add<int>("eb_max_block_size",
                        "With the polyhedral geometry generator, the largest box of the geometry grids; a multiple of "
                        "eb_min_block_size")
              .defaultValue(8)
              .advanced()
              .add<std::vector<int>>("ref_rat",
                                     "Refinement ratio between each level and the next finer one, 2 or 4. A list "
                                     "shorter than the number of levels is extended with its last entry, so [2] "
                                     "refines by 2 everywhere")
              .defaultValue(std::vector<int>{2})
              .minimum(2)
              .maximum(4)
              .add<int>("num_ghost",
                        "Ghost cells around every box of mesh data. Must be smaller than min_block_size, and at least "
                        "mg_interp_radius")
              .defaultValue(2)
              .minimum(1)
              .add<int>("lsf_ghost", "Ghost cells around every box of the level-set (distance) data on the mesh")
              .defaultValue(2)
              .minimum(0)
              .advanced()
              .add<int>("eb_ghost",
                        "Ghost cells around every box of the cut-cell geometry data; at least num_ghost. Larger values "
                        "cost geometry memory")
              .defaultValue(2)
              .minimum(1)
              .add<int>("mg_interp_order",
                        "Polynomial order of the least-squares interpolation that fills ghost cells at refinement "
                        "boundaries for the multigrid solvers")
              .defaultValue(2)
              .minimum(1)
              .atRegrid()
              .advanced()
              .add<int>("mg_interp_radius",
                        "Number of ghost cells at refinement boundaries that the multigrid interpolation fills; at "
                        "most num_ghost")
              .defaultValue(2)
              .minimum(1)
              .atRegrid()
              .advanced()
              .add<int>("mg_interp_weight",
                        "Power of the inverse distance that weights the least-squares fit of the multigrid "
                        "interpolation; 0 is unweighted")
              .defaultValue(2)
              .minimum(0)
              .atRegrid()
              .advanced()
              .add<std::string>("centroid_interp",
                                "How cell-centred data is interpolated to the centroids of cut cells, for plot files: "
                                "'constant', 'linear', 'taylor', 'lsq', 'pwl', or a limited reconstruction 'minmod', "
                                "'monotonized_central' or 'superbee', which create no new extrema")
              .defaultValue(std::string("minmod"))
              .choices({"constant", "linear", "taylor", "lsq", "pwl", "minmod", "monotonized_central", "superbee"})
              .advanced()
              .add<std::string>("eb_interp",
                                "How cell-centred data is interpolated to the centroids of the cut-cell boundaries, "
                                "for boundary fluxes. The same choices as centroid_interp")
              .defaultValue(std::string("minmod"))
              .choices({"constant", "linear", "taylor", "lsq", "pwl", "minmod", "monotonized_central", "superbee"})
              .advanced()
              .add<int>("srd_order",
                        "Reconstruction order of state redistribution: 0 (constant) or 2 (limited linear). Used by "
                        "solvers that redistribute with 'state'")
              .defaultValue(2)
              .minimum(0)
              .maximum(2)
              .advanced()
              .add<Real>("srd_target_volfrac",
                         "State redistribution merges every cut cell whose volume fraction is below this with its "
                         "neighbours until the merged volume reaches it")
              .defaultValue(0.5)
              .minimum(0.0)
              .maximum(1.0)
              .advanced()
              .add<int>("mirror_band_radius",
                        "With mirror deposition of particles, the distance from the cut cells, in cells, within which "
                        "particle clouds are reflected. At most num_ghost")
              .defaultValue(2)
              .minimum(1)
              .advanced()
              .add<Real>("mirror_cond_tol",
                         "With mirror deposition, the smallest normalized eigenvalue of the curvature fit; cut cells "
                         "with a worse-conditioned fit are mirrored as if flat")
              .defaultValue(1.E-3)
              .minimum(0.0)
              .advanced()
              .add<Real>("mirror_crease_tol",
                         "With mirror deposition, the largest residual of the curvature fit, relative to the cell "
                         "size; cut cells above it, such as creases and edges, are mirrored as if flat")
              .defaultValue(1.E-1)
              .minimum(0.0)
              .advanced()
              .add<Real>("mirror_max_jacobian",
                         "With mirror deposition, an image whose Jacobian exceeds this is deposited as if the surface "
                         "were flat")
              .defaultValue(1.E4)
              .minimum(1.0)
              .advanced()
              .add<Real>("mirror_min_denom",
                         "With mirror deposition, an image whose curvature denominator is below this is deposited as "
                         "if the surface were flat")
              .defaultValue(1.E-4)
              .minimum(0.0)
              .advanced()
              .block("realm", Realm::options())
              .block("phase_realm", PhaseRealm::options());

  return table;
}

void
AmrMesh::parseOptions()
{
  CH_TIME("AmrMesh::parseOptions()");

  m_caseBlock = Case::active().block("mesh", AmrMesh::options(), "AmrMesh");

  this->parseVerbosity();

  if (m_verbosity > 5) {
    pout() << "AmrMesh::parseOptions()" << endl;
  }

  this->parseCoarsestLevelNumCells();
  this->parseMaxEbDepth();
  this->parseMaxSimulationDepth();
  this->parseRefinementRatios();
  this->parseMinBlockSize();
  this->parseMaxBlockSize();
  this->parseMaxEbisBoxSize();
  this->parseGridGeneration();
  this->parseBrBufferSize();
  this->parseBrFillRatio();
  this->parseStateRedistribution();
  this->parseMirrorDeposition();
  ;
  this->parseNumGhostCells();
  this->parseEbGhostCells();
  this->parseEbBlockSizes();
  this->parseProbLoHiCorners();
  this->parseCellCentroidInterpolation();
  this->parseEBCentroidInterpolation();
  this->parseMultigridInterpolator();

  this->sanityCheck();
  this->buildDomains();
}

void
AmrMesh::parseRuntimeOptions()
{
  CH_TIME("AmrMesh::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::parseRuntimeOptions()" << endl;
  }

  const Case::Json block = Case::active().block("mesh", AmrMesh::options(), "AmrMesh");

  AmrMesh::options().reportStaticChanges(block, m_caseBlock, "mesh");

  m_caseBlock = block;

  this->parseMaxSimulationDepth();
  this->parseVerbosity();
  this->parseMinBlockSize();
  this->parseMaxBlockSize();
  this->parseGridGeneration();
  this->parseBrBufferSize();
  this->parseBrFillRatio();
  this->parseMultigridInterpolator();
}

void
AmrMesh::parseProbLoHiCorners()
{
  CH_TIME("AmrMesh::parseProbLoHiCorners()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::parseProbLoHiCorners()" << endl;
  }

  m_probLo = AmrMesh::options().value<RealVect>(m_caseBlock, "lo_corner");
  m_probHi = AmrMesh::options().value<RealVect>(m_caseBlock, "hi_corner");

#ifdef CD_RZ
  // The first coordinate is the radius. lo_corner = 0 puts the axis on the low side of the domain.
  if (m_probLo[0] < 0.0) {
    MayDay::Abort("AmrMesh::parseProbLoHiCorners - axisymmetric coordinates (DIM=RZ) require lo_corner >= 0 in r");
  }
#endif
}

void
AmrMesh::buildDomains()
{
  CH_TIME("AmrMesh::buildDomains()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::buildDomains()" << endl;
  }

  // The levels finer than max_eb_depth are simulation levels, which the geometry does not resolve.
  const int maxDepth  = std::max(m_maxEbDepth, m_maxSimulationDepth);
  const int numLevels = 1 + maxDepth;

  m_domains.resize(numLevels);
  m_dx.resize(numLevels);
  m_grids.resize(numLevels);

  for (int dir = 0; dir < SpaceDim; dir++) {
    m_dx[0][dir] = (m_probHi[dir] - m_probLo[dir]) / m_numCells[dir];
  }

  // Spacings that agree up to round-off, e.g. 2.4/24 and 3.2/32, are the same spacing. They are set to the spacing in
  // x, so that such a grid is not taken for one whose spacing differs between directions.
  bool sameSpacing = true;

  for (int dir = 0; dir < SpaceDim; dir++) {
    if (std::abs(m_dx[0][dir] / m_dx[0][(dir + 1) % SpaceDim] - 1.0) > std::numeric_limits<Real>::epsilon()) {
      sameSpacing = false;
    }
  }

  if (sameSpacing) {
    m_dx[0] = m_dx[0][0] * RealVect::Unit;
  }

  m_domains[0] = ProblemDomain(IntVect::Zero, m_numCells - IntVect::Unit);

  for (int lvl = 1; lvl <= maxDepth; lvl++) {
    m_dx[lvl]      = m_dx[lvl - 1] / m_refinementRatios[lvl - 1];
    m_domains[lvl] = m_domains[lvl - 1];

    m_domains[lvl].refine(m_refinementRatios[lvl - 1]);
  }
}

void
AmrMesh::preRegrid()
{
  CH_TIME("AmrMesh::preRegrid");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::preRegrid" << endl;
  }

  m_hasRegridCopiers = false;
  m_oldFinestLevel   = m_finestLevel;

  // Save the old grids and clear the old copiers.
  for (auto& r : m_realms) {
    Vector<DisjointBoxLayout>& oldGrids    = m_oldGrids[r.first];
    Vector<Copier>&            cellCopiers = m_oldToNewCellCopiers[r.first];
    Vector<Copier>&            ebCopiers   = m_oldToNewEBCopiers[r.first];

    cellCopiers.resize(0);
    ebCopiers.resize(0);

    oldGrids.resize(1 + m_oldFinestLevel);
    for (int lvl = 0; lvl <= m_oldFinestLevel; lvl++) {
      oldGrids[lvl] = this->getGrids(r.first)[lvl];
    }
  }

  // Each realm enters pre-regrid mode.
  for (auto& r : m_realms) {
    r.second->preRegrid();
  }
}

void
AmrMesh::postRegrid()
{
  CH_TIME("AmrMesh::postRegrid");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::postRegrid" << endl;
  }

  // Define copiers for making regrids go faster.
  for (const auto& r : m_realms) {
    CH_assert(m_oldGrids.count(r.first) > 0);
    const Vector<DisjointBoxLayout>& oldGrids = m_oldGrids.at(r.first);
    const Vector<DisjointBoxLayout>& newGrids = this->getGrids(r.first);

    const int minOldNewFinest = std::min(m_oldFinestLevel, m_finestLevel);

    Vector<Copier>& oldNewCellCopiers = m_oldToNewCellCopiers[r.first];
    Vector<Copier>& oldNewEBCopiers   = m_oldToNewEBCopiers[r.first];

    oldNewCellCopiers.resize(1 + minOldNewFinest);
    oldNewEBCopiers.resize(1 + minOldNewFinest);

    const IntVect numGhost = m_numGhostCells * IntVect::Unit;

    for (int lvl = 0; lvl <= minOldNewFinest; lvl++) {
      oldNewCellCopiers[lvl].define(oldGrids[lvl], newGrids[lvl], numGhost);
      oldNewEBCopiers[lvl].define(oldGrids[lvl], newGrids[lvl], numGhost);
    }
  }

#if 1 // Original code
  m_hasRegridCopiers = true;
#else
  pout() << "AmrMesh::postRegrid - something is wrong with regrid copiers" << endl;
  m_hasRegridCopiers = false;
#endif
}

void
AmrMesh::regridAmr(const Vector<IntVectSet>& a_tags, const int a_lmin, const int a_hardcap)
{
  CH_TIME("AmrMesh::regridAmr(Vector<IntVectSet>, int, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::regridAmr(Vector<IntVectSet>, int, int)" << endl;
  }

  CH_assert(a_lmin >= 0);

  // TLDR: This is the version that reads boxes. AmrMesh makes the grids from the tags and load balances them
  //       by using the patch volume. Those grids are then sent to the various Realms.

  this->buildGrids(a_tags, a_lmin, a_hardcap); // Build AMR grids -- the realm grids are defined with these grids.
  this->defineRealms();                        // Define Realms with the new grids and redo the Realm stuff

  for (auto& r : m_realms) {
    r.second->regridBase(a_lmin);
  }
}

void
AmrMesh::regridOperators(const int a_lmin)
{
  CH_TIME("AmrMesh::regridOperators(int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::regridOperators(int)" << endl;
  }

  for (auto& r : m_realms) {
    this->regridOperators(r.first, a_lmin);
  }

  this->buildCopiers();
}

void
AmrMesh::regridOperators(const std::string& a_realm, const int a_lmin)
{
  CH_TIME("AmrMesh::regridOperators(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::regridOperators(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::regridOperators(string, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->regridOperators(a_lmin);
}

void
AmrMesh::buildGrids(const Vector<IntVectSet>& a_tags, const int a_lmin, const int a_hardcap)
{
  CH_TIME("AmrMesh::buildGrids");
  if (m_verbosity > 2) {
    pout() << "AmrMesh::buildGrids" << endl;
  }

  // TLDR: a_lmin is the coarsest level that changes and a_hardcap is a hardcap for the maximum grid level that can
  //       be generated. If a_hardcap < 0 the restriction is the finest level with a domain.

  // baseLevel is the coarsest level which does not change. topLevel is the finest level where we have tags. We should
  // never have tags on the finest level with a domain, and we make that restriction here.
  const int maxDepth  = this->getMaxDomainDepth();
  const int baseLevel = std::max(0, a_lmin - 1);
  const int topLevel  = (m_finestLevel == maxDepth) ? m_finestLevel - 1 : static_cast<int>(a_tags.size()) - 1;

  // New and old grid boxes
  Vector<Vector<Box>> newBoxes(1 + topLevel);
  Vector<Vector<Box>> oldBoxes(1 + topLevel);

  // Enforce potential hardcap.
  const int hardcap = (a_hardcap < 0) ? maxDepth : a_hardcap;

  // Inside this loop we make the boxes.
  if (maxDepth > 0 && hardcap > 0) {
    domainSplit(m_domains[0], oldBoxes[0], m_maxBlockSize, m_minBlockSize);

    // If have old grids, we can use the old boxes as input to the grid generators (since they don't necessarily regrid
    // all levels).
    if (!m_hasGrids) {
      for (int lvl = 1; lvl <= topLevel; lvl++) {
        oldBoxes[lvl].resize(0);
        oldBoxes[lvl].push_back(m_domains[lvl].domainBox());
      }
    }
    else {
      for (int lvl = 0; lvl <= topLevel; lvl++) {
        oldBoxes[lvl] = m_grids[lvl].boxArray();
      }
    }

    // Berger-Rigoutsos grid generation
    int newFinestLevel;

    switch (m_gridGenerationMethod) {
    case GridGenerationMethod::BergerRigoutsous: {
      // BRMeshRefine destroys tags.
      Vector<IntVectSet> tags = a_tags;

      BRMeshRefine meshRefine(m_domains[0],
                              m_refinementRatios,
                              m_fillRatioBR,
                              m_minBlockSize,
                              m_bufferSizeBR,
                              m_maxBlockSize);

      newFinestLevel = meshRefine.regrid(newBoxes, tags, baseLevel, topLevel, oldBoxes);

      break;
    }
    case GridGenerationMethod::Tiled: {
      TiledMeshRefine meshRefine(m_domains[0],
                                 m_refinementRatios,
                                 m_minBlockSize * IntVect::Unit,
                                 m_maxBlockSize * IntVect::Unit);

      newFinestLevel = meshRefine.regrid(newBoxes, a_tags);
      newBoxes[0]    = oldBoxes[0];

      break;
    }
    default: {
      MayDay::Error("AmrMesh::buildGrids - logic bust, regridding with unknown regrid algorithm");

      break;
    }
    }

    // Identify the new finest grid level.
    m_finestLevel = std::min(newFinestLevel, maxDepth);            // Don't exceed the finest domain
    m_finestLevel = std::min(m_finestLevel, m_maxSimulationDepth); // Don't exceed maximum simulation depth
    m_finestLevel = std::min(m_finestLevel, hardcap);              // Don't exceed hardcap
  }
  else { // Only end up here if we have a single grid level, i.e. just single-level grid decomposition.
    newBoxes.resize(1);
    domainSplit(m_domains[0], newBoxes[0], m_maxBlockSize, m_minBlockSize);

    m_finestLevel = 0;
  }

  // Coarsest level also changes in this case, but that's not actually caught by the regridders. We have to do this
  // because the blocking factor could have been changed during runtime option parsing.
  if (a_lmin == 0) {
    domainSplit(m_domains[0], newBoxes[0], m_maxBlockSize, m_minBlockSize);
  }

  this->defineGrids(newBoxes, a_lmin);
}

void
AmrMesh::defineGrids(Vector<Vector<Box>>& a_boxes, const int a_lmin)
{
  CH_TIME("AmrMesh::defineGrids");
  if (m_verbosity > 2) {
    pout() << "AmrMesh::defineGrids" << endl;
  }

  CH_assert(a_boxes.size() > m_finestLevel);

  // Sort the boxes and then load balance them, using the patch volume as a proxy for the computational load.
  Vector<Vector<int>> processorIDs(1 + m_finestLevel);

  // Accumulated loads on each rank.
  Loads rankLoads;
  rankLoads.resetLoads();

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {

    // Sort boxes to ensure locality.
    LoadBalancing::sort(a_boxes[lvl], m_boxSort);

    // Compute the loads for the boxes, using the number of cells in the box as a proxy.
    const Vector<Box>& levelBoxes = a_boxes[lvl];
    Vector<long int>   boxLoads(levelBoxes.size());

    for (int ibox = 0; ibox < levelBoxes.size(); ibox++) {
      boxLoads[ibox] = static_cast<long>(levelBoxes[ibox].numPts());
    }

    // Load balance this grid -- assign grid subsets to the least loaded rank.
    LoadBalancing::makeBalance(processorIDs[lvl], rankLoads, boxLoads, a_boxes[lvl]);
  }

  // Now we define the grids. If a_lmin=0 every grid is new, otherwise keep old grids up to but not including a_lmin
  if (a_lmin == 0) {
    m_grids.resize(1 + m_finestLevel);
    for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
      m_grids[lvl] = DisjointBoxLayout();
      m_grids[lvl].define(a_boxes[lvl], processorIDs[lvl], m_domains[lvl]);
      m_grids[lvl].close();
    }
  }
  else {
    Vector<DisjointBoxLayout> old_grids = m_grids;
    m_grids.resize(1 + m_finestLevel);
    for (int lvl = 0; lvl < a_lmin; lvl++) { // Copy old grids
      m_grids[lvl] = old_grids[lvl];
    }
    for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) { // Create new ones from tags
      m_grids[lvl] = DisjointBoxLayout();
      m_grids[lvl].define(a_boxes[lvl], processorIDs[lvl], m_domains[lvl]);
      m_grids[lvl].close();
    }
  }

  m_hasGrids = true;
}

void
AmrMesh::buildCopiers()
{
  CH_TIME("AmrMesh::buildCopiers");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::buildCopiers" << endl;
  }

  m_validToValidRealmCopiers.clear();
  m_validToValidGhostRealmCopiers.clear();
  m_validGhostToValidRealmCopiers.clear();
  m_validGhostToValidGhostRealmCopiers.clear();

  for (const auto& fromRealm : m_realms) {
    for (const auto& toRealm : m_realms) {

      const std::pair<std::string, std::string> toFrom = std::make_pair(fromRealm.first, toRealm.first);

      Vector<Copier>& validToValidCopiers           = m_validToValidRealmCopiers[toFrom];
      Vector<Copier>& validToValidGhostCopiers      = m_validToValidGhostRealmCopiers[toFrom];
      Vector<Copier>& validGhostToValidCopiers      = m_validGhostToValidRealmCopiers[toFrom];
      Vector<Copier>& validGhostToValidGhostCopiers = m_validGhostToValidGhostRealmCopiers[toFrom];

      validToValidCopiers.clear();
      validToValidGhostCopiers.clear();
      validGhostToValidCopiers.clear();
      validGhostToValidGhostCopiers.clear();

      validToValidCopiers.resize(1 + m_finestLevel);
      validToValidGhostCopiers.resize(1 + m_finestLevel);
      validGhostToValidCopiers.resize(1 + m_finestLevel);
      validGhostToValidGhostCopiers.resize(1 + m_finestLevel);

      for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
        const DisjointBoxLayout& fromDBL = this->getGrids(fromRealm.first)[lvl];
        const DisjointBoxLayout& toDBL   = this->getGrids(toRealm.first)[lvl];
        const ProblemDomain&     domain  = this->getDomains()[lvl];
        const IntVect            ghost   = m_numGhostCells * IntVect::Unit;

        validToValidCopiers[lvl].define(fromDBL, toDBL);
        validToValidGhostCopiers[lvl].define(fromDBL, toDBL, ghost);
        validGhostToValidCopiers[lvl].ghostDefine(fromDBL, toDBL, domain, ghost);
        validGhostToValidGhostCopiers[lvl].ghostDefine(fromDBL, toDBL, domain, ghost, ghost);
      }
    }
  }
}

void
AmrMesh::computeGradient(LevelData<EBCellFAB>&       a_gradient,
                         const LevelData<EBCellFAB>& a_phi,
                         const std::string&          a_realm,
                         const phase::which_phase    a_phase,
                         const int                   a_lvl) const
{
  CH_TIME("AmrMesh::computeGradient(LD<EBCellFAB>, LD<EBCellFAB>, string, phase::which_phase,int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::computeGradient(LD<EBCellFAB>, LD<EBCellFAB>, string, phase::which_phase,int)" << endl;
  }

  const RefCountedPtr<EBGradient>& gradientOp = m_realms[a_realm]->getGradientOp(a_phase)[a_lvl];

  gradientOp->computeLevelGradient(a_gradient, a_phi);
}

void
AmrMesh::computeGradient(EBAMRCellData&           a_gradient,
                         const EBAMRCellData&     a_phi,
                         const std::string&       a_realm,
                         const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::computeGradient(EBAMRCellData, EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::computeGradient(EBAMRCellData, EBAMRCellData, string, phase::which_phase)" << endl;
  }

  CH_assert(a_gradient[0]->nComp() == SpaceDim);
  CH_assert(a_phi[0]->nComp() == 1);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {

    const RefCountedPtr<EBGradient>& gradientOp = m_realms[a_realm]->getGradientOp(a_phase)[lvl];

    const bool hasFine = lvl < m_finestLevel;

    if (hasFine) {
      gradientOp->computeAMRGradient(*a_gradient[lvl], *a_phi[lvl], *a_phi[lvl + 1]);
    }
    else {
      gradientOp->computeLevelGradient(*a_gradient[lvl], *a_phi[lvl]);
    }
  }
}

void
AmrMesh::computeGradient(EBAMRFluxData&           a_gradient,
                         const EBAMRCellData&     a_phi,
                         const std::string&       a_realm,
                         const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::computeGradient(EBAMRFluxData, EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::computeGradient(EBAMRFluxData, EBAMRCellData, string, phase::which_phase)" << endl;
  }

  // clang-format off
  // TLDR: This routine first computes the cell-centered gradient and it averages that to faces. For regular cells this will yield
  //       an 8-point stencil in 2D. We want to reduce that to a six-point stencil in 2D so that the normal derivative does not reach
  //       over a differencing distance of 2*dx (which the tangential derivatives do). So, after averaging the cell-centered gradient to
  //       faces we replace the component normal to the face with its tighter stencil variant.
  //
  //       Finally, we set the coarse-face gradients to be the arithmetic average of the fine faces. We do this to avoid having stencils
  //       that reach under the embedded boundary (where bogus data could be found).
  // clang-format on

  CH_assert(a_gradient[0]->nComp() == SpaceDim);
  CH_assert(a_phi[0]->nComp() == 1);

  // Make some scratch data.
  EBAMRCellData scratch;
  this->allocate(scratch, a_realm, a_phase, SpaceDim);
  this->computeGradient(scratch, a_phi, a_realm, a_phase);

  this->conservativeAverage(scratch, a_realm, a_phase);
  this->interpGhost(scratch, a_realm, a_phase);

  // Average the cells to face and replace the normal derivative with a tighter stencil.
  DataOps::averageCellToFace(a_gradient,
                             scratch,
                             this->getDomains(),
                             this->getFaceIteratorNoBoundary(a_realm, a_phase),
                             this->getDomainFaceIterator(a_realm, a_phase, Side::Lo),
                             this->getDomainFaceIterator(a_realm, a_phase, Side::Hi));
  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const RefCountedPtr<EBGradient>& gradientOp = m_realms[a_realm]->getGradientOp(a_phase)[lvl];

    gradientOp->computeNormalDerivative(*a_gradient[lvl], *a_phi[lvl]);
  }

  // Coarsen the faces.
  this->arithmeticAverage(a_gradient, a_realm, a_phase);
}

void
AmrMesh::computeGradient(MFAMRCellData& a_gradient, const MFAMRCellData& a_phi, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::computeGradient(MFAMRCellData, MFAMRCellData, string)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::computeGradient(MFAMRCellData, MFAMRCellData, string)" << endl;
  }

  for (int iphase = 0; iphase < m_multifluidIndexSpace->numPhases(); iphase++) {
    EBAMRCellData aliasGrad(1 + m_finestLevel);
    EBAMRCellData aliasPhi(1 + m_finestLevel);

    for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
      aliasGrad[lvl] = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());
      aliasPhi[lvl]  = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());

      MultifluidAlias::aliasMF(*aliasGrad[lvl], iphase, *a_gradient[lvl]);
      MultifluidAlias::aliasMF(*aliasPhi[lvl], iphase, *a_phi[lvl]);

      CH_assert(aliasGrad[lvl]->nComp() == SpaceDim);
      CH_assert(aliasPhi[lvl]->nComp() == 1);
    }

    if (iphase == 0) {
      this->computeGradient(aliasGrad, aliasPhi, a_realm, phase::gas);
    }
    else if (iphase == 1) {
      this->computeGradient(aliasGrad, aliasPhi, a_realm, phase::solid);
    }
  }
}

void
AmrMesh::computeGradient(MFAMRFluxData& a_gradient, const MFAMRCellData& a_phi, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::computeGradient(MFAMRFluxData, MFAMRCellData, string)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::computeGradient(MFAMRFluxData, MFAMRCellData, string)" << endl;
  }

  for (int iphase = 0; iphase < m_multifluidIndexSpace->numPhases(); iphase++) {
    EBAMRFluxData aliasGrad(1 + m_finestLevel);
    EBAMRCellData aliasPhi(1 + m_finestLevel);

    for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
      aliasGrad[lvl] = RefCountedPtr<LevelData<EBFluxFAB>>(new LevelData<EBFluxFAB>());
      aliasPhi[lvl]  = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());

      MultifluidAlias::aliasMF(*aliasGrad[lvl], iphase, *a_gradient[lvl]);
      MultifluidAlias::aliasMF(*aliasPhi[lvl], iphase, *a_phi[lvl]);

      CH_assert(aliasGrad[lvl]->nComp() == SpaceDim);
      CH_assert(aliasPhi[lvl]->nComp() == 1);
    }

    if (iphase == 0) {
      this->computeGradient(aliasGrad, aliasPhi, a_realm, phase::gas);
    }
    else if (iphase == 1) {
      this->computeGradient(aliasGrad, aliasPhi, a_realm, phase::solid);
    }
  }
}

void
AmrMesh::average(MFAMRCellData& a_data, const std::string& a_realm, const Average& a_average) const
{
  CH_TIME("AmrMesh::average(MFAMRCellData, string, Average)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(MFAMRCellData, string,Average)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::average(MFAMRCellData) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  EBAMRCellData aliasGas(1 + m_finestLevel);
  EBAMRCellData aliasSol(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    aliasGas[lvl] = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());
    aliasSol[lvl] = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());

    if (!ebisGas.isNull()) {
      MultifluidAlias::aliasMF(*aliasGas[lvl], phase::gas, *a_data[lvl]);
    }
    if (!ebisSol.isNull()) {
      MultifluidAlias::aliasMF(*aliasSol[lvl], phase::solid, *a_data[lvl]);
    }
  }

  if (!ebisGas.isNull()) {
    this->average(aliasGas, a_realm, phase::gas, a_average);
  }
  if (!ebisSol.isNull()) {
    this->average(aliasSol, a_realm, phase::solid, a_average);
  }
}

void
AmrMesh::arithmeticAverage(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::arithmeticAverage(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(MFAMRCellData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Arithmetic);
}

void
AmrMesh::harmonicAverage(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::harmonic(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonic(MFAMRCellData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Harmonic);
}

void
AmrMesh::conservativeAverage(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::conservativeAverage(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(MFAMRCellData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Conservative);
}

void
AmrMesh::average(MFAMRFluxData& a_data, const std::string& a_realm, const Average& a_average) const
{
  CH_TIME("AmrMesh::average(MFAMRFluxData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(MFAMRFluxData, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::average(MFAMRFluxData, string) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  // Alias the data to regular EBFluxFABs
  EBAMRFluxData aliasGas(1 + m_finestLevel);
  EBAMRFluxData aliasSol(1 + m_finestLevel);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    aliasGas[lvl] = RefCountedPtr<LevelData<EBFluxFAB>>(new LevelData<EBFluxFAB>());
    aliasSol[lvl] = RefCountedPtr<LevelData<EBFluxFAB>>(new LevelData<EBFluxFAB>());

    if (!ebisGas.isNull()) {
      MultifluidAlias::aliasMF(*aliasGas[lvl], phase::gas, *a_data[lvl]);
    }
    if (!ebisSol.isNull()) {
      MultifluidAlias::aliasMF(*aliasSol[lvl], phase::solid, *a_data[lvl]);
    }
  }

  if (!ebisGas.isNull()) {
    this->average(aliasGas, a_realm, phase::gas, a_average);
  }
  if (!ebisSol.isNull()) {
    this->average(aliasSol, a_realm, phase::solid, a_average);
  }
}
void
AmrMesh::arithmeticAverage(MFAMRFluxData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::arithmeticAverage(MFAMRFluxData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(MFAMRFluxData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Arithmetic);
}

void
AmrMesh::harmonicAverage(MFAMRFluxData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::harmonicAverage(MFAMRFluxData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonicAverage(MFAMRFluxData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Harmonic);
}

void
AmrMesh::conservativeAverage(MFAMRFluxData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::conservativeAverage(MFAMRFluxData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(MFAMRFluxData, string)" << endl;
  }

  this->average(a_data, a_realm, Average::Conservative);
}

void
AmrMesh::average(EBAMRCellData&           a_data,
                 const std::string&       a_realm,
                 const phase::which_phase a_phase,
                 const Average&           a_average) const
{
  CH_TIME("AmrMesh::average(EBAMRCellData, string, phase::which_phase, Average)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(EBAMRCellData, string, phase::which_phase, Average)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::average(EBAMRCellData) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = m_finestLevel; lvl > 0; lvl--) {
    const int      nComps = a_data[lvl]->nComp();
    const Interval interv(0, nComps - 1);

    EBCoarAve& aveOp = *m_realms[a_realm]->getCoarseAverage(a_phase)[lvl];

    aveOp.averageData(*a_data[lvl - 1], *a_data[lvl], interv, a_average);
  }
}

void
AmrMesh::average(EBAMRCellData&           a_data,
                 const std::string&       a_realm,
                 const phase::which_phase a_phase,
                 const Average&           a_average,
                 const Interval&          a_variables) const
{
  CH_TIME("AmrMesh::average(EBAMRCellData, string, phase::which_phase, Average, Interval)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(EBAMRCellData, string, phase::which_phase, Average, Interval)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::average(EBAMRCellData) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = m_finestLevel; lvl > 0; lvl--) {
    CH_assert(a_variables.end() < a_data[lvl]->nComp());

    EBCoarAve& aveOp = *m_realms[a_realm]->getCoarseAverage(a_phase)[lvl];

    aveOp.averageData(*a_data[lvl - 1], *a_data[lvl], a_variables, a_average);
  }
}

void
AmrMesh::arithmeticAverage(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::average(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Arithmetic);
}

void
AmrMesh::arithmeticAverage(EBAMRCellData&           a_data,
                           const std::string&       a_realm,
                           const phase::which_phase a_phase,
                           const Interval&          a_variables) const
{
  CH_TIME("AmrMesh::average(EBAMRCellData, string, phase::which_phase, Interval)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::average(EBAMRCellData, string, phase::which_phase, Interval)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Arithmetic, a_variables);
}

void
AmrMesh::harmonicAverage(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::harmonicAverage(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonicAverage(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Harmonic);
}

void
AmrMesh::harmonicAverage(EBAMRCellData&           a_data,
                         const std::string&       a_realm,
                         const phase::which_phase a_phase,
                         const Interval&          a_variables) const
{
  CH_TIME("AmrMesh::harmonicAverage(EBAMRCellData, string, phase::which_phase, Interval)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonicAverage(EBAMRCellData, string, phase::which_phase, Interval)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Harmonic, a_variables);
}

void
AmrMesh::conservativeAverage(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::conservativeAverage(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Conservative);
}

void
AmrMesh::conservativeAverage(EBAMRCellData&           a_data,
                             const std::string&       a_realm,
                             const phase::which_phase a_phase,
                             const Interval&          a_variables) const
{
  CH_TIME("AmrMesh::conservativeAverage(EBAMRCellData, string, phase::which_phase, Interval)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(EBAMRCellData, string, phase::which_phase, Interval)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Conservative, a_variables);
}

void
AmrMesh::average(EBAMRFluxData&           a_data,
                 const std::string&       a_realm,
                 const phase::which_phase a_phase,
                 const Average&           a_average) const
{
  CH_TIME("AmrMesh::arithmeticAverage(EBAMRFluxData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(EBAMRFluxData, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::average(EBAMRFluxData) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = m_finestLevel; lvl > 0; lvl--) {
    const int      nComps = a_data[lvl]->nComp();
    const Interval interv(0, nComps - 1);

    EBCoarAve& aveOp = *m_realms[a_realm]->getCoarseAverage(a_phase)[lvl];

    aveOp.averageData(*a_data[lvl - 1], *a_data[lvl], interv, a_average);
  }
}

void
AmrMesh::arithmeticAverage(EBAMRFluxData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::arithmeticAverage(EBAMRFluxData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(EBAMRFluxData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Arithmetic);
}

void
AmrMesh::harmonicAverage(EBAMRFluxData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::harmonicAverage(EBAMRFluxData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonicAverage(EBAMRFluxData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Harmonic);
}

void
AmrMesh::conservativeAverage(EBAMRFluxData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::conservativeAverage(EBAMRFluxData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(EBAMRFluxData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Conservative);
}

void
AmrMesh::average(EBAMRIVData&             a_data,
                 const std::string&       a_realm,
                 const phase::which_phase a_phase,
                 const Average&           a_average) const
{
  CH_TIME("AmrMesh::arithmeticAverage(EBAMRIVData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(EBAMRIVData, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::average(EBAMRIVData) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = m_finestLevel; lvl > 0; lvl--) {
    const int      nComps = a_data[lvl]->nComp();
    const Interval interv(0, nComps - 1);

    EBCoarAve& aveOp = *m_realms[a_realm]->getCoarseAverage(a_phase)[lvl];

    aveOp.averageData(*a_data[lvl - 1], *a_data[lvl], interv, a_average);
  }
}

void
AmrMesh::arithmeticAverage(EBAMRIVData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::arithmeticAverage(EBAMRIVData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::arithmeticAverage(EBAMRIVData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Arithmetic);
}

void
AmrMesh::harmonicAverage(EBAMRIVData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::harmonicAverage(EBAMRIVData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::harmonicAverage(EBAMRIVData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Harmonic);
}

void
AmrMesh::conservativeAverage(EBAMRIVData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::conservativeAverage(EBAMRFluxData, string, phase::which_phase");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::conservativeAverage(EBAMRFluxData, string, phase::which_phase)" << endl;
  }

  this->average(a_data, a_realm, a_phase, Average::Conservative);
}

void
AmrMesh::interpGhost(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::interpGhost(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhost(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhost(EBAMRCellData, string, phase::which_phase) - could not find realm '" +
                      a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  this->interpGhostPwl(a_data, a_realm, a_phase);
}

void
AmrMesh::interpGhost(LevelData<EBCellFAB>&       a_fineData,
                     const LevelData<EBCellFAB>& a_coarData,
                     const int                   a_fineLevel,
                     const std::string&          a_realm,
                     const phase::which_phase    a_phase) const
{
  CH_TIME("AmrMesh::interpGhost(LD<EBCellFAB>, LD<EBCellFAB>, int, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhost(LD<EBCellFAB>, LD<EBCellFAB>, int, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string
      str = "AmrMesh::interpGhost(LD<EBCellFAB>, LD<EBCellFAB>, int, string, phase::which_phase) - could not find realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  if (a_fineLevel > 0) {
    const int      nComps = a_fineData.nComp();
    const Interval interv = Interval(0, nComps - 1);

    EBGhostCellInterpolator& interpolator = *m_realms[a_realm]->getGhostCellInterpolator(a_phase)[a_fineLevel];

    interpolator.interpolate(a_fineData, a_coarData, interv, EBGhostCellInterpolator::Type::MinMod);
  }

  // Unconditional: on the coarsest level this is the only thing that fills the ghost cells, and on the finer
  // ones the interpolator leaves them inconsistent -- see EBGhostCellInterpolator::interpolate.
  a_fineData.exchange();
}

void
AmrMesh::interpGhost(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::interpGhost(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhost(MFAMRCellData, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhost(MFAMRCellData, string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  this->interpGhostPwl(a_data, a_realm);
}

void
AmrMesh::interpGhostPwl(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::interpGhostPwl(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhostPwl(MFAMRCellData, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhostPwl(MFAMRCellData, string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  // Interpolate single-phase views of the data. A phase without an EB index space is skipped, so unlike a plain
  // alias() over both phases we never ask an MFCellFAB for a phase it does not carry. The views are not exchanged:
  // the multifluid data is exchanged once afterwards, through its own Copier, which fills the ghost cells of both
  // phases.
  for (const phase::which_phase curPhase : {phase::gas, phase::solid}) {
    const RefCountedPtr<EBIndexSpace>& ebis = (curPhase == phase::gas) ? ebisGas : ebisSol;

    if (ebis.isNull()) {
      continue;
    }

    EBAMRCellData aliasData;

    this->allocatePointer(aliasData, a_realm);
    this->alias(aliasData, curPhase, a_data);

    for (int lvl = m_finestLevel; lvl > 0; lvl--) {
      const int      nComps = aliasData[lvl]->nComp();
      const Interval interv(0, nComps - 1);

      EBGhostCellInterpolator& interpolator = *m_realms[a_realm]->getGhostCellInterpolator(curPhase)[lvl];

      interpolator.interpolate(*aliasData[lvl], *aliasData[lvl - 1], interv, EBGhostCellInterpolator::Type::MinMod);
    }
  }

  a_data.exchange();
}

void
AmrMesh::interpGhostPwl(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::interpGhostPwl(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhostPwl(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhostPwl(ebamrcell, Realm, phase) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = m_finestLevel; lvl > 0; lvl--) {
    const int      nComps = a_data[lvl]->nComp();
    const Interval interv(0, nComps - 1);

    EBGhostCellInterpolator& interpolator = *m_realms[a_realm]->getGhostCellInterpolator(a_phase)[lvl];

    interpolator.interpolate(*a_data[lvl], *a_data[lvl - 1], interv, EBGhostCellInterpolator::Type::MinMod);
  }

  // The interpolator leaves the ghost cells inconsistent -- see EBGhostCellInterpolator::interpolate. This is
  // where they are made whole again, for every level at once.
  a_data.exchange();
}

void
AmrMesh::interpGhostMG(MFAMRCellData& a_data, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::interpGhostMG(MFAMRCellData, string)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhostMG(MFAMRCellData, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhostMG(MFAMRCellData, string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_realms[a_realm]->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_realms[a_realm]->getEBIndexSpace(phase::solid);

  // Interpolate single-phase views of the data. A phase without an EB index space is skipped, so unlike a plain
  // alias() over both phases we never ask an MFCellFAB for a phase it does not carry. The views are not exchanged:
  // the multifluid data is exchanged once afterwards, through its own Copier, which fills the ghost cells of both
  // phases.
  for (const phase::which_phase curPhase : {phase::gas, phase::solid}) {
    const RefCountedPtr<EBIndexSpace>& ebis = (curPhase == phase::gas) ? ebisGas : ebisSol;

    if (ebis.isNull()) {
      continue;
    }

    EBAMRCellData aliasData;

    this->allocatePointer(aliasData, a_realm);
    this->alias(aliasData, curPhase, a_data);

    for (int lvl = 1; lvl <= m_finestLevel; lvl++) {
      const int nComps = aliasData[lvl]->nComp();

      RefCountedPtr<EBMultigridInterpolator>& interpolator = m_realms[a_realm]->getMultigridInterpolator(curPhase)[lvl];

      interpolator->coarseFineInterp(*aliasData[lvl], *aliasData[lvl - 1], Interval(0, nComps - 1));
    }
  }

  a_data.exchange();
}

void
AmrMesh::interpGhostMG(EBAMRCellData& a_data, const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::interpGhostPwl(EBAMRCellData, string, phase::which_phase)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpGhostPwl(EBAMRCellData, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpGhostPwl(ebamrcell, Realm, phase) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  for (int lvl = 1; lvl <= m_finestLevel; lvl++) {
    const int nComps = a_data[lvl]->nComp();

    RefCountedPtr<EBMultigridInterpolator>& interpolator = m_realms[a_realm]->getMultigridInterpolator(a_phase)[lvl];

    interpolator->coarseFineInterp(*a_data[lvl], *a_data[lvl - 1], Interval(0, nComps - 1));
  }

  a_data.exchange();
}

void
AmrMesh::interpToNewGrids(MFAMRCellData&                   a_newData,
                          const MFAMRCellData&             a_oldData,
                          const int                        a_lmin,
                          const int                        a_oldFinestLevel,
                          const int                        a_newFinestLevel,
                          const EBCoarseToFineInterp::Type a_type)
{
  CH_TIME("AmrMesh::interpToNewGrids(MFAMRCellData)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToNewGrids(MFAMRCellData)" << endl;
  }

  for (int i = 0; i < phase::numPhases; i++) {
    phase::which_phase curPhase;

    if (i == 0) {
      curPhase = phase::gas;
    }
    else {
      curPhase = phase::solid;
    }

    const RefCountedPtr<EBIndexSpace>& ebis = m_multifluidIndexSpace->getEBIndexSpace(curPhase);

    if (!(ebis.isNull())) {
      EBAMRCellData       newData = this->alias(curPhase, a_newData);
      const EBAMRCellData oldData = this->alias(curPhase, a_oldData);

      this->interpToNewGrids(newData, oldData, curPhase, a_lmin, a_oldFinestLevel, a_newFinestLevel, a_type);
    }
  }
}

void
AmrMesh::interpToNewGrids(EBAMRCellData&                   a_newData,
                          const EBAMRCellData&             a_oldData,
                          const phase::which_phase         a_phase,
                          const int                        a_lmin,
                          const int                        a_oldFinestLevel,
                          const int                        a_newFinestLevel,
                          const EBCoarseToFineInterp::Type a_type)
{
  CH_TIME("AmrMesh::interpToNewGrids(EBAMRCellData)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToNewGrids(EBAMRCellData)" << endl;
  }

  CH_assert(a_newData.getRealm() == a_oldData.getRealm());
  CH_assert(a_newData[0]->nComp() == a_oldData[0]->nComp());
  CH_assert(!m_hasRegridCopiers || m_oldToNewCellCopiers.count(a_newData.getRealm()) > 0);

  const int      nComp  = a_newData[0]->nComp();
  const Interval interv = Interval(0, nComp - 1);
  const IntVect  ghost  = m_numGhostCells * IntVect::Unit;

  // These levels have not changed but ownership MIGHT have changed. We use a pre-defined Copier here if we can. This
  // really matters for performance at large scales (> 1M boxes and 10k ranks).
  for (int lvl = 0; lvl <= std::max(0, a_lmin - 1); lvl++) {
    if (m_hasRegridCopiers && a_newData[lvl]->ghostVect() == ghost) {
      //      const Copier& copier = m_oldToNewCellCopiers.at(a_newData.getRealm())[lvl];
      Copier copier(m_oldToNewCellCopiers.at(a_newData.getRealm())[lvl]);

      CH_assert(copier.isDefined());

      a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
    }
    else {
      pout() << "AmrMesh::interpToNewGrids - using on-the-fly copier (performance hit expected)" << endl;
      Copier copier(a_oldData[lvl]->disjointBoxLayout(),
                    a_newData[lvl]->disjointBoxLayout(),
                    a_newData[lvl]->ghostVect());

      a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
    }
  }

  // These levels have changed.
  for (int lvl = std::max(1, a_lmin); lvl <= a_newFinestLevel; lvl++) {
    RefCountedPtr<EBCoarseToFineInterp>& interpolator = this->getFineInterp(a_newData.getRealm(), a_phase)[lvl];

    // Interpolate the data.
    interpolator->interpolate(*a_newData[lvl], *a_newData[lvl - 1], interv, a_type);

    // There could be parts of the new grid that overlapped with the old grid (on level lvl) -- we don't want
    // to pollute the solution with interpolation there since we already have valid data.
    if (lvl <= std::min(a_oldFinestLevel, a_newFinestLevel)) {
      if (m_hasRegridCopiers && a_newData[lvl]->ghostVect() == ghost) {
        //        const Copier& copier = m_oldToNewCellCopiers.at(a_newData.getRealm())[lvl];
        Copier copier(m_oldToNewCellCopiers.at(a_newData.getRealm())[lvl]);

        CH_assert(copier.isDefined());

        a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
      }
      else {
        pout() << "AmrMesh::interpToNewGrids - using on-the-fly copier (performance hit expected)" << endl;
        Copier copier(a_oldData[lvl]->disjointBoxLayout(),
                      a_newData[lvl]->disjointBoxLayout(),
                      a_newData[lvl]->ghostVect());

        a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
      }
    }
  }
}

void
AmrMesh::interpToNewGrids(EBAMRIVData&                     a_newData,
                          const EBAMRIVData&               a_oldData,
                          const phase::which_phase         a_phase,
                          const int                        a_lmin,
                          const int                        a_oldFinestLevel,
                          const int                        a_newFinestLevel,
                          const EBCoarseToFineInterp::Type a_type)
{
  CH_TIME("AmrMesh::interpToNewGrids(EBAMRIVData)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToNewGrids(EBAMRIVData)" << endl;
  }

  CH_assert(a_newData.getRealm() == a_oldData.getRealm());
  CH_assert(a_newData[0]->nComp() == a_oldData[0]->nComp());
  CH_assert(!m_hasRegridCopiers || m_oldToNewEBCopiers.count(a_newData.getRealm()) > 0);

  const int      nComp  = a_newData[0]->nComp();
  const Interval interv = Interval(0, nComp - 1);
  const IntVect  ghost  = m_numGhostCells * IntVect::Unit;

  // These levels have not changed but ownership might have changed so we still need to copy.
  for (int lvl = 0; lvl <= std::max(0, a_lmin - 1); lvl++) {
    if (m_hasRegridCopiers && a_newData[lvl]->ghostVect() == ghost) {
      //      const Copier& copier = m_oldToNewEBCopiers.at(a_newData.getRealm())[lvl];
      Copier copier(m_oldToNewEBCopiers.at(a_newData.getRealm())[lvl]);

      CH_assert(copier.isDefined());

      a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
    }
    else {
      pout() << "AmrMesh::interpToNewGrids - using on-the-fly copier (performance hit expected)" << endl;
      Copier copier(a_oldData[lvl]->disjointBoxLayout(),
                    a_newData[lvl]->disjointBoxLayout(),
                    a_newData[lvl]->ghostVect());

      a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
    }
  }

  for (int lvl = std::max(1, a_lmin); lvl <= a_newFinestLevel; lvl++) {
    RefCountedPtr<EBCoarseToFineInterp>& interpolator = this->getFineInterp(a_newData.getRealm(), a_phase)[lvl];

    interpolator->interpolate(*a_newData[lvl], *a_newData[lvl - 1], interv, a_type);

    // There could be parts of the new grid that overlapped with the old grid (on level lvl) -- we don't want
    // to pollute the solution with interpolation errors there since we already have valid data.
    if (lvl <= std::min(a_oldFinestLevel, a_newFinestLevel)) {
      if (m_hasRegridCopiers && a_newData[lvl]->ghostVect() == ghost) {
        //        const Copier& copier = m_oldToNewEBCopiers.at(a_newData.getRealm())[lvl];
        Copier copier(m_oldToNewEBCopiers.at(a_newData.getRealm())[lvl]);

        CH_assert(copier.isDefined());

        a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
      }
      else {
        pout() << "AmrMesh::interpToNewGrids - using on-the-fly copier (performance hit expected)" << endl;
        Copier copier(a_oldData[lvl]->disjointBoxLayout(),
                      a_newData[lvl]->disjointBoxLayout(),
                      a_newData[lvl]->ghostVect());

        a_oldData[lvl]->copyTo(interv, *a_newData[lvl], interv, copier);
      }
    }
  }
}

void
AmrMesh::interpToCentroids(EBAMRCellData&           a_data,
                           const std::string&       a_realm,
                           const phase::which_phase a_phase) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(AMR)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToCentroids(AMR)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(AMR) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    this->interpToCentroids(*a_data[lvl], a_realm, a_phase, lvl);
  }
}

void
AmrMesh::interpToCentroids(LevelData<EBCellFAB>&    a_data,
                           const std::string&       a_realm,
                           const phase::which_phase a_phase,
                           const int                a_level) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(level)");

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_finestLevel);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(level) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const auto& cellCentroidInterp = m_realms[a_realm]->getCellCentroidInterpolation(a_phase)[a_level];

  cellCentroidInterp->interpolate(a_data);
}

void
AmrMesh::interpToCentroids(LevelData<EBCellFAB>&       a_centroidData,
                           const LevelData<EBCellFAB>& a_cellData,
                           const std::string&          a_realm,
                           const phase::which_phase    a_phase,
                           const int                   a_level) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(level, separate storage)");

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_finestLevel);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(level, separate storage) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const auto& cellCentroidInterp = m_realms[a_realm]->getCellCentroidInterpolation(a_phase)[a_level];

  cellCentroidInterp->interpolate(a_centroidData, a_cellData);
}

void
AmrMesh::interpToCentroids(EBCellFAB&               a_centroidData,
                           const EBCellFAB&         a_cellData,
                           const std::string&       a_realm,
                           const phase::which_phase a_phase,
                           const int                a_level,
                           const DataIndex&         a_din) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(patch)");

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_finestLevel);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(level) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const auto& cellCentroidInterp = m_realms[a_realm]->getCellCentroidInterpolation(a_phase)[a_level];

  cellCentroidInterp->interpolate<EBCellFAB>(a_centroidData, a_cellData, a_din);
}

void
AmrMesh::interpToCentroids(EBAMRIVData&             a_centroidData,
                           const EBAMRCellData&     a_cellData,
                           const std::string&       a_realm,
                           const phase::which_phase a_phase) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(ebamrivdata)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToCentroids(ebamirvdata)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(ebamirvdata) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    this->interpToCentroids(*a_centroidData[lvl], *a_cellData[lvl], a_realm, a_phase, lvl);
  }
}

void
AmrMesh::interpToCentroids(LevelData<BaseIVFAB<Real>>& a_centroidData,
                           const LevelData<EBCellFAB>& a_cellData,
                           const std::string&          a_realm,
                           const phase::which_phase    a_phase,
                           const int                   a_level) const noexcept
{
  CH_TIME("AmrMesh::interpToCentroids(baseivfab, level)");

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_finestLevel);

  if (!this->queryRealm(a_realm)) {
    std::string str = "AmrMesh::interpToCentroids(baseivfab, level) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  const auto& cellCentroidInterp = m_realms[a_realm]->getCellCentroidInterpolation(a_phase)[a_level];

  cellCentroidInterp->interpolate(a_centroidData, a_cellData);
}

void
AmrMesh::interpToEB(EBAMRIVData&             a_centroidData,
                    const EBAMRCellData&     a_cellData,
                    const std::string&       a_realm,
                    const phase::which_phase a_phase) const noexcept
{
  CH_TIME("AmrMesh::interpToEB(ebamrivdata)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToEB(ebamirvdata)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::interpToEB(ebamrivdata) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    this->interpToEB(*a_centroidData[lvl], *a_cellData[lvl], a_realm, a_phase, lvl);
  }
}

void
AmrMesh::interpToEB(LevelData<BaseIVFAB<Real>>& a_centroidData,
                    const LevelData<EBCellFAB>& a_cellData,
                    const std::string&          a_realm,
                    const phase::which_phase    a_phase,
                    const int                   a_level) const noexcept
{
  CH_TIME("AmrMesh::interpToEB(LD<BaseIVFAB<Real>>)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToEB(LD<BaseIVFAB<Real>>)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::interpToEB(LD<BaseIVFAB<Real>>) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  const auto& ebCentroidInterp = m_realms[a_realm]->getEBCentroidInterpolation(a_phase)[a_level];

  ebCentroidInterp->interpolate(a_centroidData, a_cellData);
}

void
AmrMesh::interpToEB(BaseIVFAB<Real>&         a_centroidData,
                    const EBCellFAB&         a_cellData,
                    const std::string&       a_realm,
                    const phase::which_phase a_phase,
                    const int                a_level,
                    const DataIndex&         a_din) const noexcept
{
  CH_TIME("AmrMesh::interpToEB(BaseIVFAB<Real>)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::interpToEB(BaseIVFAB<Real>)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::interpToEB(BaseIVFAB<Real>) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  const auto& ebCentroidInterp = m_realms[a_realm]->getEBCentroidInterpolation(a_phase)[a_level];

  ebCentroidInterp->interpolate(a_centroidData, a_cellData, a_din);
}

void
AmrMesh::setCoarsestGrid(const IntVect& a_nCells)
{
  CH_TIME("AmrMesh::setCoarsestGrid()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::setCoarsestGrid()" << endl;
  }

  m_numCells = a_nCells;
}

void
AmrMesh::parseVerbosity()
{
  CH_TIME("AmrMesh::parseVerbosity");
  m_verbosity = AmrMesh::options().value<int>(m_caseBlock, "verbosity");

  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseVerbosity()" << endl;
  }
}

void
AmrMesh::parseCoarsestLevelNumCells()
{
  CH_TIME("AmrMesh::parseCoarsestLevelNumCells()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseCoarsestLevelNumCells()" << endl;
  }

  m_numCells = AmrMesh::options().value<IntVect>(m_caseBlock, "coarsest_domain");
}

void
AmrMesh::parseMaxEbDepth()
{
  CH_TIME("AmrMesh::parseMaxEbDepth()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMaxEbDepth()" << endl;
  }
  int depth;
  depth = AmrMesh::options().value<int>(m_caseBlock, "max_eb_depth");
  if (depth >= 0) {
    m_maxEbDepth = depth;
  }
  else {
    m_maxEbDepth = 0;
  }
}

void
AmrMesh::parseMaxSimulationDepth()
{
  CH_TIME("AmrMesh::parseMaxSimulationDepth()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMaxSimulationDepth()" << endl;
  }
  int depth;
  depth = AmrMesh::options().value<int>(m_caseBlock, "max_sim_depth");
  if (depth >= 0) {
    m_maxSimulationDepth = depth;
  }
  else {
    m_maxSimulationDepth = m_maxEbDepth;
  }

  // The domains are built once, so a depth changed at run time cannot reach past the finest of them.
  if (m_domains.size() > 0) {
    m_maxSimulationDepth = std::min(m_maxSimulationDepth, this->getMaxDomainDepth());
  }
}

void
AmrMesh::parseRefinementRatios()
{
  CH_TIME("AmrMesh::parseRefinementRatios()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseRefinementRatios()" << endl;
  }

  Vector<int> ratios(AmrMesh::options().value<std::vector<int>>(m_caseBlock, "ref_rat"));

  // Pad with whatever was last specified if user didn't supply enough refinement factors
  while (ratios.size() < std::max(m_maxEbDepth, m_maxSimulationDepth)) {
    //    ratios.push_back(2);
    ratios.push_back(ratios.back());
  }

  m_refinementRatios = ratios;
}

void
AmrMesh::parseBrFillRatio()
{
  CH_TIME("AmrMesh::parseBrFillRatio()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseBrFillRatio()" << endl;
  }
  m_fillRatioBR = AmrMesh::options().value<Real>(m_caseBlock, "fill_ratio");
}

void
AmrMesh::setFinestLevel(const int a_finestLevel)
{
  CH_TIME("AmrMesh::setFinestLevel(int)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::setFinestLevel(int)" << endl;
  }

  m_finestLevel = a_finestLevel;
  m_finestLevel = Min(m_finestLevel, this->getMaxDomainDepth()); // Don't exceed the finest domain
  m_finestLevel = Min(m_finestLevel, m_maxSimulationDepth);      // Don't exceed maximum simulation depth
}

void
AmrMesh::setGrids(const Vector<Vector<Box>>&                             a_boxes,
                  const std::map<std::string, Vector<Vector<long int>>>& a_realmsAndLoads)
{
  CH_TIME("AmrMesh::setGrids(Vector<Vector<Box> >, std::map<string, Vector<Vector<long int> >)");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::setGrids(Vector<Vector<Box> >, std::map<string, Vector<Vector<long int> >)" << endl;
  }

  // clang-format off
  // TLDR: This routine is called by driver when restarting from an HDF5 file. The boxes are the same for all realms, but
  //       the restart feature can use checkpointed loads. These are read from file and sent to this routine so we can call
  //       LoadBalancing.
  // clang-format on

  const int lmin = 0;

  for (const auto& r : a_realmsAndLoads) {
    const std::string&              curRealm = r.first;
    const Vector<Vector<long int>>& curLoads = r.second;

    Vector<Vector<int>> processorIDs(1 + m_finestLevel);

    // Do load balancing.
    Loads rankLoads;
    rankLoads.resetLoads();

    for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
      LoadBalancing::makeBalance(processorIDs[lvl], rankLoads, curLoads[lvl], a_boxes[lvl]);
    }

    this->regridRealm(curRealm, processorIDs, a_boxes, lmin);
  }

  // Set the proxy grids, too.
  m_grids    = m_realms[Realm::Primal]->getGrids();
  m_hasGrids = true;
}

void
AmrMesh::parseMaxBlockSize()
{
  CH_TIME("AmrMesh::parseMaxBlockSize()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMaxBlockSize()" << endl;
  }
  const int blockSize = AmrMesh::options().value<int>(m_caseBlock, "max_block_size");

  // Validity (floor, multiple of min_block_size) is enforced at runtime in sanityCheck.
  m_maxBlockSize = blockSize;
}

void
AmrMesh::parseMaxEbisBoxSize()
{
  CH_TIME("AmrMesh::parseMaxEbisBoxSize()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMaxEbisBoxSize()" << endl;
  }
  int boxSize;
  boxSize = AmrMesh::options().value<int>(m_caseBlock, "max_ebis_box");
  if (boxSize >= 4 && boxSize % 2 == 0) {
    m_maxEbisBoxSize = boxSize;
  }
  else {
    MayDay::Abort("AmrMesh::parseMaxEbisBoxSize - must have box_size >= 8 and divisible by 2");
  }
}

void
AmrMesh::parseBrBufferSize()
{
  CH_TIME("AmrMesh::parseBrBufferSize()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseBrBufferSize()" << endl;
  }
  int buffer = 2;
  buffer     = AmrMesh::options().value<int>(m_caseBlock, "buffer_size");
  if (buffer > 0) {
    m_bufferSizeBR = buffer;
  }
  else {
    MayDay::Error("AmrMesh::parseBrBufferSize() - must have buffer > 0");
  }
}

void
AmrMesh::parseGridGeneration()
{
  CH_TIME("AmrMesh::parseGridGeneration()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseGridGeneration()" << endl;
  }
  std::string str;
  str = AmrMesh::options().value<std::string>(m_caseBlock, "grid_algorithm");
  if (str == "br") {
    m_gridGenerationMethod = GridGenerationMethod::BergerRigoutsous;
  }
  else if (str == "tiled") {
    m_gridGenerationMethod = GridGenerationMethod::Tiled;
  }
  else {
    MayDay::Abort("AmrMesh::parseGridGeneration - unknown grid generation method requested");
  }

  str = AmrMesh::options().value<std::string>(m_caseBlock, "box_sorting");
  if (str == "none") {
    m_boxSort = BoxSorting::None;
  }
  else if (str == "std") {
    m_boxSort = BoxSorting::Std;
  }
  else if (str == "shuffle") {
    m_boxSort = BoxSorting::Shuffle;
  }
  else if (str == "morton") {
    m_boxSort = BoxSorting::Morton;
  }
  else if (str == "hilbert") {
    m_boxSort = BoxSorting::Hilbert;
  }
  else {
    MayDay::Abort("AmrMesh::parseGridGeneration - unknown box sorting method requested");
  }
}

void
AmrMesh::parseMinBlockSize()
{
  CH_TIME("AmrMesh::parseMinBlockSize()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMinBlockSize()" << endl;
  }
  const int blocking = AmrMesh::options().value<int>(m_caseBlock, "min_block_size");

  // Validity (divisibility, floor, relation to max_block_size) is enforced at runtime in sanityCheck.
  m_minBlockSize = blocking;
}

void
AmrMesh::parseEbGhostCells()
{
  CH_TIME("AmrMesh::parseEbGhostCells()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseEbGhostCells()" << endl;
  }
  m_numEbGhostsCells = AmrMesh::options().value<int>(m_caseBlock, "eb_ghost");

  if (m_numEbGhostsCells < 0) {
    MayDay::Error("AmrMesh::parseEbGhostCells -- you have specified a negative number of ghost cells");
  }
}

void
AmrMesh::parseEbBlockSizes()
{
  CH_TIME("AmrMesh::parseEbBlockSizes()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseEbBlockSizes()" << endl;
  }
  m_ebMinBlockSize = AmrMesh::options().value<int>(m_caseBlock, "eb_min_block_size");
  m_ebMaxBlockSize = AmrMesh::options().value<int>(m_caseBlock, "eb_max_block_size");

  // What ComputationalGeometry::makeGrids needs of them, said here so that a bad input file stops before any
  // geometry is built. That the tile is wide enough for the EB ghosts is checked there, where the ghost width
  // the geometry is actually built with is known.
  if (m_ebMinBlockSize <= 0) {
    MayDay::Error("AmrMesh::parseEbBlockSizes -- 'eb_min_block_size' must be positive");
  }
  if (m_ebMaxBlockSize <= 0) {
    MayDay::Error("AmrMesh::parseEbBlockSizes -- 'eb_max_block_size' must be positive");
  }
  if (m_ebMaxBlockSize % m_ebMinBlockSize != 0) {
    MayDay::Error("AmrMesh::parseEbBlockSizes -- 'eb_max_block_size' must be a whole number of 'eb_min_block_size'");
  }
}

void
AmrMesh::parseNumGhostCells()
{
  CH_TIME("AmrMesh::parseNumGhostCells()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseNumGhostCells()" << endl;
  }
  m_numGhostCells    = AmrMesh::options().value<int>(m_caseBlock, "num_ghost");
  m_numLsfGhostCells = AmrMesh::options().value<int>(m_caseBlock, "lsf_ghost");

  if (m_numGhostCells < 0) {
    MayDay::Error("AmrMesh::parseNumGhostCells -- you have specified a negative number of ghost cells for mesh data");
  }
  if (m_numLsfGhostCells < 0) {
    MayDay::Error(
      "AmrMesh::parseNumGhostCells -- you have specified a negative number of ghost cells for level-set mesh data");
  }
}

void
AmrMesh::parseMultigridInterpolator()
{
  CH_TIME("AmrMesh::parseMultigridInterpolator()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMultigridInterpolator()" << endl;
  }
  m_multigridInterpOrder  = AmrMesh::options().value<int>(m_caseBlock, "mg_interp_order");
  m_multigridInterpRadius = AmrMesh::options().value<int>(m_caseBlock, "mg_interp_radius");
  m_multigridInterpWeight = AmrMesh::options().value<int>(m_caseBlock, "mg_interp_weight");

  if (m_multigridInterpOrder < 0) {
    MayDay::Error("AmrMesh::parseMultigridInterpolator -- you have specified negative order!");
  }
  if (m_multigridInterpRadius <= 0) {
    MayDay::Error("AmrMesh::parseMultigridInterpolator -- you have specified a non-positive radius!");
  }
  if (m_multigridInterpWeight < 0) {
    MayDay::Error("AmrMesh::parseMultigridInterpolator -- you have specified negative weighting");
  }
}

void
AmrMesh::parseStateRedistribution()
{
  CH_TIME("AmrMesh::parseStateRedistribution()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseStateRedistribution()" << endl;
  }
  m_srdOrder         = AmrMesh::options().value<int>(m_caseBlock, "srd_order");
  m_srdTargetVolFrac = AmrMesh::options().value<Real>(m_caseBlock, "srd_target_volfrac");

  if (m_srdOrder != 0 && m_srdOrder != 2) {
    MayDay::Error("AmrMesh::parseStateRedistribution -- srd_order must be 0 or 2");
  }
  if (!(m_srdTargetVolFrac > 0.0 && m_srdTargetVolFrac <= 1.0)) {
    MayDay::Error("AmrMesh::parseStateRedistribution -- srd_target_volfrac must be in (0, 1]");
  }
}

void
AmrMesh::parseMirrorDeposition()
{
  CH_TIME("AmrMesh::parseMirrorDeposition()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseMirrorDeposition()" << endl;
  }
  m_mirrorBandRadius         = AmrMesh::options().value<int>(m_caseBlock, "mirror_band_radius");
  m_mirrorConditionTolerance = AmrMesh::options().value<Real>(m_caseBlock, "mirror_cond_tol");
  m_mirrorCreaseTolerance    = AmrMesh::options().value<Real>(m_caseBlock, "mirror_crease_tol");
  m_mirrorMaxJacobian        = AmrMesh::options().value<Real>(m_caseBlock, "mirror_max_jacobian");
  m_mirrorMinDenominator     = AmrMesh::options().value<Real>(m_caseBlock, "mirror_min_denom");

  if (m_mirrorBandRadius < 1) {
    MayDay::Error("AmrMesh::parseMirrorDeposition -- 'mirror_band_radius' must be at least 1");
  }
  if (m_mirrorConditionTolerance <= 0.0 || m_mirrorCreaseTolerance <= 0.0) {
    MayDay::Error("AmrMesh::parseMirrorDeposition -- 'mirror_cond_tol' and 'mirror_crease_tol' must be positive");
  }
  if (m_mirrorMaxJacobian <= 1.0) {
    MayDay::Error("AmrMesh::parseMirrorDeposition -- 'mirror_max_jacobian' must exceed one");
  }
  if (m_mirrorMinDenominator <= 0.0) {
    MayDay::Error("AmrMesh::parseMirrorDeposition -- 'mirror_min_denom' must be positive");
  }
}

void
AmrMesh::parseCellCentroidInterpolation()
{
  CH_TIME("AmrMesh::parseCellCentroidInterpolation()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseCellCentroidInterpolation()" << endl;
  }
  std::string str;

  str = AmrMesh::options().value<std::string>(m_caseBlock, "centroid_interp");

  if (str == "constant") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::Constant;
  }
  else if (str == "linear") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::Linear;
  }
  else if (str == "taylor") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::Taylor;
  }
  else if (str == "lsq") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::LeastSquares;
  }
  else if (str == "pwl") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::PiecewiseLinear;
  }
  else if (str == "minmod") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::MinMod;
  }
  else if (str == "monotonized_central") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::MonotonizedCentral;
  }
  else if (str == "superbee") {
    m_cellCentroidInterpolationType = CellCentroidInterpolation::Type::Superbee;
  }
  else {
    MayDay::Abort("AmrMesh::parseCellCentroidInterpolation - unknown stencil requested");
  }
}

void
AmrMesh::parseEBCentroidInterpolation()
{
  CH_TIME("AmrMesh::parseEBCentroidInterpolation()");
  if (m_verbosity > 3) {
    pout() << "AmrMesh::parseEBCentroidInterpolation()" << endl;
  }
  std::string str;

  str = AmrMesh::options().value<std::string>(m_caseBlock, "eb_interp");

  if (str == "constant") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::Constant;
  }
  else if (str == "linear") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::Linear;
  }
  else if (str == "taylor") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::Taylor;
  }
  else if (str == "lsq") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::LeastSquares;
  }
  else if (str == "pwl") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::PiecewiseLinear;
  }
  else if (str == "minmod") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::MinMod;
  }
  else if (str == "monotonized_central") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::MonotonizedCentral;
  }
  else if (str == "superbee") {
    m_ebCentroidInterpolationType = EBCentroidInterpolation::Type::Superbee;
  }
  else {
    MayDay::Abort("AmrMesh::parseCellCentroidInterpolation - unknown stencil requested");
  }
}

void
AmrMesh::sanityCheck() const
{
  CH_TIME("AmrMesh::sanityCheck()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::sanityCheck()" << endl;
  }

  CH_assert(m_maxEbDepth >= 0);
  CH_assert(m_fillRatioBR > 0. && m_fillRatioBR <= 1.0);
  CH_assert(m_bufferSizeBR > 0);

  // ---- Block-size validity. These are runtime aborts (not CH_assert) so they also fire in optimized
  //      builds: an invalid min/max combination otherwise corrupts the tile super-factor silently. ----
  for (int lvl = 0; lvl < m_refinementRatios.size(); lvl++) {
    if (m_refinementRatios[lvl] != 2 && m_refinementRatios[lvl] != 4) {
      MayDay::Abort("AmrMesh::sanityCheck -- ref_rat entries must be 2 or 4");
    }
    if (m_minBlockSize % m_refinementRatios[lvl] != 0) {
      MayDay::Abort("AmrMesh::sanityCheck -- min_block_size must be divisible by every ref_rat entry");
    }
  }
  if (m_minBlockSize < 2) {
    MayDay::Abort("AmrMesh::sanityCheck -- min_block_size must be >= 2");
  }
  if (m_maxBlockSize < m_minBlockSize) {
    MayDay::Abort("AmrMesh::sanityCheck -- max_block_size must be >= min_block_size");
  }
  if (m_maxBlockSize % m_minBlockSize != 0) {
    MayDay::Abort("AmrMesh::sanityCheck -- max_block_size must be an integer multiple of min_block_size");
  }

  // The number of ghost cells must be strictly smaller than the blocking factor. Because every grid box
  // is a union of min_block_size-aligned tiles, two non-abutting same-level boxes are always >=
  // min_block_size apart; with num_ghost < min_block_size a box's ghost region can therefore only reach
  // its ABUTTING neighbours. The particle ghost-target build (and Chombo's own halo/exchange machinery)
  // relies on this, so it is a live requirement -- enforced in optimized builds too, not a CH_assert.
  if (m_numGhostCells >= m_minBlockSize) {
    const std::string msg = "AmrMesh::sanityCheck -- num_ghost = " + std::to_string(m_numGhostCells) +
                            " must be < min_block_size = " + std::to_string(m_minBlockSize);
    MayDay::Abort(msg.c_str());
  }

  // The data ghost cells are filled from the geometry's ghost cells, so the geometry must reach at least as far.
  if (m_numEbGhostsCells < m_numGhostCells) {
    const std::string msg = "AmrMesh::sanityCheck -- eb_ghost = " + std::to_string(m_numEbGhostsCells) +
                            " must be at least num_ghost = " + std::to_string(m_numGhostCells);
    MayDay::Abort(msg.c_str());
  }

  // The multigrid interpolation fills ghost cells within mg_interp_radius of the refinement boundary, and these must
  // exist in the data.
  if (m_multigridInterpRadius > m_numGhostCells) {
    const std::string msg = "AmrMesh::sanityCheck -- mg_interp_radius = " + std::to_string(m_multigridInterpRadius) +
                            " must be at most num_ghost = " + std::to_string(m_numGhostCells);
    MayDay::Abort(msg.c_str());
  }

  // The coarsest domain must be a whole number of minimum-size blocks in every direction. Refined
  // domains inherit this, and every grid box is then a union of aligned min_block_size tiles. Chombo's
  // domainSplit hard-errors otherwise; front-run it with a clear message.
  for (int dir = 0; dir < SpaceDim; dir++) {
    if (m_numCells[dir] % m_minBlockSize != 0) {
      const std::string msg = "AmrMesh::sanityCheck -- coarsest_domain[" + std::to_string(dir) +
                              "] = " + std::to_string(m_numCells[dir]) +
                              " is not a multiple of min_block_size = " + std::to_string(m_minBlockSize);
      MayDay::Abort(msg.c_str());
    }
  }

#if 0
  // Comment, Robert M, Dec 2025:
  // ----------------------------
  //
  // I'm not sure why this was in here? It seems to work well without this restriction?
  //
  // If this ever becomes a problem, take a look at this again.
  if (m_maxEbDepth > 0) {
    for (int lvl = 0; lvl < m_maxEbDepth; lvl++) {
      if (m_refinementRatios[lvl] > 2 && m_minBlockSize < 8) {
        //        MayDay::Abort("AmrMesh::sanityCheck -- can't use blocking factor < 8 with factor 4 refinement!");
      }
    }
  }
#endif
}

RealVect
AmrMesh::getProbLo() const
{
  return m_probLo;
}

RealVect
AmrMesh::getProbHi() const
{
  return m_probHi;
}

int
AmrMesh::getFinestLevel() const
{
  CH_TIME("AmrMesh::getFinestLevel()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFinestLevel()" << endl;
  }

  return m_finestLevel;
}

int
AmrMesh::getMaxEbDepth() const
{
  CH_TIME("AmrMesh::getMaxEbDepth()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMaxEbDepth()" << endl;
  }

  return m_maxEbDepth;
}

int
AmrMesh::getMaxDomainDepth() const
{
  CH_TIME("AmrMesh::getMaxDomainDepth()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMaxDomainDepth()" << endl;
  }

  return static_cast<int>(m_domains.size()) - 1;
}

int
AmrMesh::getMaxSimulationDepth() const
{
  CH_TIME("AmrMesh::getMaxSimulationDepth()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMaxSimulationDepth()" << endl;
  }

  return m_maxSimulationDepth;
}

int
AmrMesh::getEbMinBlockSize() const
{
  CH_TIME("AmrMesh::getEbMinBlockSize()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::getEbMinBlockSize()" << endl;
  }

  return m_ebMinBlockSize;
}

int
AmrMesh::getEbMaxBlockSize() const
{
  CH_TIME("AmrMesh::getEbMaxBlockSize()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::getEbMaxBlockSize()" << endl;
  }

  return m_ebMaxBlockSize;
}

int
AmrMesh::getNumberOfGhostCells() const
{
  CH_TIME("AmrMesh::getNumberOfGhostCells()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getNumberOfGhostCells()" << endl;
  }

  return m_numGhostCells;
}

int
AmrMesh::getNumberOfEbGhostCells() const
{
  CH_TIME("AmrMesh::getNumberOfEbGhostCells()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getNumberOfEbGhostCells()" << endl;
  }

  return m_numEbGhostsCells;
}

int
AmrMesh::getMinBlockSize() const
{
  CH_TIME("AmrMesh::getMinBlockSize()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMinBlockSize()" << endl;
  }

  return m_minBlockSize;
}

int
AmrMesh::getMaxBlockSize() const
{
  CH_TIME("AmrMesh::getMaxBlockSize()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMaxBlockSize()" << endl;
  }

  return m_maxBlockSize;
}

int
AmrMesh::getBrBuffer() const
{
  CH_TIME("AmrMesh::getBrBuffer()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getBrBuffer()" << endl;
  }

  return m_bufferSizeBR;
}

int
AmrMesh::getMaxEbisBoxSize() const
{
  CH_TIME("AmrMesh::getMaxEbisBoxSize()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMaxEbisBoxSize()" << endl;
  }

  return m_maxEbisBoxSize;
}

int
AmrMesh::getRefinementRatio(const int a_level1, const int a_level2) const
{
  CH_TIME("AmrMesh::getRefinementRatio(int, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getRefinementRatio(int, int)" << endl;
  }

  int coarLevel = Min(a_level1, a_level2);
  int fineLevel = Max(a_level1, a_level2);

  int ref = 1;
  for (int lvl = coarLevel; lvl < fineLevel; lvl++) {
    ref = ref * m_refinementRatios[lvl];
  }

  return ref;
}

ProblemDomain
AmrMesh::getFinestDomain() const
{
  CH_TIME("AmrMesh::getFinestDomain()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFinestDomain()" << endl;
  }

  return m_domains[m_maxEbDepth];
}

RealVect
AmrMesh::getFinestDx() const
{
  CH_TIME("AmrMesh::getFinestDx()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFinestDx()" << endl;
  }

  return m_dx[m_maxEbDepth];
}

const Vector<RealVect>&
AmrMesh::getDx() const
{
  return m_dx;
}

const Vector<int>&
AmrMesh::getRefinementRatios() const
{
  CH_TIME("AmrMesh::getRefinementRatios()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getRefinementRatios()" << endl;
  }

  return m_refinementRatios;
}

const RefCountedPtr<BaseIF>&
AmrMesh::getBaseImplicitFunction(const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getBaseImplicitFunctions()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getBaseImplicitFunctions()" << endl;
  }

  CH_assert(m_baseif.count(a_phase) > 0);
  return m_baseif.at(a_phase);
}

const Vector<ProblemDomain>&
AmrMesh::getDomains() const
{
  CH_TIME("AmrMesh::getDomains()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getDomains()" << endl;
  }

  return m_domains;
}

const Vector<DisjointBoxLayout>&
AmrMesh::getProxyGrids() const
{
  CH_TIME("AmrMesh::getProxyGrids()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getProxyGrids()" << endl;
  }

  return m_grids;
}

const Vector<DisjointBoxLayout>&
AmrMesh::getGrids(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getGrids(string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getGrids(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getGrids - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getGrids();
}

const Vector<EBISLayout>&
AmrMesh::getEBISLayout(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getEBISLayout(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getEBISLayout(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getEBISLayout(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getEBISLayout(a_phase);
}

Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
AmrMesh::getVofIterator(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getVofIterator(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getVofIterator(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getVofIterator(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getVofIterator(a_phase);
}

const Vector<RefCountedPtr<LayoutData<BaseIVFAB<FaceStencil>>>>&
AmrMesh::getCutCellFaces(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getCutCellFaces(string, phase::which_phase)");

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getCutCellFaces(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getCutCellFaces(a_phase);
}

Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
AmrMesh::getMultiCutVofIterator(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultiCutVofIterator(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultiCutVofIterator(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultiCutVofIterator(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultiCutVofIterator(a_phase);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getFaceIterator(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFaceIterator(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFaceIterator(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFaceIterator(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFaceIterator(a_phase);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getFaceIteratorNoBoundary(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFaceIteratorNoBoundary(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFaceIteratorNoBoundary(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFaceIteratorNoBoundary(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFaceIteratorNoBoundary(a_phase);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getFaceIteratorWithTangentialGhosts(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFaceIteratorWithTangentialGhosts(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFaceIteratorWithTangentialGhosts(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFaceIteratorWithTangentialGhosts(string, phase::which_phase) - could not find "
                            "realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFaceIteratorWithTangentialGhosts(a_phase);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getMultiCutFaceIterator(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultiCutFaceIterator(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultiCutFaceIterator(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultiCutFaceIterator(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultiCutFaceIterator(a_phase);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getDomainFaceIterator(const std::string&       a_realm,
                               const phase::which_phase a_phase,
                               const Side::LoHiSide     a_side) const
{
  CH_TIME("AmrMesh::getDomainFaceIterator(string, phase::which_phase, Side::LoHiSide)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getDomainFaceIterator(string, phase::which_phase, Side::LoHiSide)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::getDomainFaceIterator(string, phase::which_phase, Side::LoHiSide) - could not find realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getDomainFaceIterator(a_phase, a_side);
}

Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
AmrMesh::getDomainFaceIteratorWithTangentialGhosts(const std::string&       a_realm,
                                                   const phase::which_phase a_phase,
                                                   const Side::LoHiSide     a_side) const
{
  CH_TIME("AmrMesh::getDomainFaceIteratorWithTangentialGhosts(string, phase::which_phase, Side::LoHiSide)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getDomainFaceIteratorWithTangentialGhosts(string, phase::which_phase, Side::LoHiSide)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::getDomainFaceIteratorWithTangentialGhosts(string, phase::which_phase, Side::LoHiSide) - could not find "
            "realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getDomainFaceIteratorWithTangentialGhosts(a_phase, a_side);
}

const AMRMask&
AmrMesh::getMask(const std::string& a_mask, const int a_buffer, const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getMask(string, int, string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMask(string, int, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMask(string, int, string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMask(a_mask, a_buffer);
}

const AMRMask&
AmrMesh::getValidCells(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getValidCells(string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getValidCells(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getValidCells(string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getValidCells();
}

const Vector<RefCountedPtr<LevelTiles>>&
AmrMesh::getLevelTiles(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getLevelTiles(string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getLevelTiles(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getLevelTiles(string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getLevelTiles();
}

void
AmrMesh::registerParticleGhostMask(const std::string& a_realm, const int a_width)
{
  CH_TIME("AmrMesh::registerParticleGhostMask(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::registerParticleGhostMask(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::registerParticleGhostMask - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->registerParticleGhostMask(a_width);
}

void
AmrMesh::defineParticleGhostMask(const std::string& a_realm, const int a_width)
{
  CH_TIME("AmrMesh::defineParticleGhostMask(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::defineParticleGhostMask(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::defineParticleGhostMask - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->defineParticleGhostMask(a_width);
}

void
AmrMesh::registerParticleDeposition(const std::string&         a_realm,
                                    const DepositionType       a_depositionType,
                                    const CoarseFineDeposition a_coarseFineDeposition)
{
  CH_TIME("AmrMesh::registerParticleDeposition");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::registerParticleDeposition" << endl;
  }

  // the ratios between the levels a run can have; the list may be longer
  const int numRatios = std::min(this->getMaxDomainDepth(), static_cast<int>(m_refinementRatios.size()));

  // The particle ghost masks do not wrap around periodic boundaries.
  bool isPeriodic = false;

  for (int dir = 0; dir < SpaceDim; dir++) {
    isPeriodic = isPeriodic || m_domains[0].isPeriodic(dir);
  }

  for (int lvl = 0; lvl < numRatios; lvl++) {
    const std::vector<int> widths = EBAMRParticleMesh::getCoarseToFineMaskWidths(a_depositionType,
                                                                                 a_coarseFineDeposition,
                                                                                 m_refinementRatios[lvl]);

    if (isPeriodic && !widths.empty()) {
      MayDay::Abort("AmrMesh::registerParticleDeposition - Halo and Transition coarse-fine deposition use particle "
                    "ghost masks, which do not support periodic domains. Use Interp or HaloNGP on a periodic domain");
    }

    for (const int width : widths) {
      if (width >= m_minBlockSize) {
        const std::string
          str = "AmrMesh::registerParticleDeposition - this coarse-fine deposition needs particle ghost "
                "masks of width " +
                std::to_string(width) + " at refinement ratio " + std::to_string(m_refinementRatios[lvl]) +
                ", which must be smaller than min_block_size = " + std::to_string(m_minBlockSize);
        MayDay::Abort(str.c_str());
      }

      this->registerParticleGhostMask(a_realm, width);
    }
  }
}

const AMRParticleGhostMask&
AmrMesh::getParticleGhostMask(const std::string& a_realm, const int a_width) const
{
  CH_TIME("AmrMesh::getParticleGhostMask(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getParticleGhostMask(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getParticleGhostMask(string, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getParticleGhostMask(a_width);
}

const AMRParticleGhostMask&
AmrMesh::getParticleGhostMaskFineToCoar(const std::string& a_realm, const int a_width) const
{
  CH_TIME("AmrMesh::getParticleGhostMaskFineToCoar(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getParticleGhostMaskFineToCoar(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getParticleGhostMaskFineToCoar(string, int) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getParticleGhostMaskFineToCoar(a_width);
}

const AMRParticleGhostMask&
AmrMesh::getParticleGhostMaskCoarToFine(const std::string& a_realm, const int a_width) const
{
  CH_TIME("AmrMesh::getParticleGhostMaskCoarToFine(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getParticleGhostMaskCoarToFine(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getParticleGhostMaskCoarToFine(string, int) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getParticleGhostMaskCoarToFine(a_width);
}

const AMRParticleGhostMask&
AmrMesh::getTrivialParticleGhostMask() const
{
  CH_TIME("AmrMesh::getTrivialParticleGhostMask()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getTrivialParticleGhostMask()" << endl;
  }

  static const AMRParticleGhostMask trivial;

  return trivial;
}

const AMRMask&
AmrMesh::getParticleGhostExposure(const std::string& a_realm, const int a_width) const
{
  CH_TIME("AmrMesh::getParticleGhostExposure(string, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getParticleGhostExposure(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getParticleGhostExposure(string, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getParticleGhostExposure(a_width);
}

const Vector<RefCountedPtr<EBLevelGrid>>&
AmrMesh::getEBLevelGrid(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getEBLevelGrid(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getEBLevelGrid(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getEBLevelGrid(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getEBLevelGrid(a_phase);
}

const Vector<RefCountedPtr<EBLevelGrid>>&
AmrMesh::getEBLevelGridCoFi(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getEBLevelGridCoFi(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getEBLevelGridCoFi(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getEBLevelGridCoFi(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getEBLevelGridCoFi(a_phase);
}

const Vector<RefCountedPtr<MFLevelGrid>>&
AmrMesh::getMFLevelGrid(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getMFLevelGrid(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMFLevelGrid(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMFLevelGrid(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMFLevelGrid();
}

const Vector<RefCountedPtr<MFLevelGrid>>&
AmrMesh::getMFLevelGridCoFi(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getMFLevelGridCoFi(string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMFLevelGridCoFi(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMFLevelGridCoFi(string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMFLevelGridCoFi();
}

const Vector<Vector<RefCountedPtr<EBLevelGrid>>>&
AmrMesh::getMultigridLevelGrids(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridLevelGrids(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridLevelGrids(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridLevelGrids(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridLevelGrids(a_phase);
}

const Vector<Vector<RefCountedPtr<EBCoarAve>>>&
AmrMesh::getMultigridCoarseAverage(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridCoarseAverage(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridCoarseAverage(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridCoarseAverage(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridCoarseAverage(a_phase);
}

const Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>&
AmrMesh::getFinerVoFs(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFinerVoFs(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFinerVoFs(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFinerVoFs(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFinerVoFs(a_phase);
}

const Vector<RefCountedPtr<EBMGRestrict>>&
AmrMesh::getMultigridRestriction(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridRestriction(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridRestriction(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridRestriction(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridRestriction(a_phase);
}

const Vector<RefCountedPtr<EBMGProlong>>&
AmrMesh::getMultigridProlongation(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridProlongation(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridProlongation(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridProlongation(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridProlongation(a_phase);
}

const Vector<Vector<RefCountedPtr<EBMGRestrict>>>&
AmrMesh::getMultigridLevelRestriction(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridLevelRestriction(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridLevelRestriction(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::getMultigridLevelRestriction(string, phase::which_phase) - could not find realm '" + a_realm +
            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridLevelRestriction(a_phase);
}

const Vector<Vector<RefCountedPtr<EBMGProlong>>>&
AmrMesh::getMultigridLevelProlongation(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridLevelProlongation(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridLevelProlongation(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string
      str = "AmrMesh::getMultigridLevelProlongation(string, phase::which_phase) - could not find realm '" + a_realm +
            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridLevelProlongation(a_phase);
}

const Vector<Vector<RefCountedPtr<MFLevelGrid>>>&
AmrMesh::getMultigridMFLevelGrids(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::getMultigridMFLevelGrids(string)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridMFLevelGrids(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridMFLevelGrids(string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridMFLevelGrids();
}

const EBAMRFAB&
AmrMesh::getLevelset(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getLevelSet(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getLevelSet(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getLevelSet(string, phase::which_phase) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getLevelset(a_phase);
}

const EBAMRCellData&
AmrMesh::getRegularCells(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getRegularCells(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getRegularCells(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getRegularCells(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getRegularCells(a_phase);
}

const EBAMRCellData&
AmrMesh::getCoveredCells(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getCoveredCells(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getCoveredCells(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getCoveredCells(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getCoveredCells(a_phase);
}

const EBAMRCellData&
AmrMesh::getNotCoveredCells(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getNotCoveredCells(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getNotCoveredCells(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getNotCoveredCells(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getNotCoveredCells(a_phase);
}

const EBAMRCellData&
AmrMesh::getIrregularCells(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getIrregularCells(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getIrregularCells(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getIrregularCells(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getIrregularCells(a_phase);
}

const EBAMRCellData&
AmrMesh::getMirrorSurfaceData(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMirrorSurfaceData(string, phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::getMirrorSurfaceData(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMirrorSurfaceData(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMirrorSurfaceData(a_phase);
}

const Vector<int>&
AmrMesh::getMirrorHasCutCells(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMirrorHasCutCells(string, phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::getMirrorHasCutCells(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMirrorHasCutCells(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMirrorHasCutCells(a_phase);
}

Real
AmrMesh::getMirrorMaxJacobian() const
{
  return m_mirrorMaxJacobian;
}

Real
AmrMesh::getMirrorMinDenominator() const
{
  return m_mirrorMinDenominator;
}

EBAMRParticleMesh&
AmrMesh::getParticleMesh(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getParticleMesh(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getParticleMesh(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getParticleMesh(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getParticleMesh(a_phase);
}

EBAMRSurfaceDeposition&
AmrMesh::getSurfaceDeposition(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getSurfaceDeposition(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getSurfaceDeposition(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getSurfaceDeposition(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getSurfaceDeposition(a_phase);
}

Vector<RefCountedPtr<EBCoarAve>>&
AmrMesh::getCoarseAverage(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getCoarseAverage(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getCoarseAverage(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getCoarseAverage(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getCoarseAverage(a_phase);
}

Vector<RefCountedPtr<EBMultigridInterpolator>>&
AmrMesh::getMultigridInterpolator(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMultigridInterpolator(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMultigridInterpolator(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMultigridInterpolator(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMultigridInterpolator(a_phase);
}

Vector<RefCountedPtr<EBCoarseToFineInterp>>&
AmrMesh::getFineInterp(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFineInterp(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFineInterp(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFineInterp(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFineInterp(a_phase);
}

Vector<RefCountedPtr<EBReflux>>&
AmrMesh::getFluxRegister(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getFluxRegister(string, phase::which_phase)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getFluxRegister(string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getFluxRegister(string, phase::which_phase) - could not find realm '" + a_realm +
                            "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getFluxRegister(a_phase);
}

const RefCountedPtr<EBStateRedistribution>&
AmrMesh::getStateRedistribution(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getStateRedistribution");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getStateRedistribution" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getStateRedistribution(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getStateRedistribution(a_phase);
}

Vector<RefCountedPtr<EBMassRedistribution>>&
AmrMesh::getMassRedistributionOp(const std::string& a_realm, const phase::which_phase a_phase) const
{
  CH_TIME("AmrMesh::getMassRedistributionOp");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getMassRedistributionOp" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getMassRedistributionOp(string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms[a_realm]->getMassRedistributionOp(a_phase);
}

void
AmrMesh::redistributeMass(EBAMRCellData&           a_phi,
                          const EBAMRIVData&       a_deltaM,
                          const std::string&       a_realm,
                          const phase::which_phase a_phase) const noexcept
{
  CH_TIME("AmrMesh::redistributeMass");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::redistributeMass" << endl;
  }

  CH_assert(a_phi.getRealm() == a_realm);
  CH_assert(a_deltaM.getRealm() == a_realm);
  CH_assert(a_phi.size() == m_finestLevel + 1);
  CH_assert(a_deltaM.size() == m_finestLevel + 1);

  const Vector<RefCountedPtr<EBMassRedistribution>>& redistOps = this->getMassRedistributionOp(a_realm, a_phase);

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    const Real     scale     = 1.0;
    const Interval variables = Interval(0, 0);
    const bool     hasCoar   = lvl > 0;
    const bool     hasFine   = lvl < m_finestLevel;

    CH_assert(a_phi[lvl]->nComp() == 1);
    CH_assert(a_deltaM[lvl]->nComp() == 1);

    if (hasCoar) {
      redistOps[lvl]->redistributeCoar(*a_phi[lvl - 1], *a_deltaM[lvl], scale, variables);
    }

    redistOps[lvl]->redistributeLevel(*a_phi[lvl], *a_deltaM[lvl], scale, variables);

    if (hasFine) {
      redistOps[lvl]->redistributeFine(*a_phi[lvl + 1], *a_deltaM[lvl], scale, variables);
    }
  }
}

#ifdef CH_USE_PETSC
const RefCountedPtr<PetscGrid>&
AmrMesh::getPetscGrid(const std::string& a_realm) const noexcept
{
  CH_TIME("AmrMesh::nonConservativeDivergence(AMR)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::nonConservativeDivergence(AMR)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::getPetscGrid - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  return m_realms.at(a_realm)->getPetscGrid();
}
#endif

void
AmrMesh::nonConservativeDivergence(EBAMRIVData&              a_nonConsDivF,
                                   const EBAMRCellData&      a_kappaDivF,
                                   const std::string&        a_realm,
                                   const phase::which_phase& a_phase) const noexcept
{
  CH_TIME("AmrMesh::nonConservativeDivergence(AMR)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::nonConservativeDivergence(AMR)" << endl;
  }

  if (!(this->queryRealm(a_realm))) {
    const std::string str = "AmrMesh::nonConservativeDivergence(amr) - could not find realm '" + a_realm + "'";

    MayDay::Abort(str.c_str());
  }

  for (int lvl = 0; lvl <= m_finestLevel; lvl++) {
    this->nonConservativeDivergence(*a_nonConsDivF[lvl], *a_kappaDivF[lvl], lvl, a_realm, a_phase);
  }
}

void
AmrMesh::nonConservativeDivergence(LevelData<BaseIVFAB<Real>>& a_nonConsDivF,
                                   const LevelData<EBCellFAB>& a_kappaDivF,
                                   const int&                  a_level,
                                   const std::string&          a_realm,
                                   const phase::which_phase&   a_phase) const noexcept
{
  CH_TIME("AmrMesh::nonConservativeDivergence(level)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::nonConservativeDivergence(level)" << endl;
  }

  const auto& nonConsDiv = m_realms[a_realm]->getNonConservativeDivergence(a_phase)[a_level];

  nonConsDiv->nonConservativeDivergence(a_nonConsDivF, a_kappaDivF);
}

bool
AmrMesh::queryRealm(const std::string& a_realm) const
{
  CH_TIME("AmrMesh::queryRealm(string)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::queryRealm(string)" << endl;
  }

  bool ret = true;

  if (m_realms.find(a_realm) == m_realms.end()) {
    ret = false;
  }

  return ret;
}

bool
AmrMesh::getEbCf() const
{
  CH_TIME("AmrMesh::getEbCf()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::getEbCf()" << endl;
  }

  return true;
}

void
AmrMesh::registerRealm(const std::string& a_realm)
{
  CH_TIME("AmrMesh::registerRealm(string)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::registerRealm(string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    m_realms.emplace(a_realm, RefCountedPtr<Realm>(new Realm()));
  }
}

void
AmrMesh::registerOperator(const std::string& a_operator, const std::string& a_realm, const phase::which_phase a_phase)
{
  CH_TIME("AmrMesh::registerOperator(string, string, phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::registerOperator(string, string, phase::which_phase)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::registerOperator(string, string, phase::which_phase) - could not find realm '" +
                            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->registerOperator(a_operator, a_phase);
}

void
AmrMesh::registerMultigrid(const std::string& a_realm, const int a_minCellsBottom)
{
  CH_TIME("AmrMesh::registerMultigrid(string, int)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::registerMultigrid(string, int)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::registerMultigrid(string, int) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->registerMultigrid(a_minCellsBottom);
}

void
AmrMesh::registerMask(const std::string& a_mask, const int a_buffer, const std::string& a_realm)
{
  CH_TIME("AmrMesh::registerMask(string, int, string)");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::registerMask(string, int, string)" << endl;
  }

  if (!this->queryRealm(a_realm)) {
    const std::string str = "AmrMesh::registerMask(string, int, string) - could not find realm '" + a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  m_realms[a_realm]->registerMask(a_mask, a_buffer);
}

void
AmrMesh::defineRealms()
{
  CH_TIME("AmrMesh::defineRealms()");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::defineRealms()" << endl;
  }

  for (auto& r : m_realms) {
    r.second->define(m_grids,
                     m_domains,
                     m_refinementRatios,
                     m_dx,
                     m_probLo,
                     m_finestLevel,
                     m_minBlockSize,
                     m_maxBlockSize,
                     m_numEbGhostsCells,
                     m_numGhostCells,
                     m_numLsfGhostCells,
                     m_srdOrder,
                     m_srdTargetVolFrac,
                     m_multigridInterpOrder,
                     m_multigridInterpRadius,
                     m_multigridInterpWeight,
                     m_mirrorBandRadius,
                     m_mirrorConditionTolerance,
                     m_mirrorCreaseTolerance,
                     m_cellCentroidInterpolationType,
                     m_ebCentroidInterpolationType,
                     m_baseif,
                     m_multifluidIndexSpace);
  }
}

void
AmrMesh::regridRealm(const std::string&         a_realm,
                     const Vector<Vector<int>>& a_procs,
                     const Vector<Vector<Box>>& a_boxes,
                     const int                  a_lmin)
{
  CH_TIME("AmrMesh::regridRealm(string, Vector<Vector<int> >, Vector<Vector<Box> >, int)");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::regridRealm(string, Vector<Vector<int> >, Vector<Vector<Box> >, int)" << endl;
  }

  // TLDR: This function does a base-regrid of a realm, using the specified input processor IDs and boxes.

  if (!this->queryRealm(a_realm)) {
    std::string
      str = "AmrMesh::regridRealm(string, Vector<Vector<int> >, Vector<Vector<Box> >, int) - could not find realm '" +
            a_realm + "'";
    MayDay::Abort(str.c_str());
  }

  // Make the dbl
  Vector<DisjointBoxLayout> grids(1 + m_finestLevel);

  // Levels that didn't change.
  for (int lvl = 0; lvl < a_lmin; lvl++) {
    grids[lvl] = this->getGrids(a_realm)[lvl];
  }

  // Levels that did change.
  for (int lvl = a_lmin; lvl <= m_finestLevel; lvl++) {
    grids[lvl] = DisjointBoxLayout();
    grids[lvl].define(a_boxes[lvl], a_procs[lvl], m_domains[lvl]);
    grids[lvl].close();
  }

  m_realms[a_realm]->define(grids,
                            m_domains,
                            m_refinementRatios,
                            m_dx,
                            m_probLo,
                            m_finestLevel,
                            m_minBlockSize,
                            m_maxBlockSize,
                            m_numEbGhostsCells,
                            m_numGhostCells,
                            m_numLsfGhostCells,
                            m_srdOrder,
                            m_srdTargetVolFrac,
                            m_multigridInterpOrder,
                            m_multigridInterpRadius,
                            m_multigridInterpWeight,
                            m_mirrorBandRadius,
                            m_mirrorConditionTolerance,
                            m_mirrorCreaseTolerance,
                            m_cellCentroidInterpolationType,
                            m_ebCentroidInterpolationType,
                            m_baseif,
                            m_multifluidIndexSpace);

  m_realms[a_realm]->regridBase(a_lmin);
}

std::vector<std::string>
AmrMesh::getRealms() const
{
  CH_TIME("AmrMesh::getRealms()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getRealms()" << endl;
  }

  std::vector<std::string> Realms;

  Realms.reserve(m_realms.size());
  for (const auto& r : m_realms) {
    Realms.push_back(r.first);
  }

  return Realms;
}

BoxSorting
AmrMesh::getBoxSorting() const
{
  CH_TIME("AmrMesh::getBoxSorting()");
  if (m_verbosity > 1) {
    pout() << "AmrMesh::getBoxSorting()" << endl;
  }

  return m_boxSort;
}

void
AmrMesh::assertRealm(const std::string& a_realm, const std::string& a_caller) const
{
  if (!(this->queryRealm(a_realm))) {
    const std::string err = a_caller + " -- could not find realm '" + a_realm + "'";

    MayDay::Abort(err.c_str());
  }
}

Scratch<LevelData<EBCellFAB>>
AmrMesh::fetchLevelScratch(const std::string&       a_realm,
                           const phase::which_phase a_phase,
                           const int                a_level,
                           const int                a_nComp,
                           const int                a_ghost) const
{
  CH_TIME("AmrMesh::fetchLevelScratch");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::fetchLevelScratch" << endl;
  }

  if (a_level < 0 || a_level > m_finestLevel) {
    const std::string err = "AmrMesh::fetchLevelScratch -- level " + std::to_string(a_level) + " is not in [0, " +
                            std::to_string(m_finestLevel) + "]";

    MayDay::Abort(err.c_str());
  }

  auto build = [this, &a_realm, a_phase, a_level, a_nComp, a_ghost]() -> std::unique_ptr<LevelData<EBCellFAB>> {
    std::unique_ptr<LevelData<EBCellFAB>> data(new LevelData<EBCellFAB>());

    this->allocate(*data, a_realm, a_phase, a_level, a_nComp, a_ghost);

    return data;
  };

  return this->fetchFromPool<LevelData<EBCellFAB>>(a_realm,
                                                   a_phase,
                                                   a_level,
                                                   a_nComp,
                                                   a_ghost,
                                                   build,
                                                   "AmrMesh::fetchLevelScratch");
}

void
AmrMesh::assertScratchReturned() const
{
  CH_TIME("AmrMesh::assertScratchReturned");
  if (m_verbosity > 5) {
    pout() << "AmrMesh::assertScratchReturned" << endl;
  }

  bool allReturned = true;

  for (const auto& r : m_realms) {
    allReturned = allReturned && r.second->getScratchPool().allReturned();
  }

  if (!allReturned) {
    std::ostringstream os;

    os << "AmrMesh::assertScratchReturned -- temporaries are still in use:\n";

    for (const auto& r : m_realms) {
      os << " realm '" << r.first << "':\n";

      r.second->getScratchPool().report(os, "  ");
    }

    MayDay::Abort(os.str().c_str());
  }
}

#include <CD_NamespaceFooter.H>
