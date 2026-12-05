/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MFHelmholtzOpFactory.H
 * @brief  Declaration of a factory class for making multifluid Helmholtz operators for multigrid.
 * @author Robert Marskar
 */

#ifndef CD_MFHELMHOLTZOPFACTORY_H
#define CD_MFHELMHOLTZOPFACTORY_H

// Chombo includes
#include <MFCellFAB.H>
#include <MFFluxFAB.H>

// Our includes
#include <CD_MultiFluidIndexSpace.H>
#include <CD_Location.H>
#include <CD_EBAMRData.H>
#include <CD_MFHelmholtzOp.H>
#include <CD_MFCoarAve.H>
#include <CD_MFReflux.H>
#include <CD_MFMultigridInterpolator.H>
#include <CD_MFLevelGrid.H>
#include <CD_MFBaseIVFAB.H>
#include <CD_MFHelmholtzEBBCFactory.H>
#include <CD_MFHelmholtzJumpBCFactory.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Factory class for making MFHelmholtzOp.
 * @note This factory is designed for coupling EBHelmholtzOps across EBIS levels
 * @note This factory is designed without time-dependence in BCs. Time-dependent BCs are still doable by letting the
 * boundary condition classes carry a reference to an externally updated time. If you need new coefficients you will
 * have to set up multigrid again.
 */
class MFHelmholtzOpFactory : public AMRLevelOpFactory<LevelData<MFCellFAB>>
{
public:
  // Various alias for cutting down on typing.

  /**
   * @brief alias type alias.
   */
  using MFIS = RefCountedPtr<MultiFluidIndexSpace>;

  /**
   * @brief alias type alias.
   */
  using AmrLevelGrids = Vector<MFLevelGrid>;

  /**
   * @brief alias type alias.
   */
  using AmrInterpolators = Vector<MFMultigridInterpolator>;

  /**
   * @brief alias type alias.
   */
  using AmrFluxRegisters = Vector<MFReflux>;

  /**
   * @brief alias type alias.
   */
  using AmrCoarseners = Vector<MFCoarAve>;

  /**
   * @brief Restriction operators of one level pair, one per phase.
   */
  using PhaseRestrictions = Vector<RefCountedPtr<EBMGRestrict>>;

  /**
   * @brief Prolongation operators of one level pair, one per phase.
   */
  using PhaseProlongations = Vector<RefCountedPtr<EBMGProlong>>;

  /**
   * @brief alias type alias.
   */
  using AmrResolutions = Vector<RealVect>;

  /**
   * @brief alias type alias.
   */
  using AmrRefRatios = Vector<int>;

  /**
   * @brief alias type alias.
   */
  using AmrMask = Vector<RefCountedPtr<LevelData<BaseFab<bool>>>>;

  /**
   * @brief alias type alias.
   */
  using AmrCellData = Vector<RefCountedPtr<LevelData<MFCellFAB>>>;

  /**
   * @brief alias type alias.
   */
  using AmrFluxData = Vector<RefCountedPtr<LevelData<MFFluxFAB>>>;

  /**
   * @brief alias type alias.
   */
  using AmrIrreData = Vector<RefCountedPtr<LevelData<MFBaseIVFAB>>>;

  /**
   * @brief alias type alias.
   */
  using DomainBCFactory = RefCountedPtr<MFHelmholtzDomainBCFactory>;

  /**
   * @brief alias type alias.
   */
  using EBBCFactory = RefCountedPtr<MFHelmholtzEBBCFactory>;

  /**
   * @brief alias type alias.
   */
  using JumpBCFactory = RefCountedPtr<MFHelmholtzJumpBCFactory>;

  /**
   * @brief Smoother type alias.
   */
  using Smoother = MFHelmholtzOp::Smoother;

  /**
   * @brief Disallowed constructor
   */
  MFHelmholtzOpFactory() = delete;

  /**
   * @brief Disallowed constructor
   */
  MFHelmholtzOpFactory(const MFHelmholtzOpFactory& a_otherFactory) = delete;

  /**
   * @brief Full constructor
   * @param[in] a_mfis             Multi-fluid index space
   * @param[in] a_dataLocation     Assumed data centering
   * @param[in] a_alpha            alpha-coefficient in Helmholtz operator.
   * @param[in] a_beta             beta-coefficient in Helmholtz operator.
   * @param[in] a_probLo           Lower-left corner of domain
   * @param[in] a_validCells       Valid grid cells
   * @param[in] a_amrInterpolators Interpolator objects between AMR levels.
   * @param[in] a_amrCoarseners    Conservative coarseners between AMR levels.
   * @param[in] a_amrFluxRegisters Flux registers between AMR levels.
   * @param[in] a_amrResolutions   Grid resolutions for AMR levels.
   * @param[in] a_amrAcoef         A-coefficient in Helmholtz operator.
   * @param[in] a_amrBcoef         B-coefficient in Helmholtz operator.
   * @param[in] a_amrBcoefIrreg    B-coefficient in Helmholtz operator. This one is defined on EB faces.
   * @param[in] a_ghostPhi         Number of ghost cells in solution vector.
   * @param[in] a_ghostRhs         Number of ghost cells in right-hand side.
   * @param[in] a_jumpOrder        Stencil order in multiphase cells
   * @param[in] a_jumpWeight       Equation weighting in multiphase cells
   * @param[in] a_preCondSmooth    Number of smoothings in the preconditioner
   * @param[in] a_relaxFactor      Relaxation factor
   * @param[in] a_mgLevelGrids     Multigrid levels under each AMR level, as built by the realm (see
   * Realm::getMultigridMFLevelGrids). The factory uses the entries that are not coarser than a_bottomDomain.
   * @param[in] a_mgRestrictions  Restriction between consecutive multigrid levels, entry [lvl][k][phase], as built by
   * the realm and assembled per phase (see AmrMesh::getMultigridLevelRestriction).
   * @param[in] a_mgProlongations Prolongation between consecutive multigrid levels, entry [lvl][k][phase], as built by
   * the realm and assembled per phase (see AmrMesh::getMultigridLevelProlongation).
   * @param[in] a_mgCoarseners     Coarse averaging between consecutive multigrid levels, as built by the realm (see
   * Realm::getMultigridCoarseAverage).
   * @param[in] a_amrLevelGridsCoFi Coarsened grids between AMR levels. Entry lvl is AMR level lvl+1 coarsened to AMR
   * level lvl (see Realm::getMFLevelGridCoFi).
   * @param[in] a_amrRestrictions Restriction between AMR levels, entry [lvl][phase]. Entry lvl restricts AMR level lvl
   * onto a_amrLevelGridsCoFi[lvl-1] (see PhaseRealm::getMultigridRestriction).
   * @param[in] a_amrProlongations Prolongation between AMR levels, entry [lvl][phase]. Entry lvl prolongs from AMR
   * level lvl-1 onto AMR level lvl (see PhaseRealm::getMultigridProlongation).
   * @param[in] a_bottomDomain     Coarsest domain on which we run multigrid. Must be a coarsening of the AMR problem
   * domains.
   * @param[in] a_refluxFree       If true, use the reflux-free AMR operator (skips coarse-fine flux refluxing)
   * @param[in] a_amrLevelGrids Amr level grids
   * @param[in] a_amrRefRatios Amr ref ratios
   * @param[in] a_domainBcFactory Domain bc factory
   * @param[in] a_ebBcFactory Eb bc factory
   * @param[in] a_jumpBcFactory Jump bc factory
   * @param[in] a_smoother Smoother
   * @param[in] a_chebyOrder Chebyshev polynomial degree (only used when a_smoother is Smoother::Chebyshev)
   * @param[in] a_chebyEigRatio Chebyshev eigenvalue ratio lambda_max/lambda_min (only used when a_smoother is
   * Smoother::Chebyshev)
   * @param[in] a_rasInnerSweeps Number of inner frozen-ghost sweeps per restricted-additive-Schwarz iteration (only
   * used when a_smoother is Smoother::RestrictedAdditiveSchwarz)
   */
  MFHelmholtzOpFactory(const MFIS&                               a_mfis,
                       const Location::Cell                      a_dataLocation,
                       const Real&                               a_alpha,
                       const Real&                               a_beta,
                       const RealVect&                           a_probLo,
                       const AmrLevelGrids&                      a_amrLevelGrids,
                       const AmrMask&                            a_validCells,
                       const AmrInterpolators&                   a_amrInterpolators,
                       const AmrFluxRegisters&                   a_amrFluxRegisters,
                       const AmrCoarseners&                      a_amrCoarseners,
                       const AmrRefRatios&                       a_amrRefRatios,
                       const AmrResolutions&                     a_amrResolutions,
                       const AmrCellData&                        a_amrAcoef,
                       const AmrFluxData&                        a_amrBcoef,
                       const AmrIrreData&                        a_amrBcoefIrreg,
                       const DomainBCFactory&                    a_domainBcFactory,
                       const EBBCFactory&                        a_ebBcFactory,
                       const JumpBCFactory&                      a_jumpBcFactory,
                       const IntVect&                            a_ghostPhi,
                       const IntVect&                            a_ghostRhs,
                       const Smoother&                           a_smoother,
                       const Real&                               a_relaxFactor,
                       const int&                                a_chebyOrder,
                       const Real&                               a_chebyEigRatio,
                       const int&                                a_rasInnerSweeps,
                       const int&                                a_jumpOrder,
                       const int&                                a_jumpWeight,
                       const int&                                a_preCondSmooth,
                       const Vector<AmrLevelGrids>&              a_mgLevelGrids,
                       const Vector<Vector<PhaseRestrictions>>&  a_mgRestrictions,
                       const Vector<Vector<PhaseProlongations>>& a_mgProlongations,
                       const Vector<AmrCoarseners>&              a_mgCoarseners,
                       const AmrLevelGrids&                      a_amrLevelGridsCoFi,
                       const Vector<PhaseRestrictions>&          a_amrRestrictions,
                       const Vector<PhaseProlongations>&         a_amrProlongations,
                       const ProblemDomain&                      a_bottomDomain,
                       const bool                                a_refluxFree);

  /**
   * @brief Destructor. Does nothing.
   */
  virtual ~MFHelmholtzOpFactory();

  /**
   * @brief Set jump condition. This is passed to the operators by reference.
   * @param[in] a_sigma Jump (must be defined on gas phase)
   * @param[in] a_scale Scaling factor
   */
  void
  setJump(const EBAMRIVData& a_sigma, const Real& a_scale);

  /**
   * @param[in] a_sigma Jump
   * @param[in] a_scale Scaling factor
   */
  void
  setJump(const Real& a_sigma, const Real& a_scale);

  /**
   * @brief Get the BC jump factor.
   * @return Sigma
   */
  const EBAMRIVData&
  getSigma() const;

  /**
   * @brief Go through all MG levels and coarsen the coefficients from the finer levels
   */
  void
  coarsenCoefficientsMG();

  /**
   * @brief Replace the coefficients on the AMR levels.
   * @details The factory and the multigrid levels then use the new coefficients. The first multigrid level of each AMR
   * level shares the AMR-level coefficients, so coarsenCoefficientsMG coarsens from the new ones. The operators that
   * are already defined are not updated; set their coefficients with MFHelmholtzOp::setAcoAndBco.
   * @param[in] a_Acoef      A-coefficient on each AMR level.
   * @param[in] a_Bcoef      B-coefficient on each AMR level.
   * @param[in] a_BcoefIrreg B-coefficient on the EB, on each AMR level.
   */
  void
  setAmrCoefficients(const AmrCellData& a_Acoef, const AmrFluxData& a_Bcoef, const AmrIrreData& a_BcoefIrreg);

  /**
   * @brief Create multigrid operator
   * @param[in] a_fineDomain      Domain
   * @param[in] a_depth           Depth. This specifies that the operator will be created at depth coarsen(a_fineDomain,
   * 2^a_depth);
   * @param[in] a_homogeneousOnly If true, only homogeneous boundary conditions will be needed.
   * @return Return value
   */
  MFHelmholtzOp*
  MGnewOp(const ProblemDomain& a_fineDomain, int a_depth, bool a_homogeneousOnly = true) override final;

  /**
   * @brief Create AMR operator for specified domain
   * @param[in] a_domain Domain
   * @return Return value
   */
  MFHelmholtzOp*
  AMRnewOp(const ProblemDomain& a_domain) override final;

  /**
   * @brief Get refinement ratio to next finest level.
   * @note Returns -1 when there are no finer levels.
   * @return Return value
   * @param[in] a_domain Domain
   */
  int
  refToFiner(const ProblemDomain& a_domain) const override final;

protected:
  /**
   * @brief Component that this operator solves for
   */
  static constexpr int m_comp = 0;

  /**
   * @brief Number of components that this operator solves for.
   */
  static constexpr int m_nComp = 1;

  /**
   * @brief Main phase
   */
  static constexpr int m_mainPhase = 0;

  /**
   * @brief Index space
   */
  MFIS m_mfis;

  /**
   * @brief Data centering
   */
  Location::Cell m_dataLocation;

  /**
   * @brief Smoother
   */
  Smoother m_smoother;

  /**
   * @brief Chebyshev polynomial degree (only used when m_smoother is Smoother::Chebyshev)
   */
  int m_chebyOrder;

  /**
   * @brief Chebyshev eigenvalue ratio lambda_max/lambda_min (only used when m_smoother is Smoother::Chebyshev)
   */
  Real m_chebyEigRatio;

  /**
   * @brief Number of inner frozen-ghost sweeps per restricted-additive-Schwarz iteration (only used when m_smoother is
   * Smoother::RestrictedAdditiveSchwarz)
   */
  int m_rasInnerSweeps;

  /**
   * @brief Number of AMR levels
   */
  int m_numAmrLevels;

  /**
   * @brief Number of smoothings in the preconditioner. Passed directly to the operators.
   */
  int m_numPreCondSmooth;

  /**
   * @brief Number of ghost cells that are used. Need because of Chombo prolongation objects.
   */
  IntVect m_ghostPhi;

  /**
   * @brief Number of ghost cells that are used. Need because of Chombo prolongation objects.
   */
  IntVect m_ghostRhs;

  /**
   * @brief Operator alpha
   */
  Real m_alpha;

  /**
   * @brief Operator beta
   */
  Real m_beta;

  /**
   * @brief Relaxation factor
   */
  Real m_relaxFactor;

  /**
   * @brief Use reflux-free AMR operator
   */
  bool m_refluxFree;

  /**
   * @brief Lower-left corner of computational domain
   */
  RealVect m_probLo;

  /**
   * @brief AMR grids
   */
  AmrLevelGrids m_amrLevelGrids;

  /**
   * @brief Valid cells
   */
  AmrMask m_validCells;

  /**
   * @brief Multigrid interpolators
   */
  AmrInterpolators m_amrInterpolators;

  /**
   * @brief Flux registers
   */
  AmrFluxRegisters m_amrFluxRegisters;

  /**
   * @brief Data coarseners
   */
  AmrCoarseners m_amrCoarseners;

  /**
   * @brief Restriction between AMR levels, entry [lvl][phase]. Entry lvl restricts AMR level lvl onto
   * m_amrLevelGridsCoFi[lvl-1].
   */
  Vector<PhaseRestrictions> m_amrRestrictions;

  /**
   * @brief Prolongation between AMR levels, entry [lvl][phase]. Entry lvl prolongs from AMR level lvl-1 onto AMR level
   * lvl.
   */
  Vector<PhaseProlongations> m_amrProlongations;

  /**
   * @brief Refinement ratios
   */
  AmrRefRatios m_amrRefRatios;

  /**
   * @brief Grid resolutions
   */
  AmrResolutions m_amrResolutions;

  /**
   * @brief Operator A-coefficient
   */
  AmrCellData m_amrAcoef;

  /**
   * @brief Operator B-coefficient
   */
  AmrFluxData m_amrBcoef;

  /**
   * @brief Operator B-coefficient
   */
  AmrIrreData m_amrBcoefIrreg;

  /**
   * @brief Domain BC factory
   */
  DomainBCFactory m_domainBcFactory;

  /**
   * @brief EB BC factory
   */
  EBBCFactory m_ebBcFactory;

  /**
   * @brief Jump BC factory
   */
  JumpBCFactory m_jumpBcFactory;

  /**
   * @brief Jump on multiphase cells.
   */
  EBAMRIVData m_amrJump;

  /**
   * @brief Coarsest level where we run multigrid
   */
  ProblemDomain m_bottomDomain;

  /**
   * @brief Coarsened grids between AMR levels. Entry lvl is AMR level lvl+1 coarsened to AMR level lvl.
   */
  AmrLevelGrids m_amrLevelGridsCoFi;

  /**
   * @brief Stencil order in jump cells
   */
  int m_jumpOrder;

  /**
   * @brief Weighting for least squares reconstruction in jump cells
   */
  int m_jumpWeight;

  /**
   * @brief For checking if an AMR level has multigrid levels
   */
  std::vector<bool> m_hasMgLevels;

  /**
   * @brief Deeper grids. Always weird to write this but e.g. m_mgLevelGrids[0] corresponds to the the multigrid levels
   * below amr level 0.
   */
  Vector<AmrLevelGrids> m_mgLevelGrids;

  /**
   * @brief A-coefficient on deeper grids. Always weird to write this but e.g. m_mgLevelGrids[0] corresponds to the the
   * multigrid levels below amr level 0.
   */
  Vector<AmrCellData> m_mgAcoef;

  /**
   * @brief B-coefficient on deeper grids. Always weird to write this but e.g. m_mgLevelGrids[0] corresponds to the the
   * multigrid levels below amr level 0.
   */
  Vector<AmrFluxData> m_mgBcoef;

  /**
   * @brief B-coefficient on deeper grids. Always weird to write this but e.g. m_mgLevelGrids[0] corresponds to the the
   * multigrid levels below amr level 0.
   */
  Vector<AmrIrreData> m_mgBcoefIrreg;

  /**
   * @brief Jump coefficient on deeper grids
   */
  Vector<EBAMRIVData> m_mgJump;

  /**
   * @brief Coarse averaging between consecutive multigrid levels. m_mgCoarseners[lvl][k] averages from
   * m_mgLevelGrids[lvl][k] onto m_mgLevelGrids[lvl][k+1].
   */
  Vector<AmrCoarseners> m_mgCoarseners;

  /**
   * @brief Restriction between consecutive multigrid levels, entry [lvl][k][phase]. Restricts from
   * m_mgLevelGrids[lvl][k] onto m_mgLevelGrids[lvl][k+1].
   */
  Vector<Vector<PhaseRestrictions>> m_mgRestrictions;

  /**
   * @brief Prolongation between consecutive multigrid levels, entry [lvl][k][phase]. Prolongs from
   * m_mgLevelGrids[lvl][k+1] onto m_mgLevelGrids[lvl][k].
   */
  Vector<Vector<PhaseProlongations>> m_mgProlongations;

  /**
   * @brief Define the multigrid levels for this operator factory, and the coefficients on them.
   * @details Takes the entries of the realm's multigrid levels that are not coarser than the bottom domain.
   * @param[in] a_mgLevelGrids    Multigrid levels under each AMR level, as built by the realm.
   * @param[in] a_mgRestrictions  Restriction between consecutive multigrid levels, as built by the realm.
   * @param[in] a_mgProlongations Prolongation between consecutive multigrid levels, as built by the realm.
   * @param[in] a_mgCoarseners    Coarse averaging between consecutive multigrid levels, as built by the realm.
   */
  void
  defineMultigridLevels(const Vector<AmrLevelGrids>&              a_mgLevelGrids,
                        const Vector<Vector<PhaseRestrictions>>&  a_mgRestrictions,
                        const Vector<Vector<PhaseProlongations>>& a_mgProlongations,
                        const Vector<AmrCoarseners>&              a_mgCoarseners);

  /**
   * @brief Define jump data
   */
  void
  defineJump();

  /**
   * @brief Check if a domain is coarser than the other
   * @param[in] a_domainOne The first domain
   * @param[in] B           The second domain
   * @return Returns true of a_domainOne has fewer grid points than B
   */
  static bool
  isCoarser(const ProblemDomain& a_domainOne, const ProblemDomain& B);

  /**
   * @brief Check if a domain is finer than the other
   * @param[in] a_domainOne The first domain
   * @param[in] B           The second domain
   * @return Returns true of a_domainOne has more grid points than B
   */
  static bool
  isFiner(const ProblemDomain& a_domainOne, const ProblemDomain& B);

  /**
   * @brief Find level corresponding to amr level
   * @param[in] a_domain Problem domain.
   * @return Depth in m_amrLevelGrids corresponding to a_domain.
   * @note Run-time error if no level was found.
   */
  int
  findAmrLevel(const ProblemDomain& a_domain) const;
};

#include <CD_NamespaceFooter.H>

#endif
