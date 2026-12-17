/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGFile.H
 * @brief  Geometry read from an EBGeometry .ebg file.
 * @author Robert Marskar
 */

#ifndef CD_EBGFILE_H
#define CD_EBGFILE_H

// Std includes
#include <optional>
#include <vector>

// Chombo includes
#include <BaseIF.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_ComputationalGeometry.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Geometry read from an EBGeometry .ebg file.
 * @details The file's object must be an overlay whose regions each have a material with a "kind": "electrode",
 * "dielectric" or "gas". Each electrode and dielectric region becomes an electrode or a dielectric whose implicit
 * function is the region's own, so that a region written on top of another covers it. Electrodes and dielectrics are
 * numbered in the order their regions are written. Gas regions are skipped; the gas phase is everything outside the
 * electrode and dielectric regions. The phase functions are those of the electrode and dielectric regions, and of the
 * dielectric regions, each taken as one solid, so that two regions in contact do not put a boundary between them. The
 * file is 3D; 2D simulations slice it through z = 0. The run stops on any error in the file, with the file, line and
 * column where they are known.
 */
class EBGFile : public ComputationalGeometry
{
public:
  /**
   * @brief Constructor. Reads the file named by EBGFile.file and builds the electrodes and dielectrics.
   * @details Each param of the file can be set with EBGFile.param.\<name\>, written as in the file. A name the file
   * does not define stops the run. ParmParse reads the value first, so it may not hold double quotes, an '=' or a
   * leading '-name'.
   */
  EBGFile();

  /**
   * @brief Destructor.
   */
  virtual ~EBGFile();

  /**
   * @brief Get the depth that geometric tags may refine to in a cell.
   * @details The smaller of the tag boxes' depth (see ComputationalGeometry::getMaxGeometricTagDepth()) and the
   * limits of the file's refinement domain. The cell center and each of the cell's corners is mapped to the surface
   * closest to it within the region it is in, and that surface to its group of the refinement domain. The cell takes
   * the smallest max_refine among those groups; a surface in no group sets no limit, and neither does a file without
   * a refinement domain.
   * @param[in] a_cellCenter Cell center in physical space.
   * @param[in] a_dx         Cell size.
   * @return The number of levels geometric tags may refine to in the cell.
   */
  virtual int
  getMaxGeometricTagDepth(const RealVect& a_cellCenter, const RealVect& a_dx) const override;

protected:
  /**
   * @brief Set the phase functions built from the file, and freeze the pool.
   */
  virtual void
  buildImplicitFunctions() override;

  /**
   * @brief Gas-phase function: outside the electrode and dielectric regions taken as one solid.
   */
  RefCountedPtr<BaseIF> m_gasFunction;

  /**
   * @brief Solid-phase function: inside the dielectric regions taken as one solid. Null without dielectrics.
   */
  RefCountedPtr<BaseIF> m_solidFunction;

  /**
   * @brief The file's refinement domain, which maps a surface to its surface group. Empty when the file has none.
   */
  std::optional<EBGeometry::Domain<Real, EBGeometry::TapeFeature::Weld>> m_refinement;

  /**
   * @brief The max_refine of each surface group of the refinement domain.
   */
  std::vector<int> m_maxRefine;
};

#include <CD_NamespaceFooter.H>

#endif
