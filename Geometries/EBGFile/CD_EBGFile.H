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

// Chombo includes
#include <BaseIF.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_ComputationalGeometry.H>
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
};

#include <CD_NamespaceFooter.H>

#endif
