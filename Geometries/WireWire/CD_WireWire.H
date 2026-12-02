/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_WireWire.H
 * @brief  Declaration of a Wire-wire geometry
 * @author Robert Marskar
 */

#ifndef CD_WIREWIRE_H
#define CD_WIREWIRE_H

// Std includes
#include <optional>
#include <utility>

// Chombo includes
#include <ParmParse.H>

// Our includes
#include <CD_ComputationalGeometry.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief This is a class that defines a wire-wire geometry
 */
class WireWire : public ComputationalGeometry
{
public:
  /**
   * @brief Constructor
   */
  WireWire();

  /**
   * @brief Destructor
   */
  virtual ~WireWire();

protected:
  /**
   * @brief Add another cylinder electrode.
   * @param[in] a_pp Parameter parser object for the wire.
   * @return Pair of expression and potential for the electrode, or nothing if the electrode radius is not positive.
   */
  virtual std::optional<std::pair<EBGeometry::Expr<Real>, Real>>
  addElectrode(ParmParse& a_pp);

  /**
   * @brief Add another cylinder dielectric.
   * @param[in] a_pp Parameter parser object for the wire.
   * @return Expression for the dielectric cylinder, or nothing if it is not wider than the electrode.
   */
  virtual std::optional<EBGeometry::Expr<Real>>
  addDielectric(ParmParse& a_pp);
};

#include <CD_NamespaceFooter.H>

#endif
