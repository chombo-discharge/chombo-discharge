/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGeometryIF.H
 * @brief  Binding of EBGeometry signed distance functions to Chombo objects.
 * @author Robert marskar
 */

#ifndef CD_EBGEOMETRYIF_H
#define CD_EBGEOMETRYIF_H

// Std includes
#include <memory>

// Chombo includes
#include <BaseIF.H>

// EBGeometry includes
#include <EBGeometry.hpp>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Binding of an EBGeometry expression to Chombo's implicit functions.
 * @details The expression is compiled into a tape in the pool given to the constructor. Copies share the tape and
 * the pool, and each copy holds the pool so that the tape cannot outlive it. Since EBGeometry is inherently 3D and
 * chombo-discharge is both 2D and 3D, the object is sliced through a specified z-coordinate in 2D simulations.
 */
class EBGeometryIF : public BaseIF
{
public:
  /**
   * @brief Tape type that every EBGeometry expression is compiled into.
   */
  using Tape = EBGeometry::Tape<Real>;

  /**
   * @brief Disallowed default constructor.
   */
  EBGeometryIF() = delete;

  /**
   * @brief Full constructor. Compiles the expression into the pool.
   * @details Compiling writes to the pool, so no other thread may use the pool while this constructor runs.
   * @param[in] a_pool       Pool that the tape is compiled into.
   * @param[in] a_expression Expression describing the object.
   * @param[in] a_flipInside Hook for making inside -> outside.
   * @param[in] a_zCoord     z-coordinate through which the object is sliced in 2D.
   */
  EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
               const EBGeometry::Expr<Real>&            a_expression,
               const bool                               a_flipInside,
               const Real                               a_zCoord);

  /**
   * @brief Copy constructor. The copy shares the tape and the pool.
   * @param[in] a_inputIF Other implicit function.
   */
  EBGeometryIF(const EBGeometryIF& a_inputIF);

  /**
   * @brief Destructor.
   */
  virtual ~EBGeometryIF();

  /**
   * @brief Value function. Returns the signed distance to the object, negative on the inside unless flipped.
   * @param[in] a_point Physical position.
   * @return Function value at the given point
   */
  virtual Real
  value(const RealVect& a_point) const override;

  /**
   * @brief IF factory method
   * @return New copy of this implicit function
   */
  virtual BaseIF*
  newImplicitFunction() const override;

protected:
  /**
   * @brief Pool that holds the tape.
   */
  std::shared_ptr<EBGeometry::Pool> m_pool;

  /**
   * @brief Compiled expression.
   */
  Tape m_tape;

  /**
   * @brief Hook for making outside -> inside
   */
  bool m_flipInside;

  /**
   * @brief z-coordinate through which the object is sliced.
   */
  Real m_zCoord;
};

#include <CD_NamespaceFooter.H>

#endif
