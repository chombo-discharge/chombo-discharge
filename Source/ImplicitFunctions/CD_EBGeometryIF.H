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
#include <cstdint>
#include <limits>
#include <memory>

// Chombo includes
#include <BaseIF.H>

// EBGeometry includes
#include <EBGeometry.hpp>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Binding of an EBGeometry expression to Chombo's implicit functions.
 * @details The function is the whole object's signed distance, the function of one region of the object's overlay, or
 * the function of a set of regions taken as one solid. The latter two let several implicit functions share one tape.
 * Copies share the tape and the pool, and each copy holds the pool so that the tape cannot outlive it. Since EBGeometry
 * is inherently 3D and chombo-discharge is both 2D and 3D, the object is sliced through a specified z-coordinate in 2D
 * simulations.
 */
class EBGeometryIF : public BaseIF
{
public:
  /**
   * @brief Tape type that every EBGeometry expression is compiled into.
   * @details Regions that face each other across a gap narrower than the tape's interface tolerance share one
   * interface. The whole object's signed distance does not depend on this, but each region's does, the background
   * region 0 included.
   */
  using Tape = EBGeometry::Tape<Real, EBGeometry::TapeFeature::Weld>;

  /**
   * @brief Region number meaning the whole object rather than one of its regions.
   */
  static constexpr uint32_t WholeObject = std::numeric_limits<uint32_t>::max();

  /**
   * @brief Disallowed default constructor.
   */
  EBGeometryIF() = delete;

  /**
   * @brief Full constructor. Compiles the expression into the pool and evaluates the whole object.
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
   * @brief Constructor from a compiled tape. Evaluates the whole object or one of its regions.
   * @details The tape is shared, not copied, so several implicit functions can evaluate different regions of one
   * tape. A region's function is negative exactly inside the region, and its zero contour is the region's surface,
   * the interfaces with other regions included.
   * Aborts if the pool is null or does not hold the tape, or if the region is neither WholeObject nor one of the
   * tape's regions.
   * @param[in] a_pool       Pool that holds the tape.
   * @param[in] a_tape       Compiled object.
   * @param[in] a_region     Region to evaluate, or WholeObject.
   * @param[in] a_flipInside Hook for making inside -> outside.
   * @param[in] a_zCoord     z-coordinate through which the object is sliced in 2D.
   */
  EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
               const Tape&                              a_tape,
               const uint32_t                           a_region,
               const bool                               a_flipInside,
               const Real                               a_zCoord);

  /**
   * @brief Constructor from a compiled tape. Evaluates a set of the tape's regions as one solid.
   * @details The tape and the set table are shared, not copied. The function is negative exactly inside the set and
   * zero only where one of its regions meets a region outside it, never on the contact between two of its own. Aborts
   * if the subdomain is not one of the table's.
   * @param[in] a_pool       Pool that holds the tape and the table.
   * @param[in] a_tape       Compiled object.
   * @param[in] a_subdomains Table that puts each of the tape's regions in a set, or in none.
   * @param[in] a_subdomain  Set to evaluate.
   * @param[in] a_flipInside Hook for making inside -> outside.
   * @param[in] a_zCoord     z-coordinate through which the object is sliced in 2D.
   */
  EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
               const Tape&                              a_tape,
               const EBGeometry::Subdomains&            a_subdomains,
               const uint32_t                           a_subdomain,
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
   * @brief Value function. Returns the function of the object, region or set, negative on the inside unless flipped.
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
   * @brief Region that is evaluated, or WholeObject. Unused when a set is evaluated.
   */
  uint32_t m_region;

  /**
   * @brief Table that puts the tape's regions in sets. Empty unless a set is evaluated.
   */
  EBGeometry::Subdomains m_subdomains;

  /**
   * @brief Set that is evaluated, or EBGeometry::Subdomains::None when a region or the whole object is.
   */
  uint32_t m_subdomain;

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
