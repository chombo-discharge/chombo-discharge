/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Dielectric.H
 * @brief  Dielectric class
 * @author Robert marskar
 */

#ifndef CD_DIELECTRIC_H
#define CD_DIELECTRIC_H

// Std includes
#include <functional>
#include <string>

// Chombo includes
#include <BaseIF.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief dielectric class. Simple tuple.
 */
class Dielectric
{
public:
  /**
   * @brief Weak constructor, must subsequently call one of the define methods.
   */
  Dielectric();

  /**
   * @brief Full constructor which uses constant permittivity.
   * @param[in] a_baseIF       Implicit function
   * @param[in] a_permittivity Constant permittivity
   * @note Calls the define function for constant permittivity.
   */
  Dielectric(const RefCountedPtr<BaseIF>& a_baseIF, const Real a_permittivity);

  /**
   * @brief Full constructor which uses variable permittivity.
   * @param[in] a_baseIF       Implicit function
   * @param[in] a_permittivity Variable permittivity
   * @note Calls the define function for variable permittivity.
   */
  Dielectric(const RefCountedPtr<BaseIF>& a_baseIF, const std::function<Real(const RealVect a_pos)>& a_permittivity);

  /**
   * @brief Destructor (does nothing).
   */
  virtual ~Dielectric();

  /**
   * @brief Define function
   * @param[in] a_baseIF       Implicit function
   * @param[in] a_permittivity Constant permittivity
   */
  virtual void
  define(const RefCountedPtr<BaseIF>& a_baseIF, const Real a_permittivity);

  /**
   * @brief Define function for variable permittivity
   * @param[in] a_baseIF       Implicit function
   * @param[in] a_permittivity Variable permittivity
   */
  virtual void
  define(const RefCountedPtr<BaseIF>& a_baseIF, const std::function<Real(const RealVect a_pos)>& a_permittivity);

  /**
   * @brief Get level-set function
   * @return Returns m_baseIF
   */
  virtual const RefCountedPtr<BaseIF>&
  getImplicitFunction() const;

  /**
   * @brief Get permittivity
   * @param[in] a_pos Position
   * @return Returns permittivity for physical coordinates a_pos.
   */
  virtual Real
  getPermittivity(const RealVect& a_pos) const;

  /**
   * @brief Set the name of the material the dielectric is made of.
   * @details Physics modules can tell materials apart by name. A geometry that does not name its materials leaves the
   * name empty.
   * @param[in] a_material Material name.
   */
  virtual void
  setMaterial(const std::string& a_material);

  /**
   * @brief Get the name of the material the dielectric is made of.
   * @return m_material, empty if the geometry did not name it.
   */
  virtual const std::string&
  getMaterial() const;

protected:
  /**
   * @brief Implicit function
   */
  RefCountedPtr<BaseIF> m_baseIF;

  /**
   * @brief Constant permittivity
   */
  Real m_constantPermittivity;

  /**
   * @brief Variable permittivity
   */
  std::function<Real(const RealVect a_pos)> m_variablePermittivity;

  /**
   * @brief Use constant permittivity or not.
   */
  bool m_useConstant;

  /**
   * @brief Is defined or not.
   */
  bool m_isDefined;

  /**
   * @brief Material name, empty if the geometry did not name it.
   */
  std::string m_material;
};

#include <CD_NamespaceFooter.H>

#endif
