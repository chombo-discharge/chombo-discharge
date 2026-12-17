/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Electrode.H
 * @brief  Declaration of an electrode class
 * @author Robert marskar
 */

#ifndef CD_ELECTRODE_H
#define CD_ELECTRODE_H

// Std includes
#include <string>

// Chombo includes
#include <BaseIF.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Electrode class for encapsulating the concept of an electrical conductor.
 */
class Electrode
{
public:
  /**
   * @brief Default constructor. Must subsequently call define()
   */
  Electrode();

  /**
   * @brief Constructor.
   * @param[in] a_baseIF          Implicit function for the electrode
   * @param[in] a_live            Live electrode or not
   * @param[in] a_voltageFraction Fraction of live voltage (if live)
   * @note Calls the define function
   */
  Electrode(const RefCountedPtr<BaseIF>& a_baseIF, const bool a_live, const Real a_voltageFraction = 1.0);

  /**
   * @brief Destructor (does nothing)
   */
  virtual ~Electrode();

  /**
   * @brief Define function
   * @param[in] a_baseIF          Implicit function for the electrode
   * @param[in] a_live            Live electrode or not
   * @param[in] a_voltageFraction Fraction of live voltage (if live)
   */
  virtual void
  define(const RefCountedPtr<BaseIF>& a_baseIF, const bool a_live, const Real a_voltageFraction = 1.0);

  /**
   * @brief Get implicit function
   * @return Returns m_baseIF
   */
  virtual const RefCountedPtr<BaseIF>&
  getImplicitFunction() const;

  /**
   * @brief Get live or not.
   * @return Returns m_isLive
   */
  virtual const bool&
  isLive() const;

  /**
   * @brief Get fraction of live voltage.
   * @return m_voltageFraction
   */
  virtual const Real&
  getFraction() const;

  /**
   * @brief Set the name of the material the electrode is made of.
   * @details Physics modules can tell materials apart by name. A geometry that does not name its materials leaves the
   * name empty.
   * @param[in] a_material Material name.
   */
  virtual void
  setMaterial(const std::string& a_material);

  /**
   * @brief Get the name of the material the electrode is made of.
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
   * @brief Live or not
   */
  bool m_isLive;

  /**
   * @brief Is defined or not
   */
  bool m_isDefined = false;

  /**
   * @brief Fraction of the live potential
   */
  Real m_voltageFraction;

  /**
   * @brief Material name, empty if the geometry did not name it.
   */
  std::string m_material;
};

#include <CD_NamespaceFooter.H>

#endif
