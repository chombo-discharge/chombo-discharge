/*
 * SPDX-FileCopyrightText: 2022-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaReactionJSON.H
 * @brief  Declaration of a class that encapsulates reactions for usage with CdrPlasmaJSON
 * @author Robert Marskar
 */

#ifndef CD_CDRPLASMAREACTIONJSON_H
#define CD_CDRPLASMAREACTIONJSON_H

// Std includes
#include <map>
#include <vector>
#include <list>

// Our includes
#include <CD_CdrPlasmaPhysics.H>
#include <CD_NamespaceHeader.H>

namespace Physics {
namespace CdrPlasma {

/**
 * @brief Class for encapsulating reactive process of type X1 + X2 -> X3 + Y for CdrPlasmaPhysics. This class just
 * stores a list of product and target species.
 */
class CdrPlasmaReactionJSON
{
public:
  /**
   * @brief Disallowed weak construction.
   */
  CdrPlasmaReactionJSON() = delete;

  /**
   * @brief Full constructor.
   * @param[in] a_plasmaReactants  Plasma species on the left-hand side of the reaction
   * @param[in] a_neutralReactants Neutral species on the left-hand side of the reaction
   * @param[in] a_plasmaProducts   Plasma species on the right-hand side of the reaction.
   * @param[in] a_photonProducts   Photons on the right-hand side of the reaction.
   */
  CdrPlasmaReactionJSON(const std::list<int>& a_plasmaReactants,
                        const std::list<int>& a_neutralReactants,
                        const std::list<int>& a_plasmaProducts,
                        const std::list<int>& a_photonProducts);

  /**
   * @brief Destructor
   */
  virtual ~CdrPlasmaReactionJSON();

  /**
   * @brief Get the plasma reactants
   * @return Returns m_plasmaReactants
   */
  inline const std::vector<int>&
  getPlasmaReactants() const noexcept;

  /**
   * @brief Get the neutral reactants
   * @return Returns m_neutralReactants
   */
  inline const std::vector<int>&
  getNeutralReactants() const noexcept;

  /**
   * @brief Get the plasma products
   * @return Returns m_plasmaProducts
   */
  inline const std::vector<int>&
  getPlasmaProducts() const noexcept;

  /**
   * @brief Get the photon products
   * @return Returns m_photonProducts
   */
  inline const std::vector<int>&
  getPhotonProducts() const noexcept;

protected:
  /**
   * @brief Plasma species on the left-hand side of the reaction
   */
  std::vector<int> m_plasmaReactants;

  /**
   * @brief Neutral species on the left-hand side of the reaction
   */
  std::vector<int> m_neutralReactants;

  /**
   * @brief Particles on the right-hand side of the reaction
   */
  std::vector<int> m_plasmaProducts;

  /**
   * @brief Photons on the right-hand side of the reaction
   */
  std::vector<int> m_photonProducts;
};

inline const std::vector<int>&
CdrPlasmaReactionJSON::getPlasmaReactants() const noexcept
{
  return m_plasmaReactants;
}

inline const std::vector<int>&
CdrPlasmaReactionJSON::getNeutralReactants() const noexcept
{
  return m_neutralReactants;
}

inline const std::vector<int>&
CdrPlasmaReactionJSON::getPlasmaProducts() const noexcept
{
  return m_plasmaProducts;
}

inline const std::vector<int>&
CdrPlasmaReactionJSON::getPhotonProducts() const noexcept
{
  return m_photonProducts;
}

} // namespace CdrPlasma
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
