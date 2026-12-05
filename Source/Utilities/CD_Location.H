/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Location.H
 * @brief  Declaration of cell positions.
 * @author Robert Marskar
 */

#ifndef CD_LOCATION_H
#define CD_LOCATION_H

// Chombo includes
#include <EBISBox.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Namespace for encapsulating various data centerings.
 */
namespace Location {

/**
 * @brief Enum for distinguishing between cell locations
 */
enum class Cell
{
  Center,
  Centroid,
  Boundary
};

/**
 * @brief Enum for distinguishing between face locations
 */
enum class Face
{
  Center,
  Centroid,
  Boundary
};

/**
 * @brief Compute the position (ignoring the "origin) of a Vof.
 * @param[in] a_location  Position within the grid cell (e.g. center, centroid, boundary).
 * @param[in] a_vof       VolIndex to compute the position of
 * @param[in] a_ebisbox   EBISBox
 * @param[in] a_dx        Grid resolution in each direction
 * @return Position of a face, ignoring the "origin" of the coordinate system since this is only used together with
 * LeastSquares::displacement(...)
 */
inline RealVect
position(Location::Cell a_location, const VolIndex& a_vof, const EBISBox& a_ebisbox, const RealVect& a_dx);

/**
 * @brief Compute the position (ignoring the "origin) of a FaceIndex
 * @param[in] a_location  Position within the grid cell (e.g. face center, face centroid)
 * @param[in] a_face      Face
 * @param[in] a_ebisbox   EBISBox
 * @param[in] a_dx        Grid resolution in each direction
 * @return Position of a face, ignoring the "origin" of the coordinate system since this is only used together with
 * LeastSquares::displacement(...)
 */
inline RealVect
position(Location::Face a_location, const FaceIndex& a_face, const EBISBox& a_ebisbox, const RealVect& a_dx);

/**
 * @brief Get the normal in the unit cell of a plane with a given physical normal.
 * @details Positions relative to a cell, such as the boundary centroid, are given in the unit cell. A plane with
 * physical unit normal n has the normal with components n[d]*dx[d] there, which this function returns normalized.
 * Only the ratios between the components of the spacing matter. With the same spacing in every direction, the normal
 * is returned unchanged, and a zero normal is always returned unchanged.
 * @param[in] a_normal Physical unit normal.
 * @param[in] a_dx     Grid spacing in each direction.
 * @return Unit normal of the plane in the unit cell.
 */
inline RealVect
unitCellNormal(const RealVect& a_normal, const RealVect& a_dx) noexcept;
} // namespace Location

#include <CD_NamespaceFooter.H>

#include <CD_LocationImplem.H>

#endif
