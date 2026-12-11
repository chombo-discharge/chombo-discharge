/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Measure.H
 * @brief  Physical volumes and areas of cells, faces and cut-cell boundaries.
 * @author Robert Marskar
 */

#ifndef CD_MEASURE_H
#define CD_MEASURE_H

// Chombo includes
#include <IntVect.H>
#include <LoHiSide.H>
#include <RealVect.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Physical volumes and areas of whole cells and faces, and of the EB in a cut cell, in Cartesian and in
 * axisymmetric coordinates.
 * @details In Cartesian coordinates a cell's volume is the product of its spacings and a face's area the product over
 * the other directions. In an axisymmetric build (CD_RZ) the first coordinate is the radius r and the second z, and
 * the volumes and areas are those of the bodies of revolution, with the factor 2 pi: a cell's volume is
 * 2 pi r_c dr dz with r_c the radius of its centre, an r-face's area 2 pi r_f dz and a z-face's 2 pi r_c dr.
 *
 * The moments EBData stores are fractions of these: a volume fraction is a fraction of the cell's volume and an
 * aperture of its face's area. The boundary area is stored in units of the area of the cell's x-face (Cartesian) or of
 * an r-face at the cell centre (axisymmetric), so that in both systems the physical EB area is the stored one times the
 * cell's volume over dx[0].
 *
 * Every function takes the lower corner of the domain, which places a cell in r. Cartesian results do not depend on it.
 */
namespace Measure {

/**
 * @brief Whether this is an axisymmetric build.
 */
#ifdef CD_RZ
constexpr bool axisymmetric = true;
#else
constexpr bool axisymmetric = false;
#endif

/**
 * @brief The coordinate system of this build, as written to plot and checkpoint files.
 * @return "axisymmetric" in an axisymmetric build, "cartesian" otherwise.
 */
inline const char*
coordinateSystem() noexcept;

/**
 * @brief Radius of a cell's centre in an axisymmetric build.
 * @param[in] a_cell   The cell.
 * @param[in] a_dx     Grid spacing in each direction.
 * @param[in] a_probLo Lower corner of the domain.
 * @return probLo[0] + (cell[0] + 1/2) dx[0].
 */
inline Real
radius(const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept;

/**
 * @brief Physical volume of a whole cell.
 * @param[in] a_cell   The cell.
 * @param[in] a_dx     Grid spacing in each direction.
 * @param[in] a_probLo Lower corner of the domain.
 * @return dx.product(), or 2 pi r_c dr dz in an axisymmetric build.
 */
inline Real
cellVolume(const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept;

/**
 * @brief Physical area of one of a cell's whole faces.
 * @param[in] a_cell   The cell.
 * @param[in] a_dir    Direction of the face.
 * @param[in] a_side   Side of the cell the face is on.
 * @param[in] a_dx     Grid spacing in each direction.
 * @param[in] a_probLo Lower corner of the domain.
 * @return dx.product() / dx[a_dir], or 2 pi r_f dz for an r-face at r_f and 2 pi r_c dr for a z-face in an
 * axisymmetric build.
 */
inline Real
faceArea(const IntVect&       a_cell,
         const int            a_dir,
         const Side::LoHiSide a_side,
         const RealVect&      a_dx,
         const RealVect&      a_probLo) noexcept;

/**
 * @brief The factor that turns a Cartesian finite-volume divergence into the axisymmetric one, for one face of a
 * cell.
 * @details A conservative divergence is the sum over a cell's faces of the flux times the face's area, over the
 * cell's volume. Written as the Cartesian (sum over faces of +-F) / dx[dir], each face's flux is multiplied by its
 * area over the cell's volume times dx[dir]: one in Cartesian coordinates and for a z-face, and r_f / r_c for an
 * r-face. On the axis, r_f = 0.
 * @param[in] a_cell   The cell.
 * @param[in] a_dir    Direction of the face.
 * @param[in] a_side   Side of the cell the face is on.
 * @param[in] a_dx     Grid spacing in each direction.
 * @param[in] a_probLo Lower corner of the domain.
 * @return faceArea * dx[a_dir] / cellVolume.
 */
inline Real
faceWeight(const IntVect&       a_cell,
           const int            a_dir,
           const Side::LoHiSide a_side,
           const RealVect&      a_dx,
           const RealVect&      a_probLo) noexcept;

/**
 * @brief Physical volume of a whole cell, from the position of its centre.
 * @details For code that knows a cell by its physical position, such as plasma models. See
 * cellVolume(const IntVect&, const RealVect&, const RealVect&).
 * @param[in] a_cellCenter Physical position of the cell centre.
 * @param[in] a_dx         Grid spacing in each direction.
 * @return dx.product(), or 2 pi r_c dr dz in an axisymmetric build.
 */
inline Real
cellVolume(const RealVect& a_cellCenter, const RealVect& a_dx) noexcept;

/**
 * @brief Physical area of one of a cell's whole faces, from the position of the cell centre.
 * @param[in] a_cellCenter Physical position of the cell centre.
 * @param[in] a_dir        Direction of the face.
 * @param[in] a_side       Side of the cell the face is on.
 * @param[in] a_dx         Grid spacing in each direction.
 * @return dx.product() / dx[a_dir], or the areas of faceArea(const IntVect&, ...) in an axisymmetric build.
 */
inline Real
faceArea(const RealVect& a_cellCenter, const int a_dir, const Side::LoHiSide a_side, const RealVect& a_dx) noexcept;

/**
 * @brief Physical area of the EB in a cut cell, from the position of the cell centre.
 * @param[in] a_bndryArea  The boundary area EBData stores for the cell.
 * @param[in] a_cellCenter Physical position of the cell centre.
 * @param[in] a_dx         Grid spacing in each direction.
 * @return a_bndryArea times the area of an x-face, or of an r-face at the cell centre in an axisymmetric build.
 */
inline Real
ebArea(const Real a_bndryArea, const RealVect& a_cellCenter, const RealVect& a_dx) noexcept;

/**
 * @brief Radius of a finer cell's centre over that of the coarser cell holding it.
 * @details The weight of a finer cell, or of a finer z-face, in a conservative average onto the coarser one: its
 * measure is the coarser one's times this ratio, over refRat^SpaceDim (refRat^(SpaceDim-1) for a face). One in
 * Cartesian coordinates, and for the r-faces, which lie at one radius.
 * @param[in] a_fine   The finer cell.
 * @param[in] a_coarse The coarser cell, a_fine coarsened by a_refRat.
 * @param[in] a_refRat Refinement ratio between the two.
 * @param[in] a_dxCoar Grid spacing of the coarser level in each direction.
 * @param[in] a_probLo Lower corner of the domain.
 * @return r_f / r_c, or one.
 */
inline Real
radiusRatio(const IntVect&  a_fine,
            const IntVect&  a_coarse,
            const int       a_refRat,
            const RealVect& a_dxCoar,
            const RealVect& a_probLo) noexcept;

/**
 * @brief Physical area of the EB in a cut cell.
 * @param[in] a_bndryArea The boundary area EBData stores for the cell.
 * @param[in] a_cell      The cell.
 * @param[in] a_dx        Grid spacing in each direction.
 * @param[in] a_probLo    Lower corner of the domain.
 * @return a_bndryArea times the area of an x-face, or of an r-face at the cell centre in an axisymmetric build.
 */
inline Real
ebArea(const Real a_bndryArea, const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept;
} // namespace Measure

#include <CD_NamespaceFooter.H>

#include <CD_MeasureImplem.H>

#endif
