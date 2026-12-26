/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ParmParseBridge.H
 * @brief  Feeds a case to the classes that still read ParmParse.
 * @author Robert Marskar
 */

#ifndef CD_PARMPARSEBRIDGE_H
#define CD_PARMPARSEBRIDGE_H

// Std includes
#include <string>

// Our includes
#include <CD_Case.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Flattens a case into ParmParse's table, for the classes that read ParmParse.
 * @details Each block of the case is the options of one class, and its keys are written with that class's ParmParse
 * prefix:
 * - driver, mesh, geometry and random are the Driver, AmrMesh, ComputationalGeometry and Random options, and
 *   geometry.polyhedral and geometry.scan those of PolyhedralGeometryShop and ScanShop. mesh.realm and
 *   mesh.phase_realm are the Realm and PhaseRealm options. geometry.params are written as
 *   ComputationalGeometry.param.\<name\>, and the blocks of the list geometry.tag_boxes as
 *   ComputationalGeometry.tag_box\<n\>_\<key\>, n counting from 1, with their number in
 * ComputationalGeometry.num_tag_boxes.
 * - stepper holds the stepper's options, with its class as type. Its blocks field, cdr, ito, rte, physics and tagger
 *   hold the options of the classes chosen for those roles, each with its class as type. The cdr, ito and rte blocks
 *   hold the options shared by every species in a "*" block. The blocks surface, tracer and ode hold the
 *   SurfaceODESolver, TracerParticleSolver and MeshODESolver options.
 * - app holds options that applications read themselves: each block's key is its prefix, and a key that is not a block
 *   has no prefix.
 *
 * Inside a block, a key is written as it stands, so a key may contain dots (bc.x.lo). A value is a scalar or an array
 * of scalars, and an empty array writes no key. A function setting, an object with a kind, or a list of them, is read
 * from the case by the class that uses it and writes no key. Reals are written in the shortest form that reads back to
 * the same value.
 */
namespace ParmParseBridge {
/**
 * @brief Flatten a case into the text of an input file.
 * @param[in] a_case The case.
 * @return The input file text.
 */
std::string
flatten(const Case::Json& a_case);

/**
 * @brief Replace ParmParse's table with the flattened case.
 * @param[in] a_case The case.
 */
void
define(const Case& a_case);

/**
 * @brief Get the block of options of a class that reads its options from the case.
 * @details If the run reads a case that has a block at a_path, this is that block. A block with a type is the block
 * of a role, whose type must be a_prefix, and the type is removed. The block of a role that holds species has its
 * options under "*", which is the block returned. Otherwise the block is built from ParmParse's table
 * under a_prefix, typed by the options: from the input file, or from the case flattened into the table, where a block
 * given elsewhere in the case (e.g. in app) is found. The block is checked against the options, and the keys under
 * a_prefix are not reported as unread.
 * @param[in] a_path    Dotted path of the block in the case, e.g. mesh.realm.
 * @param[in] a_options Options of the class.
 * @param[in] a_prefix  ParmParse prefix of the class.
 * @return The block.
 */
Case::Json
block(const std::string& a_path, const Options& a_options, const std::string& a_prefix);

/**
 * @brief Report the keys of the case that no class has read.
 * @details Keys that are read only later in a run, or only by some builds, are not reported.
 */
void
reportUnread();
} // namespace ParmParseBridge

#include <CD_NamespaceFooter.H>

#endif
