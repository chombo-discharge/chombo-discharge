/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Tessellation.cpp
 * @brief  Implementation of CD_Tessellation.H
 * @author Robert Marskar
 */

// Std includes
#include <optional>
#include <string>

// Chombo includes
#include <ParmParse.H>

// EBGeometry include
#include <EBGeometry.hpp>

// Our includes
#include <CD_Tessellation.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

Tessellation::Tessellation()
{

  std::string filename;
  Real        zCoord;
  bool        flipInside;

  // Get input options.
  ParmParse pp("Tessellation");

  pp.get("mesh_file", filename);
  pp.get("z_coord", zCoord);
  pp.get("flip_inside", flipInside);

  // Read the mesh into a triangle mesh under a BVH. A mesh with topology defects is loaded with a warning; a file that
  // cannot be read at all stops the run.
  std::optional<EBGeometry::Expr<Real>> mesh;

  try {
    mesh.emplace(EBGeometry::Parser::readIntoTriMeshSDF<Real>(filename,
                                                              *m_ebgPool,
                                                              EBGeometry::BVH::Construction::SAH,
                                                              EBGeometry::Parser::OnDefect::Warn));
  } catch (const EBGeometry::Parser::ParseError& e) {
    MayDay::Error(("Tessellation::Tessellation -- could not read mesh file '" + filename + "': " + e.what()).c_str());
  }

  // Put our level-set into Chombo datastructures.
  RefCountedPtr<BaseIF> baseIF = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, *mesh, flipInside, zCoord));

  m_electrodes.push_back(Electrode(baseIF, true));
}

Tessellation::~Tessellation()
{}

#include <CD_NamespaceFooter.H>
