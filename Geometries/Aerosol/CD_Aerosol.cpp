/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Aerosol.cpp
 * @brief  Implementation of CD_Aerosol.H
 * @author Robert Marskar
 */

// Std includes
#include <string>
#include <iostream>
#include <fstream>

// Chombo includes
#include <ParmParse.H>
#include <BaseIF.H>

// Our includes
#include <CD_Aerosol.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

Aerosol::Aerosol()
{

  Real gasPermittivity   = 1.0;
  Real solidPermittivity = 1.0;
  bool invert;
  int  numSpheres;

  Real         radius;
  Vector<Real> v(SpaceDim);

  // Get a bunch of parameters from the input script
  ParmParse pp("Aerosol");

  pp.get("invert", invert);
  pp.get("eps0", gasPermittivity);
  pp.get("permittivity", solidPermittivity);
  pp.get("num_spheres", numSpheres);

  this->setGasPermittivity(gasPermittivity);

  if (gasPermittivity <= 0.0) {
    MayDay::Error("Aerosol::Aerosol() -- eps0 cannot be <= 0.0");
  }
  if (solidPermittivity <= 0.0) {
    MayDay::Error("Aerosol::Aerosol() -- permittivity cannot be <= 0.0");
  }

  m_dielectrics.resize(0);
  m_electrodes.resize(0);

  // Construct the CSG union of spheres, evaluated through a BVH over the spheres so that a query visits only the
  // spheres near it.
  if (numSpheres > 0) {
    std::vector<EBGeometry::SphereSDF<Real>> spheres;

    for (int i = 0; i < numSpheres; i++) {
      const std::string str = "Aerosol.sphere" + std::to_string(1 + i);

      // Get center and radius.
      ParmParse pp2(str);
      pp2.get("radius", radius);
      pp2.getarr("center", v, 0, SpaceDim);

      auto c = EBGeometry::Vec3T<Real>::zeros();
      for (int dir = 0; dir < SpaceDim; dir++) {
        c[dir] = v[dir];
      }

      spheres.emplace_back(c, radius);
    }

    // The union goes through a BVH, so a query visits only the spheres near it. This pays for many spheres; for a
    // handful, the plain union costs about the same.
    const auto unionChombo = RefCountedPtr<BaseIF>(
      new EBGeometryIF(m_ebgPool, EBGeometry::Union(spheres, EBGeometry::Accelerate::BVH), !invert, 0.0));

    m_dielectrics.push_back(Dielectric(unionChombo, solidPermittivity));
  }
}

Aerosol::~Aerosol()
{}

#include <CD_NamespaceFooter.H>
