/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_WireWire.cpp
 * @brief  Implementation of CD_WireWire.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_WireWire.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

WireWire::WireWire()
{
  CH_TIME("WireWire::WireWire");

  m_electrodes.resize(0);
  m_dielectrics.resize(0);

  ParmParse pp("WireWire");
  ParmParse pp1("WireWire.first");
  ParmParse pp2("WireWire.second");

  bool addWire1 = false;
  bool addWire2 = false;

  Real insulationPermittivity = -1.0;
  Real smoothLen              = 0.0;

  pp.get("insulation_permittivity", insulationPermittivity);
  pp.get("smooth_length", smoothLen);
  pp1.get("on", addWire1);
  pp2.get("on", addWire2);

  std::vector<std::pair<Expr, Real>> electrodes;
  std::vector<Expr>                  dielectrics;

  for (const auto& [addWire, wirePP] : {std::make_pair(addWire1, &pp1), std::make_pair(addWire2, &pp2)}) {
    if (addWire) {
      const auto electrode  = this->addElectrode(*wirePP);
      const auto dielectric = this->addDielectric(*wirePP);

      if (electrode) {
        electrodes.emplace_back(*electrode);
      }
      if (dielectric) {
        dielectrics.emplace_back(*dielectric);
      }
    }
  }

  // Create electrodes
  for (const auto& electrode : electrodes) {
    const auto baseif = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, electrode.first, true, 0.0));
    m_electrodes.push_back(Electrode(baseif, true, electrode.second));
  }

  // Create the insulation object
  if (!dielectrics.empty() && insulationPermittivity > 0.0) {
    const Expr insulation = (smoothLen > 0.0) ? EBGeometry::SmoothUnion(dielectrics, smoothLen)
                                              : EBGeometry::Union(dielectrics);

    const auto baseif = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, insulation, true, 0.0));

    m_dielectrics.push_back(Dielectric(baseif, insulationPermittivity));
  }
}

WireWire::~WireWire()
{
  CH_TIME("WireWire::~WireWire");
}

std::optional<std::pair<EBGeometry::Expr<Real>, Real>>
WireWire::addElectrode(ParmParse& a_pp)
{
  CH_TIME("WireWire::addElectrode");

  Real         electrodeRadius;
  Real         potential;
  Vector<Real> v;

  a_pp.get("electrode_radius", electrodeRadius);
  a_pp.get("potential", potential);
  a_pp.getarr("center", v, 0, 2);

  std::optional<std::pair<EBGeometry::Expr<Real>, Real>> ret;

  if (electrodeRadius > 0.0) {
    const Expr cylinder = EBGeometry::InfiniteCylinderSDF<Real>(Vec3(v[0], v[1], 0.0), electrodeRadius, 2);

    ret.emplace(cylinder, potential);
  }

  return ret;
}

std::optional<EBGeometry::Expr<Real>>
WireWire::addDielectric(ParmParse& a_pp)
{
  CH_TIME("WireWire::addDielectric");

  std::optional<EBGeometry::Expr<Real>> ret;

  ParmParse pp("WireWire");

  Real         electrodeRadius;
  Real         dielectricRadius;
  Vector<Real> v;

  a_pp.get("electrode_radius", electrodeRadius);
  a_pp.get("dielectric_radius", dielectricRadius);
  a_pp.getarr("center", v, 0, 2);

  if (dielectricRadius > electrodeRadius) {
    ret.emplace(EBGeometry::InfiniteCylinderSDF<Real>(Vec3(v[0], v[1], 0.0), dielectricRadius, 2));
  }

  return ret;
}

#include <CD_NamespaceFooter.H>
