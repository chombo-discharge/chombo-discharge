/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_GECReferenceCell.cpp
 * @brief  Implementation of CD_GECReferenceCell.H
 * @author Robert Marskar
 */

// Std includes
#include <vector>

// Our includes
#include <CD_EBGeometryIF.H>
#include <CD_GECReferenceCell.H>
#include <CD_NamespaceHeader.H>

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

GECReferenceCell::GECReferenceCell()
{
  using namespace EBGeometry;

  const Real H   = 0.1016;
  const Real g   = 0.0254;
  const Real r1  = 0.0508;
  const Real r2  = 0.0523;
  const Real r3  = 0.0538;
  const Real r4  = 0.1016;
  const Real c   = (r2 - r1) / 2.0;
  const Real eps = 2.1;

  // Construct the lower (non-powered) electrode parts.
  const Vec3 zero = Vec3::zeros();
  const Vec3 yhat = Vec3::unit(1);

  // Lower electrode and insulator objects. The torus ring lies in the xz-plane, around the y-axis.
  const Expr innerElectrodeLo = Translate(RoundedCylinderSDF<Real>(zero, r1, c, 1.0), -0.5 * yhat - 0.5 * g * yhat);
  const Expr insulatorLo      = CylinderSDF<Real>(-yhat, -0.5 * g * yhat, 0.5 * (r2 + r3));
  const Expr outerElectrodeLo = Translate(Elongate(TorusSDF<Real>(zero, r3 - c, c), 0.5 * yhat),
                                          -0.5 * yhat - 0.5 * (g + 2 * c) * yhat);

  // Upper objects -- simple reflections of the lower objects.
  const Expr innerElectrodeHi = Reflect(innerElectrodeLo, 1);
  const Expr insulatorHi      = Reflect(insulatorLo, 1);
  const Expr outerElectrodeHi = Reflect(outerElectrodeLo, 1);

  // Cylindrical vessel -- subtract all the other parts.
  const Expr vessel = Difference(Complement(RoundedCylinderSDF<Real>(zero, r4, 1E-3, H)),
                                 std::vector<Expr>{innerElectrodeLo,
                                                   outerElectrodeLo,
                                                   insulatorLo,
                                                   innerElectrodeHi,
                                                   outerElectrodeHi,
                                                   insulatorHi});

  // Create electrodes and dielectrics with associated BCs for chombo-discharge
  const auto implicitFunction = [this](const Expr& a_expr) -> RefCountedPtr<BaseIF> {
    return RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, a_expr, true, 0.0));
  };

  m_electrodes.push_back(Electrode(implicitFunction(innerElectrodeLo), true));
  m_dielectrics.push_back(Dielectric(implicitFunction(insulatorLo), eps));
  m_electrodes.push_back(Electrode(implicitFunction(outerElectrodeLo), false));

  m_electrodes.push_back(Electrode(implicitFunction(innerElectrodeHi), false));
  m_dielectrics.push_back(Dielectric(implicitFunction(insulatorHi), eps));
  m_electrodes.push_back(Electrode(implicitFunction(outerElectrodeHi), false));

  m_electrodes.push_back(Electrode(implicitFunction(vessel), false));
}

GECReferenceCell::~GECReferenceCell()
{}

#include <CD_NamespaceFooter.H>
