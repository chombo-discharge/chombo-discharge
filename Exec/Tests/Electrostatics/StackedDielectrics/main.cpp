/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Test of the permittivity of two touching dielectrics with different permittivities.
 * @author Robert Marskar
 */

// Two dielectric boxes with different permittivities that touch along one face, below a rod electrode. A cell inside
// one box next to the shared face is as close to the other box's surface as to its own, and it must take the
// permittivity of the box that contains it.
#include <CD_Driver.H>
#include <CD_FieldSolverGMG.H>
#include <CD_FieldStepper.H>
#include <CD_RodIF.H>
#include <CD_RoundedBoxIF.H>
#include <ParmParse.H>

using namespace ChomboDischarge;
using namespace Physics::Electrostatics;

/**
 * @brief Geometry with a rod electrode and two touching dielectric boxes of different permittivity.
 */
class StackedDielectrics : public ComputationalGeometry
{
public:
  /**
   * @brief Constructor. Reads the electrode, the boxes and their permittivities from the StackedDielectrics options.
   */
  StackedDielectrics()
  {
    ParmParse ppElectrode("StackedDielectrics.electrode");

    Vector<Real> e1(SpaceDim);
    Vector<Real> e2(SpaceDim);
    Real         radius;

    ppElectrode.getarr("endpoint1", e1, 0, SpaceDim);
    ppElectrode.getarr("endpoint2", e2, 0, SpaceDim);
    ppElectrode.get("radius", radius);

    m_electrodes.push_back(Electrode(
      RefCountedPtr<BaseIF>(
        new RodIF(RealVect(D_DECL(e1[0], e1[1], e1[2])), RealVect(D_DECL(e2[0], e2[1], e2[2])), radius, false)),
      true));

    for (const std::string& name : {"StackedDielectrics.dielectric1", "StackedDielectrics.dielectric2"}) {
      ParmParse pp(name.c_str());

      Vector<Real> lo(SpaceDim);
      Vector<Real> hi(SpaceDim);
      Real         curvature;
      Real         permittivity;

      pp.getarr("lo_corner", lo, 0, SpaceDim);
      pp.getarr("hi_corner", hi, 0, SpaceDim);
      pp.get("curvature", curvature);
      pp.get("permittivity", permittivity);

      m_dielectrics.push_back(Dielectric(RefCountedPtr<BaseIF>(new RoundedBoxIF(RealVect(D_DECL(lo[0], lo[1], lo[2])),
                                                                                RealVect(D_DECL(hi[0], hi[1], hi[2])),
                                                                                curvature,
                                                                                false)),
                                         permittivity));
    }
  }
};

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new StackedDielectrics());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<FieldStepper<FieldSolverGMG>>(new FieldStepper<FieldSolverGMG>());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
