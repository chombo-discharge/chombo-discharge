/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DischargeIO.cpp
 * @brief  Implementation of DischargeIO.H
 * @author Robert Marskar
 */

// Std includes
#include <sstream>

// Chombo includes
#include <CH_HDF5.H>
#include <EBAMRIO.H>
#include <EBCellFactory.H>
#include <PolyGeom.H>

// Our includes
#include <CD_DischargeIO.H>
#include <CD_BoxLoops.H>
#include <CD_Location.H>
#include <CD_GitHash.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Whether the solvers' plot files carry the lower-left corner of the domain.
 */
static bool s_useProbLo = false;

void
DischargeIO::setUseProbLo(const bool a_useProbLo) noexcept
{
  s_useProbLo = a_useProbLo;
}

bool
DischargeIO::getUseProbLo() noexcept
{
  return s_useProbLo;
}

const std::size_t DischargeIO::particleBlockSize = 1000000000000;

std::string
DischargeIO::gitHash() noexcept
{
  CH_TIME("DischargeIO::gitHash()");

  return std::string(CD_GIT_HASH);
}

std::string
DischargeIO::numberFmt(const long long n, char sep) noexcept
{
  CH_TIME("DischargeIO::numberFmt(long long, char)");

  std::stringstream fmt;
  fmt << n;
  string s = fmt.str();
  s.reserve(s.length() + s.length() / 3);

  for (int i = 0, j = 3 - static_cast<int>(s.length() % 3); i < s.length(); ++i, ++j) {
    if (i != 0 && j % 3 == 0) {
      s.insert(i++, 1, sep);
    }
  }

  return s;
}

Vector<std::string>
DischargeIO::numberFmt(const Vector<long long>& a_numbers, char a_sep) noexcept
{
  CH_TIME("DischargeIO::numberFmt(Vector<long long>, char)");

  Vector<std::string> ret(a_numbers.size());

  for (int i = 0; i < a_numbers.size(); i++) {
    ret[i] = numberFmt(a_numbers[i], a_sep) + " ";
  }

  return ret;
}

#ifdef CH_USE_HDF5
void
DischargeIO::writeEBHDF5Header(HDF5Handle&                a_handleH5,
                               const int                  a_numLevels,
                               const RealVect&            a_probLo,
                               const bool                 a_useProbLo,
                               const Vector<std::string>& a_variableNames) noexcept
{
  CH_TIME("DischargeIO::writeEBHDF5Header");

  CH_assert(a_handleH5.isOpen());
  CH_assert(a_numLevels >= 0);

  const int numInputVars      = static_cast<int>(a_variableNames.size());
  const int indexVolFrac      = numInputVars;
  const int indexBoundaryArea = indexVolFrac + 1;
  const int indexAreaFrac     = indexBoundaryArea + 1;
  const int indexNormal       = indexAreaFrac + 2 * SpaceDim;
  const int indexDist         = indexNormal + SpaceDim;
  const int numCompTotal      = indexDist + 1;

  // Now create a vector of all the variable names. This is the user input variables plus the EB-related variables
  // for doing the EB reconstruction.
  Vector<std::string> variableNamesHDF5(numCompTotal);

  const std::string volFracName("fraction-0");
  const std::string boundaryAreaName("boundaryArea-0");

  Vector<std::string> areaName(6);
  areaName[0] = "xAreafractionLo-0";
  areaName[1] = "xAreafractionHi-0";
  areaName[2] = "yAreafractionLo-0";
  areaName[3] = "yAreafractionHi-0";
  areaName[4] = "zAreafractionLo-0";
  areaName[5] = "zAreafractionHi-0";

  Vector<std::string> normName(3);
  normName[0] = "xnormal-0";
  normName[1] = "ynormal-0";
  normName[2] = "znormal-0";

  const std::string distName("distance-0");

  // Start appending names.
  for (int i = 0; i < a_variableNames.size(); i++) {
    variableNamesHDF5[i] = a_variableNames[i];
  }

  variableNamesHDF5[indexVolFrac]      = volFracName;
  variableNamesHDF5[indexBoundaryArea] = boundaryAreaName;

  for (int i = 0; i < 2 * SpaceDim; i++) {
    variableNamesHDF5[indexAreaFrac + i] = areaName[i];
  }

  for (int i = 0; i < SpaceDim; i++) {
    variableNamesHDF5[indexNormal + i] = normName[i];
  }

  variableNamesHDF5[indexDist] = distName;

  // Write the header to file.
  HDF5HeaderData header;

  header.m_string["filetype"]    = "VanillaAMRFileType";
  header.m_string["git_hash"]    = gitHash();
  header.m_int["num_levels"]     = a_numLevels;
  header.m_int["num_components"] = numCompTotal;
  if (a_useProbLo) {
    header.m_realvect["prob_lo"] = a_probLo;
  }

  // The first two coordinates are r and z in an axisymmetric build. Cartesian files carry no key, as before.
  if (Measure::axisymmetric) {
    header.m_string["coordinate_system"] = Measure::coordinateSystem();
  }

  for (int comp = 0; comp < numCompTotal; comp++) {
    char labelString[100];
    sprintf(labelString, "component_%d", comp);

    std::string label(labelString);

    header.m_string[label] = variableNamesHDF5[comp];
  }

  header.writeToFile(a_handleH5);
}
#endif

#ifdef CH_USE_HDF5
void
DischargeIO::writeEBHDF5Level(HDF5Handle&                 a_handleH5,
                              const LevelData<EBCellFAB>& a_outputData,
                              const ProblemDomain&        a_domain,
                              const RealVect&             a_dx,
                              const Real                  a_dt,
                              const Real                  a_time,
                              const int                   a_level,
                              const int                   a_refRatio,
                              const int                   a_numGhost) noexcept
{
  CH_TIMERS("DischargeIO::writeEBHDF5Level");
  CH_TIMER("DischargeIO::writeEBHDF5Level::alloc", t1);
  CH_TIMER("DischargeIO::writeEBHDF5Level::copy_vars", t2);
  CH_TIMER("DischargeIO::writeEBHDF5Level::average_multicells", t3);
  CH_TIMER("DischargeIO::writeEBHDF5Level::set_default_data", t4);
  CH_TIMER("DischargeIO::writeEBHDF5Level::set_eb_moments", t5);
  CH_TIMER("DischargeIO::writeEBHDF5Level::set_ghosts", t6);

  CH_assert(a_refRatio > 0);
  CH_assert(a_numGhost >= 0);

  // The spacing in each direction relative to the spacing in x.
  RealVect scale;

  for (int dir = 0; dir < SpaceDim; dir++) {
    scale[dir] = a_dx[dir] / a_dx[0];
  }

  const int numInputVars      = a_outputData.nComp();
  const int indexVolFrac      = numInputVars;
  const int indexBoundaryArea = indexVolFrac + 1;
  const int indexAreaFrac     = indexBoundaryArea + 1;
  const int indexNormal       = indexAreaFrac + 2 * SpaceDim;
  const int indexDist         = indexNormal + SpaceDim;
  const int numCompTotal      = indexDist + 1;

  const DisjointBoxLayout& dbl = a_outputData.disjointBoxLayout();

  CH_START(t1);
  LevelData<FArrayBox> levelData(dbl, numCompTotal, a_numGhost * IntVect::Unit);
  CH_STOP(t1);

  const DataIterator& dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    FArrayBox&       levelFAB      = levelData[din];
    const EBCellFAB& outputData    = a_outputData[din];
    const FArrayBox& outputDataReg = outputData.getFArrayBox();
    const EBISBox&   ebisbox       = outputData.getEBISBox();
    const Box        outputBox     = levelFAB.box() & a_domain;

    // Copy the regular data. This will also do single-valued cut-cells. Later, we average the
    // contents in multi-valued cells.
    CH_START(t2);
    levelFAB.setVal(0.);
    levelFAB.copy(outputDataReg, 0, 0, numInputVars);
    CH_STOP(t2);

    // Run through the multi-valued cells and set the single-valued output-data to be the sum of the multi-valued data.
    // I just don't know of a different way of doing this that would also play well with HDF5..
    CH_START(t3);
    const IntVectSet multiCells = ebisbox.getMultiCells(outputBox);
    for (IVSIterator ivsIt(multiCells); ivsIt.ok(); ++ivsIt) {
      const IntVect iv = ivsIt();

      const Vector<VolIndex>& multiVofs = ebisbox.getVoFs(iv);
      const int               numVoFs   = ebisbox.numVoFs(iv);

      CH_assert(numVoFs > 0);

      const Real invNumVoFs = 1. / (Real(numVoFs));

      for (int comp = 0; comp < numInputVars; ++comp) {
        levelFAB(iv, comp) = 0.0;

        for (int ivof = 0; ivof < numVoFs; ivof++) {
          levelFAB(iv, comp) += outputData(multiVofs[ivof], comp);
        }

        levelFAB(iv, comp) *= invNumVoFs;
      }
    }
    CH_STOP(t3);

    CH_START(t4);
    // Set default volume fraction, area fraction, normal, and distance of EB from corner.
    levelFAB.setVal(1.0, indexVolFrac);
    levelFAB.setVal(0.0, indexBoundaryArea);
    levelFAB.setVal(0.0, indexDist);
    for (int i = 0; i < 2 * SpaceDim; i++) {
      levelFAB.setVal(1.0, indexAreaFrac + i);
    }

    for (int i = 0; i < SpaceDim; i++) {
      levelFAB.setVal(0.0, indexNormal + i);
    }
    CH_STOP(t4);

    // Set EB moment data for each cell.
    CH_START(t5);
    auto ebMomentKernel = [&](const IntVect& iv) -> void {
      const bool isCovered   = ebisbox.isCovered(iv);
      const bool isRegular   = ebisbox.isRegular(iv);
      const bool isIrregular = !isCovered && !isRegular;

      // In covered cells the volume and area fractions must be zero.
      if (isCovered) {
        levelFAB(iv, indexVolFrac) = 0.0;

        for (int i = 0; i < 2 * SpaceDim; i++) {
          levelFAB(iv, indexAreaFrac + i) = 0.0;
        }
      }
      else if (isIrregular) {
        const Vector<VolIndex> vofs = ebisbox.getVoFs(iv);

        // Take the last vof and put it in the data. For multi-cells this doesn't really make a whole lot of sense...
        const VolIndex& vof0 = vofs[vofs.size() - 1];

        Real     volFrac   = ebisbox.volFrac(vof0);
        Real     bndryArea = ebisbox.bndryArea(vof0);
        RealVect normal    = ebisbox.normal(vof0);

        if (bndryArea == 0.0) {
          if (volFrac > 0.5) {
            volFrac = 1.0;
          }
          else {
            volFrac = 0.0;
          }

          normal = RealVect::Zero;
        }

        // set volume fraction, EB boundary area, and face area fractions.
        levelFAB(iv, indexVolFrac)      = volFrac;
        levelFAB(iv, indexBoundaryArea) = bndryArea;

        for (int dir = 0; dir < SpaceDim; dir++) {
          const Vector<FaceIndex> facesLo = ebisbox.getFaces(vof0, dir, Side::Lo);
          const Vector<FaceIndex> facesHi = ebisbox.getFaces(vof0, dir, Side::Hi);

          if (facesLo.size() == 0) {
            levelFAB(iv, indexAreaFrac + 2 * dir) = 0.0;
          }
          else {
            levelFAB(iv, indexAreaFrac + 2 * dir) = ebisbox.areaFrac(facesLo[0]);
          }

          if (facesHi.size() == 0) {
            levelFAB(iv, indexAreaFrac + 2 * dir + 1) = 0.0;
          }
          else {
            levelFAB(iv, indexAreaFrac + 2 * dir + 1) = ebisbox.areaFrac(facesHi[0]);
          }
        }

        // Set the EB normal vector.
        for (int dir = 0; dir < SpaceDim; dir++) {
          levelFAB(iv, indexNormal + dir) = normal[dir];
        }

        // Set distance unless the length of the normal is zero. The plane is found in the unit cell, whose normal
        // has component d scaled by dx[d]/dx[0] from the physical one; the plane's offset alpha there is a physical
        // distance of alpha * dx[0]/|n_unit / scale|. With the same spacing in every direction the scale is one and
        // the stored normal is used as it is.
        if (normal.vectorLength() > 0.0) {
          if (scale == RealVect::Unit) {
            levelFAB(iv, indexDist) = -PolyGeom::computeAlpha(volFrac, normal) * a_dx[0];
          }
          else {
            const RealVect unitNormal = Location::unitCellNormal(normal, a_dx);
            const Real     alpha      = PolyGeom::computeAlpha(volFrac, unitNormal);

            levelFAB(iv, indexDist) = -alpha * a_dx[0] / (unitNormal / scale).vectorLength();
          }
        }
      }
    };

    BoxLoops::loop<D_DECL(1, 1, 1)>(outputBox, ebMomentKernel);
    CH_STOP(t5);

    // At this point we want to fill one layer of ghost cells OUTSIDE the domain.
    CH_START(t6);
    if (a_numGhost > 0) {
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          const IntVect shift = sign(flip(sit())) * BASISV(dir); // => +1 for Lo side and -1 for high side.

          // Get the layer of cells immediately outside this box.
          const Box domainBox   = a_domain.domainBox();
          const Box validBox    = outputBox & domainBox;
          const Box boundaryBox = adjCellBox(validBox, dir, sit(), 1);

          if (!(domainBox.contains(boundaryBox))) {
            auto ghostCopyKernel = [&](const IntVect& iv) -> void {
              for (int comp = 0; comp < numCompTotal; comp++) {
                levelFAB(iv, comp) = levelFAB(iv + shift, comp);
              }
            };

            BoxLoops::loop<D_DECL(1, 1, 1)>(boundaryBox, ghostCopyKernel);
          }
        }
      }
    }
    CH_STOP(t6);
  }

  // A spacing that differs between directions is written as Chombo's anisotropic format, which visualization tools
  // read as a vector spacing and ratio; the same spacing in every direction keeps the plain format.
  int success = 0;

  if (scale == RealVect::Unit) {
    success = writeLevel(a_handleH5,
                         a_level,
                         levelData,
                         a_dx[0],
                         a_dt,
                         a_time,
                         a_domain.domainBox(),
                         a_refRatio,
                         a_numGhost * IntVect::Unit,
                         Interval(0, numCompTotal - 1));
  }
  else {
    success = writeLevel(a_handleH5,
                         a_level,
                         levelData,
                         a_dx,
                         a_dt,
                         a_time,
                         a_domain.domainBox(),
                         a_refRatio * IntVect::Unit,
                         a_numGhost * IntVect::Unit,
                         Interval(0, numCompTotal - 1));
  }

  if (success != 0) {
    MayDay::Error("DischargeIO::writeEBHDF5 -- error in writeLevel");
  }
}
#endif

#ifdef CH_USE_HDF5
void
DischargeIO::writeEBHDF5(const std::string&                   a_filename,
                         const Vector<std::string>&           a_variableNames,
                         const Vector<DisjointBoxLayout>&     a_grids,
                         const Vector<LevelData<EBCellFAB>*>& a_data,
                         const Vector<ProblemDomain>&         a_domains,
                         const Vector<RealVect>&              a_dx,
                         const Vector<int>&                   a_refinementRatios,
                         const Real                           a_dt,
                         const Real                           a_time,
                         const RealVect&                      a_probLo,
                         const bool                           a_useProbLo,
                         const int                            a_numLevels,
                         const int                            a_numGhost) noexcept
{
  CH_TIME("DischargeIO::writeEBHDF5");

  // Basic assertions to make sure the input makes sense.
  CH_assert(a_numLevels > 0);
  CH_assert(a_numGhost >= 0);
  CH_assert(a_grids.size() >= a_numLevels);
  CH_assert(a_data.size() >= a_numLevels);
  CH_assert(a_refinementRatios.size() >= a_numLevels - 1);

  // Write header.
#ifdef CH_MPI
  MPI_Barrier(Chombo_MPI::comm);
#endif
  HDF5Handle handle(a_filename, HDF5Handle::CREATE);

  // write header data
  DischargeIO::writeEBHDF5Header(handle, a_numLevels, a_probLo, a_useProbLo, a_variableNames);

  // Write levfle-by-level
  for (int lvl = 0; lvl < a_numLevels; lvl++) {
    const int refRat = (lvl < a_numLevels) ? a_refinementRatios[lvl] : 1;
    DischargeIO::writeEBHDF5Level(handle,
                                  *a_data[lvl],
                                  a_domains[lvl],
                                  a_dx[lvl],
                                  a_dt,
                                  a_time,
                                  lvl,
                                  refRat,
                                  a_numGhost);
  }

#ifdef CH_MPI
  MPI_Barrier(Chombo_MPI::comm);
#endif
  handle.close();
}
#endif

#ifdef CH_USE_HDF5
void
DischargeIO::writeH5Table(HDF5Handle&             a_handle,
                          const std::string&      a_name,
                          const std::vector<int>& a_values,
                          const int               a_columns)
{
  CH_TIME("DischargeIO::writeH5Table");

  if (a_columns <= 0 || a_values.size() % a_columns != 0) {
    MayDay::Error("DischargeIO::writeH5Table - the values are not a whole number of rows");
  }

  const hsize_t numRows = a_values.size() / a_columns;

  if (numRows == 0) {
    return;
  }

  const hsize_t dims[2] = {numRows, static_cast<hsize_t>(a_columns)};

  const hid_t space   = H5Screate_simple(2, dims, nullptr);
  const hid_t dataset = H5Dcreate2(a_handle.groupID(),
                                   a_name.c_str(),
                                   H5T_NATIVE_INT,
                                   space,
                                   H5P_DEFAULT,
                                   H5P_DEFAULT,
                                   H5P_DEFAULT);

  if (dataset < 0) {
    MayDay::Error(("DischargeIO::writeH5Table - could not create dataset '" + a_name + "'").c_str());
  }

  if (procID() == 0) {
    if (H5Dwrite(dataset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, a_values.data()) < 0) {
      MayDay::Error(("DischargeIO::writeH5Table - could not write dataset '" + a_name + "'").c_str());
    }
  }

  H5Dclose(dataset);
  H5Sclose(space);
}

std::vector<int>
DischargeIO::readH5Table(HDF5Handle& a_handle, const std::string& a_name, const int a_columns)
{
  CH_TIME("DischargeIO::readH5Table");

  std::vector<int> values;

  if (H5Lexists(a_handle.groupID(), a_name.c_str(), H5P_DEFAULT) <= 0) {
    return values;
  }

  const hid_t dataset = H5Dopen2(a_handle.groupID(), a_name.c_str(), H5P_DEFAULT);

  if (dataset < 0) {
    MayDay::Error(("DischargeIO::readH5Table - could not open dataset '" + a_name + "'").c_str());
  }

  const hid_t space = H5Dget_space(dataset);

  if (space < 0) {
    MayDay::Error(("DischargeIO::readH5Table - could not read the shape of dataset '" + a_name + "'").c_str());
  }

  hsize_t dims[2] = {0, 0};

  if (H5Sget_simple_extent_ndims(space) != 2) {
    MayDay::Error(("DischargeIO::readH5Table - dataset '" + a_name + "' is not a table").c_str());
  }

  H5Sget_simple_extent_dims(space, dims, nullptr);

  if (dims[1] != static_cast<hsize_t>(a_columns)) {
    MayDay::Error(("DischargeIO::readH5Table - dataset '" + a_name + "' has another number of columns").c_str());
  }

  values.resize(dims[0] * dims[1]);

  if (H5Dread(dataset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) < 0) {
    MayDay::Error(("DischargeIO::readH5Table - could not read dataset '" + a_name + "'").c_str());
  }

  H5Sclose(space);
  H5Dclose(dataset);

  return values;
}

void
DischargeIO::writeH5Text(HDF5Handle& a_handle, const std::string& a_name, const std::string& a_text)
{
  CH_TIME("DischargeIO::writeH5Text");

  if (a_text.empty()) {
    return;
  }

  const hsize_t dims[1] = {a_text.size()};

  const hid_t space   = H5Screate_simple(1, dims, nullptr);
  const hid_t dataset = H5Dcreate2(a_handle.groupID(),
                                   a_name.c_str(),
                                   H5T_NATIVE_CHAR,
                                   space,
                                   H5P_DEFAULT,
                                   H5P_DEFAULT,
                                   H5P_DEFAULT);

  if (dataset < 0) {
    MayDay::Error(("DischargeIO::writeH5Text - could not create dataset '" + a_name + "'").c_str());
  }

  if (procID() == 0) {
    if (H5Dwrite(dataset, H5T_NATIVE_CHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, a_text.data()) < 0) {
      MayDay::Error(("DischargeIO::writeH5Text - could not write dataset '" + a_name + "'").c_str());
    }
  }

  H5Dclose(dataset);
  H5Sclose(space);
}

std::string
DischargeIO::readH5Text(HDF5Handle& a_handle, const std::string& a_name)
{
  CH_TIME("DischargeIO::readH5Text");

  std::string text;

  if (H5Lexists(a_handle.groupID(), a_name.c_str(), H5P_DEFAULT) <= 0) {
    return text;
  }

  const hid_t dataset = H5Dopen2(a_handle.groupID(), a_name.c_str(), H5P_DEFAULT);

  if (dataset < 0) {
    MayDay::Error(("DischargeIO::readH5Text - could not open dataset '" + a_name + "'").c_str());
  }

  const hid_t space = H5Dget_space(dataset);

  if (space < 0 || H5Sget_simple_extent_ndims(space) != 1) {
    MayDay::Error(("DischargeIO::readH5Text - dataset '" + a_name + "' is not a text").c_str());
  }

  hsize_t dims[1] = {0};

  H5Sget_simple_extent_dims(space, dims, nullptr);

  text.resize(dims[0]);

  if (H5Dread(dataset, H5T_NATIVE_CHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) < 0) {
    MayDay::Error(("DischargeIO::readH5Text - could not read dataset '" + a_name + "'").c_str());
  }

  H5Sclose(space);
  H5Dclose(dataset);

  return text;
}

void
DischargeIO::writeEBHDF5(const EBAMRCellData& a_data, const std::string& a_file)
{
  CH_TIME("DischargeIO::writeEBHDF5(debug)");

  Vector<LevelData<EBCellFAB>*> raw(a_data.size());

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    raw[lvl] = &(*a_data[lvl]);
  }

  writeEBAMRname(&raw, a_file.c_str());
}

void
DischargeIO::writeCheckpointVariables(HDF5Handle&                                     a_handle,
                                      const std::string&                              a_name,
                                      const std::vector<const LevelData<EBCellFAB>*>& a_data,
                                      const std::vector<std::string>&                 a_variableNames,
                                      const EBISLayout&                               a_ebisl)
{
  CH_TIME("DischargeIO::writeCheckpointVariables");

  CH_assert(a_data.size() > 0);

  const DisjointBoxLayout& dbl  = a_data[0]->disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  int numComp = 0;

  for (const auto& data : a_data) {
    if (!(data->disjointBoxLayout() == dbl)) {
      MayDay::Error("DischargeIO::writeCheckpointVariables - all variables must have the same box layout");
    }

    numComp += data->nComp();
  }

  if (static_cast<int>(a_variableNames.size()) != numComp) {
    MayDay::Error("DischargeIO::writeCheckpointVariables - one name is needed per component");
  }

  LevelData<EBCellFAB> variables(dbl, numComp, IntVect::Zero, EBCellFactory(a_ebisl));

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din    = dit[mybox];
    const Box&       box    = dbl[din];
    int              offset = 0;

    for (const auto& data : a_data) {
      const int nComp = data->nComp();

      variables[din].copy(box, Interval(offset, offset + nComp - 1), box, (*data)[din], Interval(0, nComp - 1));

      offset += nComp;
    }
  }

  write(a_handle, variables, a_name);

  // The component names go into the attribute group of the data set.
  HDF5HeaderData header;

  for (int comp = 0; comp < numComp; comp++) {
    header.m_string["component_" + std::to_string(comp)] = a_variableNames[comp];
  }

  const std::string group = a_handle.getGroup();

  a_handle.setGroup(group + "/" + a_name + "_attributes");
  header.writeToFile(a_handle);
  a_handle.setGroup(group);
}

void
DischargeIO::readCheckpointVariables(HDF5Handle&                               a_handle,
                                     const std::string&                        a_name,
                                     const std::vector<LevelData<EBCellFAB>*>& a_data,
                                     const std::vector<std::string>&           a_variableNames,
                                     const EBISLayout&                         a_ebisl)
{
  CH_TIME("DischargeIO::readCheckpointVariables");

  CH_assert(a_data.size() > 0);

  const DisjointBoxLayout& dbl  = a_data[0]->disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  for (const auto& data : a_data) {
    if (!(data->disjointBoxLayout() == dbl)) {
      MayDay::Error("DischargeIO::readCheckpointVariables - all variables must have the same box layout");
    }
  }

  // Read the component names and the number of components of the data set.
  HDF5HeaderData header;

  const std::string group = a_handle.getGroup();

  a_handle.setGroup(group + "/" + a_name + "_attributes");
  header.readFromFile(a_handle);
  a_handle.setGroup(group);

  const int numComp = header.m_int["comps"];

  // Component in the data set of every component of a_data.
  std::vector<int> fileComps;

  for (const auto& name : a_variableNames) {
    int fileComp = -1;

    for (int comp = 0; comp < numComp; comp++) {
      if (header.m_string["component_" + std::to_string(comp)] == name) {
        fileComp = comp;
      }
    }

    if (fileComp < 0) {
      MayDay::Error(
        ("DischargeIO::readCheckpointVariables - variable '" + name + "' is not in '" + a_name + "'").c_str());
    }

    fileComps.push_back(fileComp);
  }

  LevelData<EBCellFAB> variables(dbl, numComp, IntVect::Zero, EBCellFactory(a_ebisl));

  read<EBCellFAB>(a_handle, variables, a_name, dbl, Interval(0, numComp - 1), false);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din  = dit[mybox];
    const Box&       box  = dbl[din];
    int              comp = 0;

    for (const auto& data : a_data) {
      for (int icomp = 0; icomp < data->nComp(); icomp++) {
        (*data)[din].copy(box, Interval(icomp, icomp), box, variables[din], Interval(fileComps[comp], fileComps[comp]));

        comp++;
      }
    }
  }
}
#endif

#include <CD_NamespaceFooter.H>
