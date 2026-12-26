/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DischargeIO.H
 * @brief  Silly, but useful functions that override standard Chombo HDF5 IO.
 * @author Robert Marskar
 */

#ifndef CD_DISCHARGEIO_H
#define CD_DISCHARGEIO_H

// Std includes
#include <cstddef>
#include <string>
#include <vector>
#include <utility>
#include <functional>

// Chombo includes
#include <REAL.H>
#include <RealVect.H>
#include <IntVect.H>
#include <Vector.H>
#include <DisjointBoxLayout.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <ParticleIO.H>
#include <ProblemDomain.H>

// Our includes
#include <CD_EBAMRData.H>
#include <CD_ParticleSoA.H>
#include <CD_ParticleContainer.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Namespace which encapsulates chombo-discharge IO functionality.
 */
namespace DischargeIO {

/**
 * @brief Set whether plot files written by the solvers carry the lower-left corner of the domain in their header.
 * @details The Driver sets this from its use_prob_lo option, so that its own plot files and the solvers' agree.
 * @param[in] a_useProbLo Write the lower-left corner.
 */
void
setUseProbLo(const bool a_useProbLo) noexcept;

/**
 * @brief Whether plot files written by the solvers carry the lower-left corner of the domain in their header.
 * @return The value set with setUseProbLo(), false before.
 */
bool
getUseProbLo() noexcept;
/**
 * @brief Maximum number of particles that a rank writes with one H5Dwrite when writing particles to a checkpoint file.
 * @details The particles are linearized into a buffer of at most this many particles, which is written each time it is
 * full. The default is high enough that every rank writes its particles with one H5Dwrite. Lowering it bounds the
 * memory used while writing, at the cost of more H5Dwrite calls; the file contents do not depend on it.
 */
extern const std::size_t particleBlockSize;

/**
 * @brief Get the git description of the source tree that this executable was compiled from.
 * @details The string is stamped into the library at compile time by Lib/GenerateGitHash.sh, and is
 * the output of 'git describe --tags --always --dirty' -- e.g. "v26.08-26-ge5f3ef39d" or, if the
 * working tree had uncommitted changes, "v26.08-26-ge5f3ef39d-dirty". It is the string "unknown" if
 * the source tree was not a git repository when it was compiled, or if git was not available.
 * @return Git description of the compiled source tree.
 */
std::string
gitHash() noexcept;

/**
 * @brief Number formatting method -- writes big numbers using an input separator. E.g. the number 123456 is written as
 * 123,456
 * @param[in] n Number to format as string with separator
 * @param[in] a_sep    Separator
 * @return Return value
 */
std::string
numberFmt(long long n, char a_sep = ',') noexcept;

/**
 * @brief Number formatting game. This just prints the number 123456 as 123,456
 * @param[in] a_numbers Numbers to format as string with separator
 * @param[in] a_sep     Separator
 * @return Return value
 */
Vector<std::string>
numberFmt(const Vector<long long>& a_numbers, char a_sep = ',') noexcept;

#ifdef CH_USE_HDF5
/**
 * @brief A shameless copy of Chombo's writeEBHDF5 but including the lower-left corner of the physical domain as well.
 * @details User are not supported to call this. Driver will perform calls to writeEBHDF5Header and writeEBHDF5Level
 * @param[in] a_filename         File name
 * @param[in] a_variableNames    Grid variable names
 * @param[in] a_grids            Grids on each AMR level
 * @param[in] a_data             Data on the AMR levels
 * @param[in] a_domains          Grid domains
 * @param[in] a_dx               Grid resolutions in each direction
 * @param[in] a_refinementRatios Refinement ratios
 * @param[in] a_dt               Time step
 * @param[in] a_time             Time
 * @param[in] a_probLo           Lower-left physical corner
 * @param[in] a_useProbLo        Write the lower-left physical corner to the header
 * @param[in] a_numLevels        Number of AMR levels
 * @param[in] a_numGhost         Number of ghost cells included in the output.
 */
void
writeEBHDF5(const std::string&                   a_filename,
            const Vector<std::string>&           a_variableNames,
            const Vector<DisjointBoxLayout>&     a_grids,
            const Vector<LevelData<EBCellFAB>*>& a_data,
            const Vector<ProblemDomain>&         a_domains,
            const Vector<RealVect>&              a_dx,
            const Vector<int>&                   a_refinementRatios,
            Real                                 a_dt,
            Real                                 a_time,
            const RealVect&                      a_probLo,
            bool                                 a_useProbLo,
            int                                  a_numLevels,
            int                                  a_numGhost) noexcept;
#endif

#ifdef CH_USE_HDF5
/**
 * @brief Write HDF5 header to the input handle
 * @param[in,out] a_handleH5 Handle to HDF5 file
 * @param[in] a_numLevels Number of levels to write
 * @param[in] a_probLo Lower-left corner of problem domain
 * @param[in] a_useProbLo Write the lower-left corner of the problem domain to the header
 * @param[in] a_variableNames Variable names
 */
void
writeEBHDF5Header(HDF5Handle&                a_handleH5,
                  int                        a_numLevels,
                  const RealVect&            a_probLo,
                  bool                       a_useProbLo,
                  const Vector<std::string>& a_variableNames) noexcept;

#endif

#ifdef CH_USE_HDF5
/**
 * @brief Write data to output handle. Meant to be called on each level after calling writeEBHDF5 header.
 * @param[in] a_handleH5 Handle to HDF5 data
 * @param[in] a_outputData Data to write
 * @param[in] a_domain Problem domain
 * @param[in] a_dx Grid resolution in each direction
 * @param[in] a_dt Time step
 * @param[in] a_time Time
 * @param[in] a_level AMR level
 * @param[in] a_refRatio Refinement ratio
 * @param[in] a_numGhost Number of ghost cells to fill.
 */
void
writeEBHDF5Level(HDF5Handle&                 a_handleH5,
                 const LevelData<EBCellFAB>& a_outputData,
                 const ProblemDomain&        a_domain,
                 const RealVect&             a_dx,
                 Real                        a_dt,
                 Real                        a_time,
                 int                         a_level,
                 int                         a_refRatio,
                 int                         a_numGhost) noexcept;
#endif

#ifdef CH_USE_HDF5
/**
 * @brief Write a table of integers, identical on every rank, to a dataset in the handle's current group.
 * @details The first rank writes it, the others take part in creating it. A table without rows writes nothing, and
 * readH5Table reads it back as empty. Collective.
 * @param[in,out] a_handle  File.
 * @param[in]     a_name    Name of the dataset.
 * @param[in]     a_values  The table, row by row.
 * @param[in]     a_columns Number of columns. The number of values must be a whole number of rows.
 */
void
writeH5Table(HDF5Handle& a_handle, const std::string& a_name, const std::vector<int>& a_values, const int a_columns);

/**
 * @brief Read a table that writeH5Table wrote, on every rank.
 * @details Aborts if the table has another number of columns. Collective.
 * @param[in,out] a_handle  File, at the group the table was written to.
 * @param[in]     a_name    Name of the dataset.
 * @param[in]     a_columns Number of columns.
 * @return The table, row by row; empty if it has no rows.
 */
std::vector<int>
readH5Table(HDF5Handle& a_handle, const std::string& a_name, const int a_columns);

/**
 * @brief Write a text, identical on every rank, to a dataset of characters in the handle's current group.
 * @details The first rank writes it, the others take part in creating it. An empty text writes nothing, and readH5Text
 * reads it back as empty. Collective.
 * @param[in,out] a_handle File.
 * @param[in]     a_name   Name of the dataset.
 * @param[in]     a_text   The text.
 */
void
writeH5Text(HDF5Handle& a_handle, const std::string& a_name, const std::string& a_text);

/**
 * @brief Read a text that writeH5Text wrote, on every rank.
 * @details Collective.
 * @param[in,out] a_handle File, at the group the text was written to.
 * @param[in]     a_name   Name of the dataset.
 * @return The text; empty if the file has no such dataset.
 */
std::string
readH5Text(HDF5Handle& a_handle, const std::string& a_name);

/**
 * @brief Debugging function for quickly writing EBAMRCellData to HDF5
 * @param[in] a_data Cell-centered EB+AMR data
 * @param[in] a_file File name
 */
void
writeEBHDF5(const EBAMRCellData& a_data, const std::string& a_file);
#endif

/**
 * @brief Write an SoA particle container to an H5Part file (quick visualization).
 * @details Position, id and weight are taken from the container-owned columns and written
 * automatically. The payload datasets are derived declaratively from the optional
 * @c Traits::h5PartColumns tuple (a list of H5Part::Scalar / H5Part::Vector descriptors pairing a
 * dataset name with the selecting payload member pointer(s)); if @c Traits::h5PartColumns is not
 * declared, only id/position/weight are written. Each vector descriptor is written as
 * name-x/name-y/name-z.
 * @param[in] a_filename    File name.
 * @param[in] a_particles   SoA particle container.
 * @param[in] a_shift       Particle position shift (subtracted from the written positions).
 * @param[in] a_time        Physical time.
 * @tparam P      Payload type of the container.
 * @tparam Traits Column descriptor for the payload.
 */
template <typename P, typename Traits>
void
writeH5Part(std::string                         a_filename,
            const ParticleContainer<P, Traits>& a_particles,
            RealVect                            a_shift,
            Real                                a_time) noexcept;

#ifdef CH_USE_HDF5
/**
 * @brief Write checkpointed SoA particles (one level) to HDF5.
 * @details SoA analogue of writeCheckParticlesToHDF(ParticleData<P>): the per-particle HDF5 record is
 * position + weight + the payload h5-column subset (all doubles), via ParticleSoA::h5LinearizeParticle.
 * @param[in,out] a_handle    Handle to HDF5 file.
 * @param[in]     a_particles Per-level SoA particles to checkpoint.
 * @param[in]     a_dataType  String identifier.
 * @tparam P      Payload type of the particles.
 * @tparam Traits Column descriptor for the payload.
 */
template <typename P, typename Traits>
void
writeCheckParticlesToHDF(HDF5Handle&                               a_handle,
                         const LayoutData<ParticleSoA<P, Traits>>& a_particles,
                         const std::string&                        a_dataType);

/**
 * @brief Read checkpointed SoA particles (one level) from HDF5.
 * @details SoA analogue of readCheckParticlesFromHDF(ParticleData<P>): each record is delinearized and
 * appended via ParticleSoA::h5DelinearizeAndAppend. The destination layout must match the checkpoint.
 * @param[in,out] a_handle    Handle to HDF5 file.
 * @param[in,out] a_particles Per-level SoA particles to fill.
 * @param[in]     a_dataType  String identifier.
 * @tparam P      Payload type of the particles.
 * @tparam Traits Column descriptor for the payload.
 */
template <typename P, typename Traits>
void
readCheckParticlesFromHDF(HDF5Handle&                         a_handle,
                          LayoutData<ParticleSoA<P, Traits>>& a_particles,
                          const std::string&                  a_dataType);

/**
 * @brief Write several mesh variables of one level to a checkpoint file as one multi-component data set.
 * @details The variables are copied, in the order given, into the components of one EB data set named a_name. The
 * name of every component is written as the attribute "component_<i>" of the group a_name + "_attributes". All
 * variables must be defined on the same box layout and EBIS layout. Ghost cells are not written.
 * @param[in,out] a_handle        HDF5 file, with its group set to the level.
 * @param[in]     a_name          Name of the data set.
 * @param[in]     a_data          Variables to write.
 * @param[in]     a_variableNames One name per component, in the order of the components of a_data.
 * @param[in]     a_ebisl         EBIS layout of the variables.
 */
void
writeCheckpointVariables(HDF5Handle&                                     a_handle,
                         const std::string&                              a_name,
                         const std::vector<const LevelData<EBCellFAB>*>& a_data,
                         const std::vector<std::string>&                 a_variableNames,
                         const EBISLayout&                               a_ebisl);

/**
 * @brief Read mesh variables of one level from a data set written by writeCheckpointVariables.
 * @details Every component of a_data is looked up by name in the data set and copied from it. A variable that is not in
 * the data set is an error. The valid cells are read; ghost cells are left as they are.
 * @param[in,out] a_handle        HDF5 file, with its group set to the level.
 * @param[in]     a_name          Name of the data set.
 * @param[in,out] a_data          Variables to fill.
 * @param[in]     a_variableNames One name per component, in the order of the components of a_data.
 * @param[in]     a_ebisl         EBIS layout of the variables.
 */
void
readCheckpointVariables(HDF5Handle&                               a_handle,
                        const std::string&                        a_name,
                        const std::vector<LevelData<EBCellFAB>*>& a_data,
                        const std::vector<std::string>&           a_variableNames,
                        const EBISLayout&                         a_ebisl);

/**
 * @brief Write several particle sets of one level, all of the same type and box layout, as one data set.
 * @details The particles are stored box by box, and within a box set by set. The particle count of every box and set is
 * written as the table a_name + ":counts", with one row per box and one column per set. The particle records go in
 * a_name + ":data", and the set names in the attributes "component_<i>" of the group a_name + "_attributes". Every rank
 * writes its particles with one H5Dwrite.
 * @param[in,out] a_handle    HDF5 file, with its group set to the level.
 * @param[in]     a_name      Name of the data set.
 * @param[in]     a_particles Particle sets to write.
 * @param[in]     a_setNames  One name per particle set.
 * @tparam P      Payload type of the particles.
 * @tparam Traits Column descriptor for the payload.
 */
template <typename P, typename Traits>
void
writeCheckpointParticles(HDF5Handle&                                                   a_handle,
                         const std::string&                                            a_name,
                         const std::vector<const LayoutData<ParticleSoA<P, Traits>>*>& a_particles,
                         const std::vector<std::string>&                               a_setNames);

/**
 * @brief Read particle sets of one level from a data set written by writeCheckpointParticles.
 * @details Every set is looked up by name. A set that is not in the data set is an error. The particles are appended
 * to a_particles, whose box layout must be the one the data set was written with.
 * @param[in,out] a_handle    HDF5 file, with its group set to the level.
 * @param[in]     a_name      Name of the data set.
 * @param[in,out] a_particles Particle sets to fill.
 * @param[in]     a_setNames  One name per particle set.
 * @tparam P      Payload type of the particles.
 * @tparam Traits Column descriptor for the payload.
 */
template <typename P, typename Traits>
void
readCheckpointParticles(HDF5Handle&                                             a_handle,
                        const std::string&                                      a_name,
                        const std::vector<LayoutData<ParticleSoA<P, Traits>>*>& a_particles,
                        const std::vector<std::string>&                         a_setNames);
#endif
} // namespace DischargeIO

#include <CD_NamespaceFooter.H>

#include <CD_DischargeIOImplem.H>

#endif
