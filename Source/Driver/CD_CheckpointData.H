/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CheckpointData.H
 * @brief  Declaration of the data that solvers and time steppers write to, or read from, one level of a checkpoint
 * file.
 * @author Robert Marskar
 */

#ifndef CD_CHECKPOINTDATA_H
#define CD_CHECKPOINTDATA_H

// Std includes
#include <string>
#include <vector>
#include <functional>

// Chombo includes
#include <LevelData.H>
#include <EBCellFAB.H>
#include <LayoutData.H>
#include <RefCountedPtr.H>
#ifdef CH_USE_HDF5
#include <CH_HDF5.H>
#endif

// Our includes
#include <CD_AmrMesh.H>
#include <CD_ParticleSoA.H>
#include <CD_MultiFluidIndexSpace.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief The data of one level of a checkpoint file, declared by the solvers and time steppers that own it.
 * @details Solvers and time steppers declare the mesh variables and particle sets they write or read, each under a
 * name. Driver then writes or reads all of them in one pass, in one of two formats:
 *
 * - The batched format: the mesh variables of one realm and phase go into one multi-component data set, and every
 *   particle set into a data set of its own, through DischargeIO::writeCheckpointVariables and
 *   DischargeIO::writeCheckpointParticles.
 * - The per-variable format: every mesh variable and every particle set goes into a data set of its own, named after
 * it.
 *
 * Both formats use the declared names, so one declaration serves both. An object either writes or reads: the write
 * functions declare data that writeToFile() writes, and the read functions declare data that readFromFile() fills.
 */
class CheckpointData
{
public:
  /**
   * @brief A mesh variable of the level, with the realm and phase it is defined on.
   * @details For writing, m_source points to the data and m_destination is null; for reading, the opposite. m_storage
   * holds the data when it is not owned by a solver, e.g. a copy or an alias made for the checkpoint.
   */
  struct Variable
  {
    /**
     * @brief Name of the variable.
     */
    std::string m_name;

    /**
     * @brief Realm of the variable.
     */
    std::string m_realm;

    /**
     * @brief Phase of the variable.
     */
    phase::which_phase m_phase;

    /**
     * @brief Data that is written. Null when reading.
     */
    const LevelData<EBCellFAB>* m_source;

    /**
     * @brief Data that is read into. Null when writing.
     */
    LevelData<EBCellFAB>* m_destination;

    /**
     * @brief Storage for data that is not owned by a solver. Null otherwise.
     */
    RefCountedPtr<LevelData<EBCellFAB>> m_storage;
  };

  /**
   * @brief Disallowed weak construction.
   */
  CheckpointData() = delete;

  /**
   * @brief Constructor. Declares no data.
   * @param[in] a_amr                  AMR mesh, which provides the box and EBIS layouts of the realms.
   * @param[in] a_level                Grid level.
   * @param[in] a_perVariableFormat    If true, write and read one data set per variable, otherwise the batched format.
   */
  CheckpointData(const RefCountedPtr<AmrMesh>& a_amr, const int a_level, const bool a_perVariableFormat) noexcept;

  /**
   * @brief Disallowed copy constructor.
   * @param[in] a_other Other data.
   */
  CheckpointData(const CheckpointData& a_other) = delete;

  /**
   * @brief Disallowed move constructor.
   * @param[in] a_other Other data.
   */
  CheckpointData(CheckpointData&& a_other) = delete;

  /**
   * @brief Destructor.
   */
  ~CheckpointData() noexcept;

  /**
   * @brief Disallowed copy assignment.
   * @param[in] a_other Other data.
   */
  CheckpointData&
  operator=(const CheckpointData& a_other) = delete;

  /**
   * @brief Disallowed move assignment.
   * @param[in] a_other Other data.
   */
  CheckpointData&
  operator=(CheckpointData&& a_other) = delete;

  /**
   * @brief Get the grid level.
   * @return Grid level.
   */
  int
  getLevel() const noexcept;

  /**
   * @brief Declare a mesh variable that is written.
   * @details The data must stay alive and unchanged until writeToFile() has been called. A variable with more than one
   * component is named a_name + "_" + component in the batched format.
   * @param[in] a_name  Name of the variable. Unique on the level.
   * @param[in] a_realm Realm of the variable.
   * @param[in] a_phase Phase of the variable.
   * @param[in] a_data  Data to write.
   */
  void
  writeVariable(const std::string&          a_name,
                const std::string&          a_realm,
                const phase::which_phase    a_phase,
                const LevelData<EBCellFAB>& a_data) noexcept;

  /**
   * @brief Declare a mesh variable that is written, from storage that this object keeps alive.
   * @param[in] a_name    Name of the variable. Unique on the level.
   * @param[in] a_realm   Realm of the variable.
   * @param[in] a_phase   Phase of the variable.
   * @param[in] a_storage Data to write.
   */
  void
  writeVariable(const std::string&                         a_name,
                const std::string&                         a_realm,
                const phase::which_phase                   a_phase,
                const RefCountedPtr<LevelData<EBCellFAB>>& a_storage) noexcept;

  /**
   * @brief Declare a mesh variable that is read.
   * @details The valid cells of a_data are filled by readFromFile(). In the per-variable format the ghost cells are
   * read as well; in the batched format they are left as they are.
   * @param[in]     a_name  Name of the variable.
   * @param[in]     a_realm Realm of the variable.
   * @param[in]     a_phase Phase of the variable.
   * @param[in,out] a_data  Data to fill.
   */
  void
  readVariable(const std::string&       a_name,
               const std::string&       a_realm,
               const phase::which_phase a_phase,
               LevelData<EBCellFAB>&    a_data) noexcept;

  /**
   * @brief Declare a mesh variable that is read into storage that this object keeps alive.
   * @details Use afterRead() to move the data from the storage to where it belongs.
   * @param[in]     a_name    Name of the variable.
   * @param[in]     a_realm   Realm of the variable.
   * @param[in]     a_phase   Phase of the variable.
   * @param[in,out] a_storage Data to fill.
   */
  void
  readVariable(const std::string&                         a_name,
               const std::string&                         a_realm,
               const phase::which_phase                   a_phase,
               const RefCountedPtr<LevelData<EBCellFAB>>& a_storage) noexcept;

  /**
   * @brief Declare a particle set that is written.
   * @details The particles must stay alive and unchanged until writeToFile() has been called.
   * @param[in] a_name      Name of the particle set. Unique on the level.
   * @param[in] a_particles Particles to write.
   * @tparam P      Payload type of the particles.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  void
  writeParticles(const std::string& a_name, const LayoutData<ParticleSoA<P, Traits>>& a_particles) noexcept;

  /**
   * @brief Declare a particle set that is read.
   * @details The particles read by readFromFile() are appended to a_particles.
   * @param[in]     a_name      Name of the particle set.
   * @param[in,out] a_particles Particles to fill.
   * @tparam P      Payload type of the particles.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  void
  readParticles(const std::string& a_name, LayoutData<ParticleSoA<P, Traits>>& a_particles) noexcept;

  /**
   * @brief Declare an action that readFromFile() runs after it has read all data, in the order the actions were
   * declared.
   * @param[in] a_action Action to run.
   */
  void
  afterRead(const std::function<void()>& a_action) noexcept;

#ifdef CH_USE_HDF5
  /**
   * @brief Write the declared data to a checkpoint file.
   * @param[in,out] a_handle HDF5 file, with its group set to the level.
   */
  void
  writeToFile(HDF5Handle& a_handle) const;

  /**
   * @brief Read the declared data from a checkpoint file, then run the actions declared with afterRead().
   * @param[in,out] a_handle HDF5 file, with its group set to the level.
   */
  void
  readFromFile(HDF5Handle& a_handle);
#endif

protected:
  /**
   * @brief AMR mesh.
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief Grid level.
   */
  int m_level;

  /**
   * @brief If true, one data set per variable, otherwise the batched format.
   */
  bool m_perVariableFormat;

  /**
   * @brief Declared mesh variables, in the order they were declared.
   */
  std::vector<Variable> m_variables;

  /**
   * @brief Names of the declared mesh variables and particle sets.
   */
  std::vector<std::string> m_names;

#ifdef CH_USE_HDF5
  /**
   * @brief Writes or reads of the declared particle sets, in the order they were declared.
   * @details In the per-variable format these also hold the writes and reads of the mesh variables, so that all data
   * sets are written in the order they were declared.
   */
  std::vector<std::function<void(HDF5Handle&)>> m_transfers;
#endif

  /**
   * @brief Actions run by readFromFile() after all data has been read.
   */
  std::vector<std::function<void()>> m_afterRead;

  /**
   * @brief Add a mesh variable, and in the per-variable format its write or read.
   * @param[in] a_variable Variable to add.
   */
  void
  addVariable(const Variable& a_variable) noexcept;

  /**
   * @brief Record the name of a declared mesh variable or particle set.
   * @details A name that is already declared is an error.
   * @param[in] a_name Name of the variable or particle set.
   */
  void
  checkName(const std::string& a_name) noexcept;

  /**
   * @brief Check that the component names of the variables batched into one data set are distinct.
   * @details A name that appears twice is an error.
   * @param[in] a_names Component names of the data set.
   */
  static void
  checkComponentNames(const std::vector<std::string>& a_names) noexcept;

  /**
   * @brief Get the name of the batched data set that holds the mesh variables of a realm and phase.
   * @param[in] a_realm Realm.
   * @param[in] a_phase Phase.
   * @return Name of the data set.
   */
  static std::string
  getGroupName(const std::string& a_realm, const phase::which_phase a_phase) noexcept;

  /**
   * @brief Get the names of the components of a mesh variable in the batched format.
   * @param[in] a_name  Name of the variable.
   * @param[in] a_nComp Number of components of the variable.
   * @return One name per component.
   */
  static std::vector<std::string>
  getComponentNames(const std::string& a_name, const int a_nComp) noexcept;
};

#include <CD_NamespaceFooter.H>

#include <CD_CheckpointDataImplem.H>

#endif
