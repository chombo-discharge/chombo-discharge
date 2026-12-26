/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RunLog.H
 * @brief  Declaration of a log of the run segments in an output directory.
 * @author Robert Marskar
 */

#ifndef CD_RUNLOG_H
#define CD_RUNLOG_H

// Std includes
#include <string>
#include <vector>

// Chombo includes
#include <REAL.H>

// Our includes
#include <CD_Case.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Append-only log of the run segments in an output directory.
 * @details Every launch of a simulation is a numbered run segment. The log is the file run.log in the output directory,
 * with one JSON object per line. Rank 0 appends every record and closes the file after it, so the log is complete up
 * to the last record even if the run is killed. The other ranks write nothing.
 */
class RunLog
{
public:
  /**
   * @brief Disallowed default constructor.
   */
  RunLog() = delete;

  /**
   * @brief Constructor.
   * @param[in] a_outputDirectory Output directory that holds run.log.
   * @param[in] a_segment         Number of the run segment of this launch.
   */
  RunLog(const std::string& a_outputDirectory, const int a_segment) noexcept;

  /**
   * @brief Disallowed copy constructor.
   * @param[in] a_other Other log.
   */
  RunLog(const RunLog& a_other) = delete;

  /**
   * @brief Disallowed move constructor.
   * @param[in] a_other Other log.
   */
  RunLog(RunLog&& a_other) = delete;

  /**
   * @brief Destructor.
   */
  ~RunLog() noexcept;

  /**
   * @brief Disallowed copy assignment.
   * @param[in] a_other Other log.
   * @return Never returns.
   */
  RunLog&
  operator=(const RunLog& a_other) = delete;

  /**
   * @brief Disallowed move assignment.
   * @param[in] a_other Other log.
   * @return Never returns.
   */
  RunLog&
  operator=(RunLog&& a_other) = delete;

  /**
   * @brief Get the number of the run segment that a new launch in an output directory gets.
   * @details One more than the largest segment number in run.log and in the names of the segment directories in pout/
   * and superseded/, or 0 if there is none. Rank 0 reads the directory and broadcasts the number, so all ranks must
   * call this together.
   * @param[in] a_outputDirectory Output directory.
   * @return Number of the new run segment.
   */
  static int
  findNewSegment(const std::string& a_outputDirectory) noexcept;

  /**
   * @brief Get the number of the run segment of this launch.
   * @return m_segment
   */
  int
  getSegment() const noexcept;

  /**
   * @brief Record the start of the run segment.
   * @param[in] a_inputFile      Input file of the launch.
   * @param[in] a_restart        True if the segment restarts from a checkpoint file.
   * @param[in] a_parentSegment  Segment that wrote the checkpoint file, or a negative number if it is not known.
   * @param[in] a_checkpointFile Checkpoint file the segment restarts from.
   * @param[in] a_step           Time step of the checkpoint file.
   * @param[in] a_time           Simulation time of the checkpoint file.
   */
  void
  segmentStart(const std::string& a_inputFile,
               const bool         a_restart,
               const int          a_parentSegment,
               const std::string& a_checkpointFile,
               const int          a_step,
               const Real         a_time) const noexcept;

  /**
   * @brief Record a file that this segment wrote.
   * @param[in] a_kind Kind of file, such as "plot" or "checkpoint".
   * @param[in] a_file Name of the file.
   * @param[in] a_step Time step.
   * @param[in] a_time Simulation time.
   */
  void
  outputFile(const std::string& a_kind, const std::string& a_file, const int a_step, const Real a_time) const noexcept;

  /**
   * @brief Record a regrid.
   * @param[in] a_step        Time step.
   * @param[in] a_time        Simulation time.
   * @param[in] a_finestLevel Finest grid level after the regrid.
   */
  void
  regrid(const int a_step, const Real a_time, const int a_finestLevel) const noexcept;

  /**
   * @brief Record the files of earlier segments that this segment superseded.
   * @param[in] a_policy    What was done with the files: "move", "keep" or "delete".
   * @param[in] a_directory Directory the files were moved to, for the policy "move".
   * @param[in] a_files     The superseded files.
   */
  void
  superseded(const std::string&              a_policy,
             const std::string&              a_directory,
             const std::vector<std::string>& a_files) const noexcept;

  /**
   * @brief Record the parameter table of the run segment, see Case::parameters().
   * @param[in] a_file    The file the table was written to, relative to the output directory.
   * @param[in] a_changes Differences from the table of the checkpoint the segment restarts from, see changes(), or null
   * if the segment does not restart from a checkpoint with a table.
   */
  void
  parameters(const std::string& a_file, const Case::Json& a_changes) const noexcept;

  /**
   * @brief Record that the parameter table changed while running, because the case file changed.
   * @param[in] a_step    Time step after which the case was read again.
   * @param[in] a_time    Simulation time.
   * @param[in] a_changes Differences from the previous table, see changes().
   */
  void
  parametersChanged(const int a_step, const Real a_time, const Case::Json& a_changes) const noexcept;

  /**
   * @brief The differences between two parameter tables.
   * @details Each value that differs is keyed by its JSON pointer, with the value in each table, or null where a table
   * does not hold it.
   * @param[in] a_from Earlier table.
   * @param[in] a_to   Later table.
   * @return An object of {"from": ..., "to": ...} by JSON pointer; empty if the tables are equal.
   */
  static Case::Json
  changes(const Case::Json& a_from, const Case::Json& a_to);

  /**
   * @brief Record the end of the run segment.
   * @param[in] a_reason  Why the segment ended.
   * @param[in] a_step    Final time step.
   * @param[in] a_time    Final simulation time.
   * @param[in] a_message Error message if the segment was aborted, otherwise empty.
   */
  void
  segmentEnd(const std::string& a_reason,
             const int          a_step,
             const Real         a_time,
             const std::string& a_message) const noexcept;

protected:
  /**
   * @brief Path of run.log.
   */
  std::string m_file;

  /**
   * @brief Number of the run segment of this launch.
   */
  int m_segment;

  /**
   * @brief Append one record to run.log.
   * @details Only rank 0 writes. The record is one line of JSON.
   * @param[in] a_record Record as a JSON string.
   */
  void
  append(const std::string& a_record) const noexcept;
};

#include <CD_NamespaceFooter.H>

#endif
