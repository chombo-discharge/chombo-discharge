/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RunLog.cpp
 * @brief  Implementation of CD_RunLog.H
 * @author Robert Marskar
 */

// Std includes
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <system_error>

// Chombo includes
#include <SPMD.H>
#include <MayDay.H>

// Our includes
#include <nlohmann/json.hpp>
#include <CD_RunLog.H>
#include <CD_DischargeIO.H>
#include <CD_NamespaceHeader.H>

namespace {
/**
 * @brief The current date and time, in UTC, as an ISO 8601 string.
 * @return The date and time.
 */
std::string
currentTime() noexcept
{
  const std::time_t now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());

  std::tm utc{};

  gmtime_r(&now, &utc);

  std::ostringstream stream;

  stream << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ");

  return stream.str();
}
} // namespace

RunLog::RunLog(const std::string& a_outputDirectory, const int a_segment) noexcept
{
  CH_TIME("RunLog::RunLog");

  m_file    = (std::filesystem::path(a_outputDirectory) / "run.log").string();
  m_segment = a_segment;
}

RunLog::~RunLog() noexcept
{}

int
RunLog::findNewSegment(const std::string& a_outputDirectory) noexcept
{
  CH_TIME("RunLog::findNewSegment");

  int newSegment = 0;

  if (procID() == 0) {
    int largest = -1;

    // The segments recorded in run.log. Lines that are not JSON objects with a segment number are skipped.
    std::ifstream log((std::filesystem::path(a_outputDirectory) / "run.log").string());

    std::string line;

    while (std::getline(log, line)) {
      const nlohmann::json record = nlohmann::json::parse(line, nullptr, false);

      if (record.is_object() && record.contains("segment") && record["segment"].is_number_integer()) {
        largest = std::max(largest, record["segment"].get<int>());
      }
    }

    // The segments that have a directory of pout files, which a launch makes before it writes to run.log.
    const std::filesystem::path poutDirectory = std::filesystem::path(a_outputDirectory) / "pout";
    const std::string           prefix        = "segment_";

    std::error_code error;

    if (std::filesystem::is_directory(poutDirectory, error)) {
      for (const auto& entry : std::filesystem::directory_iterator(poutDirectory, error)) {
        const std::string name = entry.path().filename().string();

        if (name.compare(0, prefix.size(), prefix) == 0) {
          const std::string number = name.substr(prefix.size());

          if (!number.empty() && number.find_first_not_of("0123456789") == std::string::npos) {
            largest = std::max(largest, std::stoi(number));
          }
        }
      }
    }

    newSegment = largest + 1;
  }

#ifdef CH_MPI
  MPI_Bcast(&newSegment, 1, MPI_INT, 0, Chombo_MPI::comm);
#endif

  return newSegment;
}

int
RunLog::getSegment() const noexcept
{
  return m_segment;
}

void
RunLog::segmentStart(const std::string& a_inputFile,
                     const bool         a_restart,
                     const int          a_parentSegment,
                     const std::string& a_checkpointFile,
                     const int          a_step,
                     const Real         a_time) const noexcept
{
  CH_TIME("RunLog::segmentStart");

  nlohmann::json record;

  record["record"]     = "segment_start";
  record["segment"]    = m_segment;
  record["wall_time"]  = currentTime();
  record["git_hash"]   = DischargeIO::gitHash();
  record["input_file"] = a_inputFile;
  record["ranks"]      = numProc();

  // The executable, where the operating system tells it.
  std::error_code             error;
  const std::filesystem::path executable = std::filesystem::read_symlink("/proc/self/exe", error);

  record["executable"] = error ? std::string() : executable.string();

#ifdef _OPENMP
  record["threads"] = omp_get_max_threads();
#else
  record["threads"] = 1;
#endif

  if (a_restart) {
    nlohmann::json restart;

    restart["checkpoint"] = a_checkpointFile;
    restart["step"]       = a_step;
    restart["time"]       = a_time;

    if (a_parentSegment >= 0) {
      restart["parent_segment"] = a_parentSegment;
    }
    else {
      restart["parent_segment"] = nullptr;
    }

    record["restart"] = restart;
  }
  else {
    record["restart"] = nullptr;
  }

  this->append(record.dump());
}

void
RunLog::outputFile(const std::string& a_kind,
                   const std::string& a_file,
                   const int          a_step,
                   const Real         a_time) const noexcept
{
  CH_TIME("RunLog::outputFile");

  nlohmann::json record;

  record["record"]  = "file";
  record["segment"] = m_segment;
  record["kind"]    = a_kind;
  record["file"]    = a_file;
  record["step"]    = a_step;
  record["time"]    = a_time;

  this->append(record.dump());
}

void
RunLog::regrid(const int a_step, const Real a_time, const int a_finestLevel) const noexcept
{
  CH_TIME("RunLog::regrid");

  nlohmann::json record;

  record["record"]       = "regrid";
  record["segment"]      = m_segment;
  record["step"]         = a_step;
  record["time"]         = a_time;
  record["finest_level"] = a_finestLevel;

  this->append(record.dump());
}

void
RunLog::superseded(const std::string&              a_policy,
                   const std::string&              a_directory,
                   const std::vector<std::string>& a_files) const noexcept
{
  CH_TIME("RunLog::superseded");

  nlohmann::json record;

  record["record"]  = "superseded";
  record["segment"] = m_segment;
  record["policy"]  = a_policy;
  record["files"]   = a_files;

  if (a_policy == "move") {
    record["directory"] = a_directory;
  }

  this->append(record.dump());
}

void
RunLog::segmentEnd(const std::string& a_reason,
                   const int          a_step,
                   const Real         a_time,
                   const std::string& a_message) const noexcept
{
  CH_TIME("RunLog::segmentEnd");

  nlohmann::json record;

  record["record"]    = "segment_end";
  record["segment"]   = m_segment;
  record["wall_time"] = currentTime();
  record["reason"]    = a_reason;
  record["step"]      = a_step;
  record["time"]      = a_time;

  if (!a_message.empty()) {
    record["message"] = a_message;
  }

  this->append(record.dump());
}

void
RunLog::append(const std::string& a_record) const noexcept
{
  CH_TIME("RunLog::append");

  if (procID() == 0) {
    std::ofstream log(m_file, std::ios::app);

    if (!log) {
      MayDay::Warning(("RunLog::append - could not open '" + m_file + "'").c_str());
    }
    else {
      log << a_record << '\n';
    }
  }
}

#include <CD_NamespaceFooter.H>
