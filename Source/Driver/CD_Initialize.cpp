/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Initialize.cpp
 * @brief  Implementation of CD_Initialize.H
 * @author Robert Marskar
 */

// Std includes
#if defined(CH_MPI) || defined(CH_USE_PETSC)
#include <mpi.h>
#endif
#include <filesystem>
#include <iostream>
#include <memory>
#include <system_error>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <unistd.h>

// Chombo includes
#include <parstream.H>
#include <CH_Timer.H>
#include <SPMD.H>

// Our includes
#include <CD_Initialize.H>
#include <CD_DischargeIO.H>
#include <CD_RunLog.H>
#include <CD_NamespaceHeader.H>

std::string dischargeInputFile;
ParmParse*  dischargeParser;
int         dischargeRunSegment = -1;

#if defined(CH_USE_PETSC)
PetscErrorCode
#else
void
#endif
initialize(int argc, char* argv[])
{
#if defined(CH_USE_PETSC)
  const PetscErrorCode ierr = PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);
#else
#if defined(CH_MPI)
#ifdef _OPENMP
  // MPI+OpenMP: Initialize with thread support
  int provided;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  if (provided < MPI_THREAD_FUNNELED) {
    std::cerr << "Warning: MPI thread support level insufficient for MPI+OpenMP" << endl;
  }
#else
  // MPI only
  MPI_Init(&argc, &argv);
#endif
#endif
#endif

  if (argc >= 2) {
    dischargeInputFile = argv[1];
    dischargeParser    = new ParmParse(argc - 2, argv + 2, nullptr, argv[1]);
  }
  else {
    dischargeInputFile = "<No file provided>";
  }

  // The run segment of this launch, and the pout files of the segment in a directory of their own in the output
  // directory. This is done before the first output to pout, so that no pout file is opened elsewhere.
  const bool hasOutputDirectory = (argc >= 2) && ParmParse("Driver").contains("output_directory");

  if (hasOutputDirectory) {
    std::string outputDirectory;

    ParmParse("Driver").get("output_directory", outputDirectory);

    dischargeRunSegment = RunLog::findNewSegment(outputDirectory);

#ifdef CH_MPI
    const std::filesystem::path poutDirectory = std::filesystem::path(outputDirectory) / "pout" /
                                                ("segment_" + std::to_string(dischargeRunSegment));

    if (procID() == 0) {
      std::error_code error;

      std::filesystem::create_directories(poutDirectory, error);

      if (error) {
        std::cerr << "initialize - could not create '" << poutDirectory.string() << "'" << endl;
      }
    }

    MPI_Barrier(Chombo_MPI::comm);

    setPoutBaseName((poutDirectory / "pout").string());
#endif
  }

#ifdef _OPENMP
#pragma omp flush
#endif

  char cwd[1024];
  if (getcwd(cwd, sizeof(cwd)) != nullptr) {
    pout() << "\n";
    pout() << "==========================================================================================" << endl;
    pout() << R"(
      _                     _                     _ _          _                          
  ___| |__   ___  _ __ ___ | |__   ___         __| (_)___  ___| |__   __ _ _ __ __ _  ___ 
 / __| '_ \ / _ \| '_ ` _ \| '_ \ / _ \ _____ / _` | / __|/ __| '_ \ / _` | '__/ _` |/ _ \
| (__| | | | (_) | | | | | | |_) | (_) |_____| (_| | \__ \ (__| | | | (_| | | | (_| |  __/
 \___|_| |_|\___/|_| |_| |_|_.__/ \___/       \__,_|_|___/\___|_| |_|\__,_|_|  \__, |\___|
)" << endl;
    pout() << "  Version:           " << DischargeIO::gitHash() << "\n";
    pout() << "  Working directory: " << cwd << "\n";
    pout() << "  Input file:        " << dischargeInputFile << "\n";
    pout() << "  Run command:       ";
    for (int i = 0; i < argc; i++) {
      pout() << argv[i];
      if (i < argc - 1) {
        pout() << " ";
      }
    }
    pout() << "\n";
    pout() << "--------------------------------------------------------------------------------\n";
#ifdef CH_MPI
    pout() << "  MPI:    TRUE (" << numProc() << " ranks";
#ifdef _OPENMP
    int thread_support;
    MPI_Query_thread(&thread_support);
    pout() << ", thread support: ";
    switch (thread_support) {
    case MPI_THREAD_SINGLE:
      pout() << "SINGLE";
      break;
    case MPI_THREAD_FUNNELED:
      pout() << "FUNNELED";
      break;
    case MPI_THREAD_SERIALIZED:
      pout() << "SERIALIZED";
      break;
    case MPI_THREAD_MULTIPLE:
      pout() << "MULTIPLE";
      break;
    default:
      pout() << "UNKNOWN";
      break;
    }
#endif
    pout() << ")\n";
#else
    pout() << "  MPI:    FALSE\n";
#endif
#ifdef _OPENMP
    pout() << "  OpenMP: TRUE (" << omp_get_max_threads() << " threads)\n";
#else
    pout() << "  OpenMP: FALSE\n";
#endif
#ifdef CH_USE_HDF5
    pout() << "  HDF5:   TRUE\n";
#else
    pout() << "  HDF5:   FALSE\n";
#endif
#ifdef CH_USE_PETSC
    pout() << "  PETSc:  TRUE\n";
#else
    pout() << "  PETSc:  FALSE\n";
#endif
    pout() << "==========================================================================================" << endl;
    pout() << endl;
  }

#if defined(CH_USE_PETSC)
  return ierr;
#endif
}

#if defined(CH_USE_PETSC)
PetscErrorCode
#else
int
#endif
finalize()
{
  delete dischargeParser;

  CH_TIMER_REPORT();

#if defined(CH_USE_PETSC)
  return PetscFinalize();
#else
#if defined(CH_MPI)
  MPI_Finalize();
#endif

  return 0;
#endif
}

#include <CD_NamespaceFooter.H>
