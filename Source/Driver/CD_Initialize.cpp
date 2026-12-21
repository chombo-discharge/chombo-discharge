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
#include <csignal>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <system_error>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <unistd.h>
#include <vector>

// Chombo includes
#include <parstream.H>
#include <CH_Timer.H>
#include <MayDay.H>
#include <SPMD.H>

// Our includes
#include <CD_Initialize.H>
#include <CD_DischargeIO.H>
#include <CD_Driver.H>
#include <CD_Random.H>
#include <CD_FieldSolver.H>
#include <CD_CdrSolver.H>
#include <CD_ItoSolver.H>
#include <CD_RtSolver.H>
#include <CD_SurfaceODESolver.H>
#include <CD_MeshODESolver.H>
#include <CD_TracerParticleSolver.H>
#include <CD_TracerParticle.H>
#include <CD_TimeStepper.H>
#include <CD_CellTagger.H>
#include <CD_RunLog.H>
#include <CD_NamespaceHeader.H>

std::string dischargeInputFile;

const Options* dischargeApplicationOptions = nullptr;
ParmParse*     dischargeParser;
Case*          dischargeCase       = nullptr;
int            dischargeRunSegment = -1;
bool           dischargeCheckOnly  = false;
std::string    dischargeCheckDirectory;

namespace {

/**
 * @brief Remove the temporary directory of a check, if there is one.
 */
void
removeCheckDirectory() noexcept
{
  if (!(dischargeCheckDirectory.empty())) {
    std::error_code error;

    std::filesystem::remove_all(dischargeCheckDirectory, error);
  }
}

/**
 * @brief Remove the temporary directory of a check, and end the process with the signal it received.
 * @param[in] a_signal The signal.
 */
void
removeCheckDirectoryAndRaise(const int a_signal) noexcept
{
  removeCheckDirectory();

  std::signal(a_signal, SIG_DFL);
  std::raise(a_signal);
}
} // namespace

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

  // The input file is a case, a file ending in .json: the remaining arguments are overrides of the form path=value.
  const std::string jsonSuffix = ".json";

  // 'schema' writes the schema of a case for this build to standard output, and ends the run.
  if (argc >= 2 && std::string(argv[1]) == "schema") {
    if (procID() == 0) {
      Case::Json schema = Case::schema();

      schema["properties"]["driver"]   = Driver::options().schema();
      schema["properties"]["mesh"]     = AmrMesh::options().schema();
      schema["properties"]["random"]   = Random::options().schema();
      schema["properties"]["geometry"] = ComputationalGeometry::options().schema();

      schema["properties"]["integrals"]["additionalProperties"] = Driver::integralOptions().schema();

      if (dischargeApplicationOptions != nullptr) {
        schema["properties"]["app"] = dischargeApplicationOptions->schema();
      }

      // Blocks whose class is chosen by their 'type' key, such as stepper.field, are described by the schema of each
      // class, and so are the blocks that one class always takes, such as stepper.surface.
      std::vector<const Options*> typedTables;

      for (const std::string& name : FieldSolver::registry().names()) {
        typedTables.push_back(&FieldSolver::registry().options(name));
      }

      for (const std::string& name : CdrSolver::registry().names()) {
        typedTables.push_back(&CdrSolver::registry().options(name));
      }

      for (const std::string& name : ItoSolver::registry().names()) {
        typedTables.push_back(&ItoSolver::registry().options(name));
      }

      for (const std::string& name : RtSolver::registry().names()) {
        typedTables.push_back(&RtSolver::registry().options(name));
      }

      for (const std::string& name : TimeStepper::registry().names()) {
        if (TimeStepper::registry().hasOptions(name)) {
          typedTables.push_back(&TimeStepper::registry().options(name));
        }
      }

      for (const std::string& name : CellTagger::registry().names()) {
        if (CellTagger::registry().hasOptions(name)) {
          typedTables.push_back(&CellTagger::registry().options(name));
        }
      }

      typedTables.push_back(&SurfaceODESolver<1>::options());
      typedTables.push_back(&MeshODESolver::options());
      typedTables.push_back(&TracerParticleSolver<TracerParticle>::options());

      for (const Options* table : typedTables) {
        Case::Json def = table->schema();

        def["properties"]["type"] = {{"const", table->name()}, {"description", "The class of the block."}};

        schema["$defs"][table->name()] = def;
      }

      std::cout << schema.dump(2) << std::endl;
    }

#if defined(CH_USE_PETSC)
    PetscFinalize();
#elif defined(CH_MPI)
    MPI_Finalize();
#endif

    std::exit(0);
  }

  // Some Chombo classes query ParmParse for settings of their own. They find an empty table, and take their defaults.
  dischargeParser = new ParmParse(0, nullptr, nullptr, nullptr);

  // 'run' and 'check' name what the launch does with the case that follows. Without them, the case is run.
  int first = 1;

  if (argc >= 2 && (std::string(argv[1]) == "run" || std::string(argv[1]) == "check")) {
    dischargeCheckOnly = (std::string(argv[1]) == "check");

    first = 2;
  }

  if (argc > first) {
    dischargeInputFile = argv[first];

    std::vector<std::string> overrides(argv + first + 1, argv + argc);

    // A check sets the run up on the coarsest level, without plot or checkpoint files, in a temporary directory that
    // every rank names the same.
    if (dischargeCheckOnly) {
      int id = static_cast<int>(getpid());

#ifdef CH_MPI
      MPI_Bcast(&id, 1, MPI_INT, 0, Chombo_MPI::comm);
#endif

      dischargeCheckDirectory = (std::filesystem::temp_directory_path() / ("discharge-check-" + std::to_string(id)))
                                  .string();

      // The directory is removed also if the check stops the run.
      std::signal(SIGABRT, removeCheckDirectoryAndRaise);
      std::signal(SIGTERM, removeCheckDirectoryAndRaise);
      std::atexit(removeCheckDirectory);

      for (const std::string& setting : {"driver.output_directory=" + dischargeCheckDirectory,
                                         std::string("driver.max_steps=0"),
                                         std::string("driver.restart=0"),
                                         std::string("driver.initial_regrids=0"),
                                         std::string("driver.plot_interval=-1"),
                                         std::string("driver.checkpoint_interval=-1"),
                                         std::string("mesh.max_sim_depth=0"),
                                         std::string("mesh.max_eb_depth=0")}) {
        overrides.emplace_back(setting);
      }
    }

    if (dischargeInputFile.size() > jsonSuffix.size() &&
        dischargeInputFile.compare(dischargeInputFile.size() - jsonSuffix.size(), jsonSuffix.size(), jsonSuffix) == 0) {
      dischargeCase = new Case(dischargeInputFile, overrides);

      Case::setActive(dischargeCase);

      if (dischargeApplicationOptions != nullptr) {
        dischargeApplicationOptions->validate(applicationBlock(), "app");
      }
    }
    else {
      MayDay::Error(("initialize - '" + dischargeInputFile + "' is not a case: pass a .json file").c_str());
    }
  }
  else {
    dischargeInputFile = "<No file provided>";
  }

  // The run segment of this launch, and the pout files of the segment in a directory of their own in the output
  // directory. This is done before the first output to pout, so that no pout file is opened elsewhere.
  if (dischargeCase != nullptr) {
    const Case::Json  driverBlock     = dischargeCase->block("driver", Driver::options(), "Driver");
    const std::string outputDirectory = Driver::options().value<std::string>(driverBlock, "output_directory");

    dischargeRunSegment = RunLog::findNewSegment(outputDirectory);

#ifdef CH_MPI
    const std::filesystem::path poutDirectory = std::filesystem::path(outputDirectory) / "pout" /
                                                ("segment_" + std::to_string(dischargeRunSegment));

    // The temporary directory of a check is local to each node, so every rank of a check makes it.
    if (procID() == 0 || dischargeCheckOnly) {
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

Case::Json
applicationBlock()
{
  if (dischargeCase == nullptr) {
    MayDay::Error("applicationBlock - this program reads a case: pass a .json file");
  }

  return dischargeCase->has("app") ? dischargeCase->value("app") : Case::Json::object();
}

#if defined(CH_USE_PETSC)
PetscErrorCode
#else
int
#endif
finalize()
{
  Case::setActive(nullptr);

  delete dischargeParser;
  delete dischargeCase;

  dischargeCase = nullptr;

  CH_TIMER_REPORT();

  // A check leaves nothing behind. The directory is local to each node, so every rank removes it once all ranks are
  // done with it.
  if (dischargeCheckOnly) {
#ifdef CH_MPI
    MPI_Barrier(Chombo_MPI::comm);
#endif

    removeCheckDirectory();
  }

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
