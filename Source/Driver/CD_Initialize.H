/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Initialize.H
 * @brief  Declaration of the initialization functions for chombo-discharge
 * @author Robert Marskar
 */

#ifndef CD_INITIALIZE_H
#define CD_INITIALIZE_H

#if defined(_OPENMP) && defined(CH_USE_MEMORY_TRACKING)
#error "OpenMP and memory tracking are not compatible"
#endif

#if defined(CH_USE_PETSC) && !defined(CH_MPI)
#error "USE_PETSC=TRUE requires USE_MPI=TRUE"
#endif

#if defined(CH_USE_PETSC)
#include <petsc.h>
#endif

// Chombo includes
#include <ParmParse.H>

// Our includes
#include <CD_Case.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Empty ParmParse table, for the Chombo classes that query ParmParse for settings of their own.
 */
extern ParmParse* dischargeParser;

/**
 * @brief The case the run reads, or nullptr before initialize().
 */
extern Case* dischargeCase;

/**
 * @brief Global chombo-discharge input file name
 */
extern std::string dischargeInputFile;

/**
 * @brief Options of the app block of a case, or nullptr.
 * @details An application that reads options of its own sets this before initialize(), so that the schema describes
 * the app block and initialize() checks it.
 */
extern const Options* dischargeApplicationOptions;

/**
 * @brief The app block of the case the run reads.
 * @details Applications read their options from it with the table they set as dischargeApplicationOptions. A case
 * without an app block gives an empty block, so that every option takes its default.
 * @return The app block.
 */
Case::Json
applicationBlock();

/**
 * @brief Whether this launch only checks the case.
 * @details Set by initialize() for the command line 'check case.json [path=value ...]'. The run is set up on the
 * coarsest level only, without plot or checkpoint files, in a temporary output directory, and the Driver stops once
 * every class has read its block and the expressions are checked.
 */
extern bool dischargeCheckOnly;

/**
 * @brief Temporary output directory of a check, which finalize() removes, or empty.
 */
extern std::string dischargeCheckDirectory;

/**
 * @brief Number of the run segment of this launch in the output directory, or a negative number if initialize() could
 * not find the output directory.
 */
extern int dischargeRunSegment;

/**
 * @brief chombo-discharge main initialization function.
 * @details This initializes MPI and possibly also PETSc, and reads the case. The command line is one of
 *
 * - 'run case.json [path=value ...]', or 'case.json [path=value ...]': run the case;
 * - 'check case.json [path=value ...]': check the case, see dischargeCheckOnly;
 * - 'schema': write the schema of a case for this build to standard output.
 * @param[in] argc The usual number of arguments on the command line.
 * @param[in] argv[] Usual arguments.
 * @return Exit code (0 on success).
 */
#if defined(CH_USE_PETSC)
PetscErrorCode
initialize(int argc, char* argv[]);
#else
void
initialize(int argc, char* argv[]);
#endif

/**
 * @brief chombo-discharge finalization functions. Exits MPI and writes timer report if called for.
 * @return Exit code (0 on success).
 */
#if defined(CH_USE_PETSC)
PetscErrorCode
finalize();
#else
int
finalize();
#endif

#include <CD_NamespaceFooter.H>

#endif
