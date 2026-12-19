/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RunCase.H
 * @brief  Declaration of the entry point that runs a case.
 * @author Robert Marskar
 */

#ifndef CD_RUNCASE_H
#define CD_RUNCASE_H

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Run the case that initialize() read.
 * @details Builds the geometry, the AMR mesh, the time stepper named by stepper.type and the tagger named by
 * stepper.tagger.type, from the classes in TimeStepper::registry() and CellTagger::registry(), and runs the
 * simulation. The app block is checked against dischargeApplicationOptions if an application set them. Aborts if the
 * run reads an input file rather than a case.
 */
void
runCase();

#include <CD_NamespaceFooter.H>

#endif
