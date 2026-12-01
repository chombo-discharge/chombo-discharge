/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CheckpointDataImplem.H
 * @brief  Implementation of CD_CheckpointData.H
 * @author Robert Marskar
 */

#ifndef CD_CHECKPOINTDATAIMPLEM_H
#define CD_CHECKPOINTDATAIMPLEM_H

// Our includes
#include <CD_CheckpointData.H>
#include <CD_DischargeIO.H>
#include <CD_NamespaceHeader.H>

template <typename P, typename Traits>
void
CheckpointData::writeParticles(const std::string&                        a_name,
                               const LayoutData<ParticleSoA<P, Traits>>& a_particles) noexcept
{
  this->checkName(a_name);

#ifdef CH_USE_HDF5
  const LayoutData<ParticleSoA<P, Traits>>* particles         = &a_particles;
  const bool                                perVariableFormat = m_perVariableFormat;

  m_transfers.emplace_back([particles, a_name, perVariableFormat](HDF5Handle& a_handle) -> void {
    if (perVariableFormat) {
      DischargeIO::writeCheckParticlesToHDF(a_handle, *particles, a_name);
    }
    else {
      DischargeIO::writeCheckpointParticles<P, Traits>(a_handle, a_name, {particles}, {a_name});
    }
  });
#endif
}

template <typename P, typename Traits>
void
CheckpointData::readParticles(const std::string& a_name, LayoutData<ParticleSoA<P, Traits>>& a_particles) noexcept
{
  this->checkName(a_name);

#ifdef CH_USE_HDF5
  LayoutData<ParticleSoA<P, Traits>>* particles         = &a_particles;
  const bool                          perVariableFormat = m_perVariableFormat;

  m_transfers.emplace_back([particles, a_name, perVariableFormat](HDF5Handle& a_handle) -> void {
    if (perVariableFormat) {
      DischargeIO::readCheckParticlesFromHDF(a_handle, *particles, a_name);
    }
    else {
      DischargeIO::readCheckpointParticles<P, Traits>(a_handle, a_name, {particles}, {a_name});
    }
  });
#endif
}

#include <CD_NamespaceFooter.H>

#endif
