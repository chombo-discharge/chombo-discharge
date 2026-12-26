/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Registry.cpp
 * @brief  Implementation of CD_Registry.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>

// Our includes
#include <CD_Registry.H>
#include <CD_NamespaceHeader.H>

RegistryBase::RegistryBase()
{
  list().push_back(this);
}

RegistryBase::RegistryBase(const RegistryBase& /*a_other*/)
{
  list().push_back(this);
}

RegistryBase::RegistryBase(RegistryBase&& /*a_other*/) noexcept
{
  list().push_back(this);
}

RegistryBase::~RegistryBase()
{
  std::vector<const RegistryBase*>& registries = list();

  registries.erase(std::remove(registries.begin(), registries.end(), this), registries.end());
}

const std::vector<const RegistryBase*>&
RegistryBase::all() noexcept
{
  return list();
}

std::vector<const RegistryBase*>&
RegistryBase::list() noexcept
{
  static std::vector<const RegistryBase*> registries;

  return registries;
}

#include <CD_NamespaceFooter.H>
