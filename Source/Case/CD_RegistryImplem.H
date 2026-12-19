/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RegistryImplem.H
 * @brief  Implementation of CD_Registry.H
 * @author Robert Marskar
 */

#ifndef CD_REGISTRYIMPLEM_H
#define CD_REGISTRYIMPLEM_H

// Our includes
#include <CD_Registry.H>
#include <CD_NamespaceHeader.H>

template <class Base, class... Args>
Registry<Base, Args...>::Registry(const std::string& a_role) : m_role(a_role)
{}

template <class Base, class... Args>
template <class T>
Registry<Base, Args...>&
Registry<Base, Args...>::add()
{
  const Options& options = T::options();

  if (this->contains(options.name())) {
    MayDay::Error(("Registry - " + m_role + " already holds " + options.name()).c_str());
  }

  m_classes.emplace_back(options.name(), &options, [](Args... a_args) -> Base* {
    return static_cast<Base*>(new T(a_args...));
  });

  return *this;
}

template <class Base, class... Args>
RefCountedPtr<Base>
Registry<Base, Args...>::make(const std::string& a_name, Args... a_args) const
{
  return RefCountedPtr<Base>(std::get<2>(m_classes[this->find(a_name)])(a_args...));
}

template <class Base, class... Args>
bool
Registry<Base, Args...>::contains(const std::string& a_name) const noexcept
{
  for (const auto& c : m_classes) {
    if (std::get<0>(c) == a_name) {
      return true;
    }
  }

  return false;
}

template <class Base, class... Args>
const Options&
Registry<Base, Args...>::options(const std::string& a_name) const
{
  return *std::get<1>(m_classes[this->find(a_name)]);
}

template <class Base, class... Args>
std::vector<std::string>
Registry<Base, Args...>::names() const
{
  std::vector<std::string> ret;

  for (const auto& c : m_classes) {
    ret.emplace_back(std::get<0>(c));
  }

  return ret;
}

template <class Base, class... Args>
std::size_t
Registry<Base, Args...>::find(const std::string& a_name) const
{
  for (std::size_t i = 0; i < m_classes.size(); i++) {
    if (std::get<0>(m_classes[i]) == a_name) {
      return i;
    }
  }

  std::string known;

  for (const auto& c : m_classes) {
    known += (known.empty() ? "" : ", ") + std::get<0>(c);
  }

  MayDay::Error(("Registry - " + m_role + " cannot be " + a_name + ". It can be: " + known).c_str());

  return 0;
}

#include <CD_NamespaceFooter.H>

#endif
