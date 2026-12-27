/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Registry.H
 * @brief  Declaration of a registry of the classes that can take a role.
 * @author Robert Marskar
 */

#ifndef CD_REGISTRY_H
#define CD_REGISTRY_H

// Std includes
#include <functional>
#include <string>
#include <tuple>
#include <vector>

// Chombo includes
#include <MayDay.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief The classes that can take a role, by name.
 * @details A class is added with add<T>(), and is named by its options table. make() builds the class named by the
 * type of a role, passing the build context (the arguments a_args) to its constructor. The registry is a vector
 * searched by name: it holds tens of classes, and is searched when a run is set up.
 * @tparam Base The class of the role.
 * @tparam Args The build context, which the constructors of the classes take.
 */
template <class Base, class... Args>
class Registry
{
public:
  /**
   * @brief Constructor.
   * @param[in] a_role Name of the role, for error messages.
   */
  explicit Registry(const std::string& a_role);

  /**
   * @brief Add a class.
   * @details The class is named by T::options().name(), and is built by new T(a_args...).
   * @tparam T The class.
   * @return This registry.
   */
  template <class T>
  Registry<Base, Args...>&
  add();

  /**
   * @brief Add a class that is built by a factory.
   * @details For classes whose constructors do not take the build context, such as a time stepper that is built from
   * the names of its solvers.
   * @param[in] a_name    Name of the class.
   * @param[in] a_options Options of the class. Null for a class that does not declare its options.
   * @param[in] a_factory Builds the class from the build context.
   * @return This registry.
   */
  Registry<Base, Args...>&
  add(const std::string& a_name, const Options* a_options, const std::function<Base*(Args...)>& a_factory);

  /**
   * @brief Build the class with a name.
   * @details Unknown names abort the run, listing the names that the registry holds.
   * @param[in] a_name Name of the class.
   * @param[in] a_args Build context.
   * @return The object.
   */
  RefCountedPtr<Base>
  make(const std::string& a_name, Args... a_args) const;

  /**
   * @brief Check if the registry holds a class.
   * @param[in] a_name Name of the class.
   * @return True if it does.
   */
  bool
  contains(const std::string& a_name) const noexcept;

  /**
   * @brief Check if a class declares its options.
   * @param[in] a_name Name of the class.
   * @return True if it does.
   */
  bool
  hasOptions(const std::string& a_name) const;

  /**
   * @brief Get the options of a class.
   * @details Aborts if the class does not declare its options.
   * @param[in] a_name Name of the class.
   * @return The options.
   */
  const Options&
  options(const std::string& a_name) const;

  /**
   * @brief Get the names of the classes, in the order they were added.
   * @return The names.
   */
  std::vector<std::string>
  names() const;

protected:
  /**
   * @brief Name of the role.
   */
  std::string m_role;

  /**
   * @brief The classes: their name, options and constructor.
   */
  std::vector<std::tuple<std::string, const Options*, std::function<Base*(Args...)>>> m_classes;

  /**
   * @brief Find a class, aborting if the registry does not hold it.
   * @param[in] a_name Name of the class.
   * @return Index of the class in m_classes.
   */
  std::size_t
  find(const std::string& a_name) const;
};

#include <CD_NamespaceFooter.H>

#include <CD_RegistryImplem.H>

#endif
