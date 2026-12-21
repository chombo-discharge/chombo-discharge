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
 * @brief Base of every registry, which keeps the list of the registries that exist.
 * @details A registry adds itself to the list when it is built and removes itself when it is destroyed, so that the
 * schema of a case can describe the classes of every registry, including those registered by physics modules.
 * Registries are built when first used, so a registry is listed once something has used it.
 */
class RegistryBase
{
public:
  /**
   * @brief Constructor. Adds the registry to the list.
   */
  RegistryBase();

  /**
   * @brief Copy constructor. Adds the copy to the list.
   * @param[in] a_other Registry that is copied.
   */
  RegistryBase(const RegistryBase& a_other);

  /**
   * @brief Move constructor. Adds the new registry to the list.
   * @param[in,out] a_other Registry that is moved from.
   */
  RegistryBase(RegistryBase&& a_other) noexcept;

  /**
   * @brief Copy assignment. The list is unchanged.
   * @param[in] a_other Registry that is copied.
   * @return This registry.
   */
  RegistryBase&
  operator=(const RegistryBase& a_other) = default;

  /**
   * @brief Move assignment. The list is unchanged.
   * @param[in,out] a_other Registry that is moved from.
   * @return This registry.
   */
  RegistryBase&
  operator=(RegistryBase&& a_other) noexcept = default;

  /**
   * @brief Destructor. Removes the registry from the list.
   */
  virtual ~RegistryBase();

  /**
   * @brief The options tables of the classes of the registry that declare their options.
   * @return The tables.
   */
  virtual std::vector<const Options*>
  tables() const = 0;

  /**
   * @brief The registries that exist.
   * @return The registries, in the order they were built.
   */
  static const std::vector<const RegistryBase*>&
  all() noexcept;

private:
  /**
   * @brief The list of registries.
   * @return The list.
   */
  static std::vector<const RegistryBase*>&
  list() noexcept;
};

/**
 * @brief The classes that can take a role, by name.
 * @details A class is added with add<T>(), and is named by its options table. make() builds the class named by the
 * type of a role, passing the build context (the arguments a_args) to its constructor. The registry is a vector
 * searched by name: it holds tens of classes, and is searched when a run is set up.
 * @tparam Base The class of the role.
 * @tparam Args The build context, which the constructors of the classes take.
 */
template <class Base, class... Args>
class Registry : public RegistryBase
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

  /**
   * @brief The options tables of the classes that declare their options.
   * @return The tables.
   */
  std::vector<const Options*>
  tables() const override;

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
