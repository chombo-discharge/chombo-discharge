/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_VariableTable.H
 * @brief  Declaration of the table of variables an object publishes.
 * @author Robert Marskar
 */

#ifndef CD_VARIABLETABLE_H
#define CD_VARIABLETABLE_H

// Std includes
#include <functional>
#include <string>
#include <vector>

// Chombo includes
#include <EBCellFAB.H>
#include <LevelData.H>
#include <Vector.H>

// Our includes
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief The variables an object publishes, such as a solver's density and velocity, in the order they are plotted.
 * @details Each variable has a name, a unit, the kind of data it is stored as and where in the cell it is stored, and
 * the labels of its components. In plot files, a scalar is named by its name and each component of any other variable
 * by its name, a dot and the label of the component (stepper.field.E.x). A variable that is plotted writes its
 * components to a plot level with its plot function, which does what plotting the variable requires (filling ghost
 * cells, moving data to centroids, scaling by the cell volume).
 */
class VariableTable
{
public:
  /**
   * @brief The kind of data a variable is stored as.
   */
  enum class Kind
  {
    Cell,
    Multiphase,
    Irregular
  };

  /**
   * @brief Writes a variable to one level of a plot file.
   * @details The arguments are the plot data on the level, the first component to write (advanced past the components
   * that were written), the realm of the plot data and the level.
   */
  using Plot = std::function<void(LevelData<EBCellFAB>&, int&, const std::string&, const int)>;

  /**
   * @brief A variable.
   */
  struct Variable
  {
    /**
     * @brief Name, unique in the table.
     */
    std::string name;

    /**
     * @brief Unit. 1 if the variable is dimensionless, empty if the publisher does not know the unit.
     */
    std::string unit;

    /**
     * @brief Kind of data.
     */
    Kind kind;

    /**
     * @brief Where in the cell the variable is stored.
     */
    Location::Cell location;

    /**
     * @brief Labels of the components: empty for a scalar, x, y and z for a vector.
     */
    std::vector<std::string> components;

    /**
     * @brief Whether the variable is plotted.
     */
    bool plotted;

    /**
     * @brief Writes the variable to one level of a plot file.
     */
    Plot plot;
  };

  /**
   * @brief Constructor. The table is empty.
   */
  VariableTable() noexcept;

  /**
   * @brief Destructor.
   */
  virtual ~VariableTable() noexcept;

  /**
   * @brief Add a variable. Stops the run if the table has a variable of the same name.
   * @param[in] a_name      Name.
   * @param[in] a_unit      Unit.
   * @param[in] a_kind      Kind of data.
   * @param[in] a_location  Where in the cell the variable is stored.
   * @param[in] a_components Labels of the components: empty for a scalar, vectorComponents() for a vector.
   * @param[in] a_plotted   Whether the variable is plotted.
   * @param[in] a_plot      Writes the variable to one level of a plot file.
   */
  void
  add(const std::string&              a_name,
      const std::string&              a_unit,
      const Kind                      a_kind,
      const Location::Cell            a_location,
      const std::vector<std::string>& a_components,
      const bool                      a_plotted,
      const Plot&                     a_plot);

  /**
   * @brief Add the variables of another table, in their order, with their names prefixed by a_prefix and a dot.
   * @details Used by an object that publishes the variables of the objects it holds, such as a stepper publishing the
   * variables of its solvers. Stops the run if a prefixed name is already in the table.
   * @param[in] a_table  The other table.
   * @param[in] a_prefix Prefix of the names.
   */
  void
  append(const VariableTable& a_table, const std::string& a_prefix);

  /**
   * @brief Find a variable.
   * @param[in] a_name Name.
   * @return The variable, or nullptr if the table has no variable of this name.
   */
  const Variable*
  find(const std::string& a_name) const noexcept;

  /**
   * @brief The variables, in the order they were added.
   * @return The variables.
   */
  const std::vector<Variable>&
  variables() const noexcept;

  /**
   * @brief Labels of the components of a vector: x, y and, in 3D, z.
   * @return The labels.
   */
  static std::vector<std::string>
  vectorComponents() noexcept;

  /**
   * @brief Number of components of a variable: one for a scalar.
   * @param[in] a_variable The variable.
   * @return The number of components.
   */
  static int
  numberOfComponents(const Variable& a_variable) noexcept;

  /**
   * @brief Number of plot components of the variables that are plotted.
   * @return The number of components.
   */
  int
  numberOfPlotComponents() const noexcept;

  /**
   * @brief Names of the plot components of the variables that are plotted: the name of a scalar, and the name, a dot
   * and the label of each component of any other variable.
   * @return The names, in plot order.
   */
  Vector<std::string>
  plotNames() const noexcept;

  /**
   * @brief Write the variables that are plotted to one level of a plot file.
   * @param[in,out] a_output      Plot data on the level.
   * @param[in,out] a_comp        First component to write. On return, the component after the last one written.
   * @param[in]     a_outputRealm Realm of the plot data.
   * @param[in]     a_level       Level.
   */
  void
  writePlotData(LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) const;

protected:
  /**
   * @brief The variables, in the order they were added.
   */
  std::vector<Variable> m_variables;
};

#include <CD_NamespaceFooter.H>

#endif
