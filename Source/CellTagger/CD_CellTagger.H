/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CellTagger.H
 * @brief  Declaration of a base class for tagging cells across an AMR hierarchy.
 * @author Robert Marskar
 */

#ifndef CD_CELLTAGGER_H
#define CD_CELLTAGGER_H

// Our includes
#include <CD_ComputationalGeometry.H>
#include <CD_RealBox.H>
#include <CD_AmrMesh.H>
#include <CD_EBAMRTags.H>
#include <CD_VariableTable.H>
#include <CD_Registry.H>
#include <CD_BuildContext.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Base class for tagging cells across an AMR hierarchy.
 * @details This is a pure class that users must implemented in order to enable refinement/coarsening of grid cells.
 * This class will require implementing at least three functions, one for parsing options, one for regridding, and one
 * which flags/removes cell for refinement. This class can also provide data to plot files, in which case the user must
 * overwrite getNumberOfPlotVariables() and writePlotData(). A supporting utility for CellTagger is that the parent
 * class provides functionality for restricting cell refinement to specified regions in space. This can be used to prune
 * tags where it is (heuristically) known that cell refinement is unnecessary.
 */
class CellTagger
{
public:
  /**
   * @brief The tagger classes that a case can name, by name.
   * @details The library adds RefinementBoxTagger and ExpressionTagger, which tag the primal realm. The physics modules
   * and custom applications add their classes before the run is set up.
   * @return The registry.
   */
  static Registry<CellTagger, BuildContext&>&
  registry();

  /**
   * @brief Weak constructor (does nothing)
   */
  CellTagger();

  /**
   * @brief Destructor (does nothing).
   */
  virtual ~CellTagger();

  /**
   * @brief Pre-regrid function for cell-tagger
   */
  virtual void
  preRegrid() noexcept;

  /**
   * @brief Regrid function for cell tagger (in case it uses transient storage to do things)
   * @details This function exists because implementations may require data to be allocated on a mesh. This function is
   * called by Driver to make sure data is reallocated when it needs to.
   */
  virtual void
  regrid() = 0;

  /**
   * @brief Parse class options.
   * @note This function is called by Driver.
   */
  virtual void
  parseOptions() = 0;

  /**
   * @brief Parse runtime class options
   * @details This function is called by Driver at every time step; the user can use this for run-time updates of e.g.
   * refinement criteria.
   */
  virtual void
  parseRuntimeOptions();

  /**
   * @brief Tag cells
   * @param[in,out] a_tags Tags on grid levels
   * @details EBAMRTags is a data-type Vector<RefCountedPtr<LayoutData<DenseIntVectSet> > >. The vector indicates the
   * grid level, the LayoutData indicates data ownership (in much the same way as LevelData. The DenseIntVectSet is
   * essentially an IntVectSet restricted to the patch (i.e. one cannot add IntVects that are outside the patch). This
   * function cells for refinement or coarsening. The user's responsibility is to add (or remove) tags from a_tags.
   * @return Returns true if tags changed.
   */
  virtual bool
  tagCells(EBAMRTags& a_tags) = 0;

  /**
   * @brief Perform pre-plotting operations (if necessary)
   */
  virtual void
  prePlot() const noexcept;

  /**
   * @brief The variables this tagger publishes, in plot order.
   * @details The default implementation publishes no variables.
   * @return The variables.
   */
  virtual VariableTable
  variables() const;

  /**
   * @brief Get number of plot variables that will be written to file (by Driver).
   * @return The number of plot components of the variables that are plotted.
   */
  int
  getNumberOfPlotVariables() const;

  /**
   * @brief Get plot variable names.
   * @return Names of the plot components of the variables that are plotted.
   */
  Vector<std::string>
  getPlotVariableNames() const;

  /**
   * @brief Write the variables that are plotted.
   * @param[in,out] a_output Output data holder
   * @param[in,out] a_icomp Starting variable in a_output where we begin appending data.
   * @param[in] a_outputRealm Realm where a_output belongs
   * @param[in] a_level Grid level
   */
  void
  writePlotData(LevelData<EBCellFAB>& a_output,
                int&                  a_icomp,
                const std::string&    a_outputRealm,
                const int             a_level) const;

  /**
   * @brief Get tag buffer.
   * @details This returns an integer > 0 which adds additional tags around the cells that were refined. This is used by
   * Driver to grow the refined region.
   * @return Returns m_buffer
   */
  virtual int
  getBuffer() const;

  /**
   * @brief The options that every tagger reads: verbosity, buffer, tag boxes and refinement boxes.
   * @details A tagger adds its own options to these.
   * @param[in] a_name        Name of the block, the class of the tagger.
   * @param[in] a_description Description of the block.
   * @return The options.
   */
  static Options
  baseOptions(const std::string& a_name, const std::string& a_description);

  /**
   * @brief The options of a tag box.
   * @return The options.
   */
  static const Options&
  tagBoxOptions();

  /**
   * @brief The options of a refinement box.
   * @return The options.
   */
  static const Options&
  refBoxOptions();

protected:
  /**
   * @brief Cell tagger class name (default is CellTagger).
   */
  std::string m_name;

  /**
   * @brief The block of the case that the tagger reads its options from, set by readCaseBlock().
   */
  Case::Json m_caseBlock;

  /**
   * @brief The options the block is read with, set by readCaseBlock().
   */
  const Options* m_optionsTable = nullptr;

  /**
   * @brief Read the block stepper.tagger of the case.
   * @param[in] a_options Options of the tagger, which include baseOptions().
   * @param[in] a_type    Class of the tagger, which the block must name as its type.
   */
  void
  readCaseBlock(const Options& a_options, const std::string& a_type);

  /**
   * @brief Get an option from the block that readCaseBlock() read.
   * @param[in] a_key Key of the option.
   * @return The value, or the default if the block does not set it.
   */
  template <class T>
  T
  option(const std::string& a_key) const;

  /**
   * @brief Class verbosity.
   */
  int m_verbosity;

  /**
   * @brief Tag buffer. Grow tags by this amount (finest level only)
   */
  int m_buffer;

  /**
   * @brief Boxes that can be used to restrict tagging.
   */
  Vector<RealBox> m_tagBoxes;

  /**
   * @brief Refinement boxes for adding manual refinement.
   */
  std::vector<std::pair<RealBox, int>> m_refBoxes;

  /**
   * @brief Check if a point is inside a tagging box
   * @param[in] a_pos Physical coordinates.
   * @return Returns true if a_pos is inside any of the boxes in m_tagBoxes. Otherwise it returns false.
   */
  bool
  insideTagBox(const RealVect& a_pos) const;

  /**
   * @brief Get the specified level for this position when doing manual refinement.
   * @param[in] a_pos Physical coordinates of the point.
   * @return Refinement level assigned to a_pos by the manual refinement boxes. Returns -1 if not in any box.
   */
  int
  getManualRefinementLevel(const RealVect& a_pos) const;

  /**
   * @brief Read the tag boxes, the list tag_boxes, from the block of the tagger.
   */
  virtual void
  parseTagBoxes();

  /**
   * @brief Read the refinement boxes, the list ref_boxes, from the block of the tagger.
   */
  virtual void
  parseRefinementBoxes();

  /**
   * @brief Read the refinement buffer from the block of the tagger.
   */
  virtual void
  parseBuffer();

  /**
   * @brief Read the verbosity from the block of the tagger.
   */
  virtual void
  parseVerbosity();
};

template <class T>
T
CellTagger::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
