/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TriangleCollection.H
 * @brief  File containing the declaration of TriangleCollection
 * @author Robert Marskar
 */

#ifndef CD_TRIANGLECOLLECTION_H
#define CD_TRIANGLECOLLECTION_H

// Std includes
#include <memory>
#include <optional>
#include <string>
#include <vector>

// Chombo includes
#include <REAL.H>

// EBGeometry includes
#include <EBGeometry.hpp>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief A triangle mesh read from a file, with a scalar value at each vertex, that interpolates the value at the
 * mesh point closest to a query point.
 * @details The mesh is read through EBGeometry's parser and held as a triangle mesh under a BVH, which finds the face
 * closest to a query point and the closest point on it.
 *
 * **Interpolation.** interpolate() finds the point of the mesh closest to the query point and interpolates the vertex
 * values of the face it lies on with barycentric coordinates. The closest point lies on the face, so the weights lie
 * in [0, 1] and the result is a convex combination of the face's vertex values. A face with more than three vertices
 * is cut into the same fan triangles that EBGeometry cuts it into, and the triangle the point lies on is used. A face
 * that is not planar has no triangle the closest point lies on; the weights in the nearest one are clipped to [0, 1]
 * and renormalized, so the result is still a convex combination of its vertex values.
 *
 * **Reading.** The file is cleaned on reading: vertices at the same position merge into one, which keeps the value of
 * the first of them in the file. A mesh with topology defects is loaded with a warning.
 */
class TriangleCollection
{
public:
  /**
   * @brief 3D vector type.
   */
  using Vec3 = EBGeometry::Vec3T<Real>;

  /**
   * @brief Triangle mesh under a BVH, with EBGeometry's default branching factor and triangle group width.
   */
  using Mesh = EBGeometry::
    TriMeshSDF<Real, EBGeometry::BVH::DefaultBranchingRatio<Real>(), EBGeometry::TriangleSoA::DefaultWidth<Real>()>;

  /**
   * @brief Disallowed default constructor.
   */
  TriangleCollection() = delete;

  /**
   * @brief File-reading constructor. Reads a mesh file and builds the BVH.
   * @details Issues a fatal error if the file cannot be read, and a warning if the vertex data identifier is not
   * found in the file, in which case every vertex value is zero.
   * @param[in] a_filename             Path to the input mesh file (.ply, .vtk, .stl or .obj).
   * @param[in] a_vertexDataIdentifier Name of the per-vertex scalar property to interpolate (a PLY vertex property
   *                                   or a VTK point-data scalar).
   */
  TriangleCollection(const std::string& a_filename, const std::string& a_vertexDataIdentifier);

  /**
   * @brief Destructor (does nothing).
   */
  virtual ~TriangleCollection() noexcept;

  /**
   * @brief Interpolate the vertex values at the mesh point closest to a query point.
   * @param[in] a_point Query point in 3D space.
   * @return The interpolated value.
   */
  virtual Real
  interpolate(const Vec3& a_point) const noexcept;

protected:
  /**
   * @brief Pool that the mesh's BVH is built in.
   */
  std::shared_ptr<EBGeometry::Pool> m_pool;

  /**
   * @brief The mesh under a BVH, used to find the closest face and point.
   */
  std::optional<Mesh> m_mesh;

  /**
   * @brief Vertex positions of the cleaned mesh.
   */
  std::vector<Vec3> m_vertices;

  /**
   * @brief Vertex indices of each face of the cleaned mesh, in the order of the face ids the mesh reports.
   */
  std::vector<std::vector<size_t>> m_faces;

  /**
   * @brief Scalar value at each vertex.
   */
  std::vector<Real> m_vertexData;
};

#include <CD_NamespaceFooter.H>

#endif
