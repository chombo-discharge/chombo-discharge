/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TriangleCollection.cpp
 * @brief  Implementation of CD_TriangleCollection.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <limits>

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_TriangleCollection.H>
#include <CD_NamespaceHeader.H>

TriangleCollection::TriangleCollection(const std::string& a_filename, const std::string& a_vertexDataIdentifier)
  : m_pool(std::make_shared<EBGeometry::Pool>(EBGeometry::hostMemoryResource()))
{
  CH_TIME("TriangleCollection::TriangleCollection");

  try {
    const EBGeometry::PolygonSoup<Real> soup = EBGeometry::Parser::readIntoPolygonSoup<Real>(a_filename);

    m_vertices = soup.getVertexCoordinates();
    m_faces    = soup.getFacets();

    if (soup.hasVertexProperty(a_vertexDataIdentifier)) {
      m_vertexData = soup.getVertexProperty(a_vertexDataIdentifier);
    }
    else {
      MayDay::Warning(("TriangleCollection::TriangleCollection - vertex property '" + a_vertexDataIdentifier +
                       "' not found in file '" + a_filename + "'. Vertex data is zero.")
                        .c_str());

      m_vertexData.assign(m_vertices.size(), 0.0);
    }

    const auto triangles = soup.convertToTriangles(EBGeometry::Parser::OnDefect::Warn);

    m_mesh.emplace(triangles, *m_pool, EBGeometry::BVH::Construction::SAH, Mesh::defaultConstructionOptions(4));
  } catch (const EBGeometry::Parser::ParseError& e) {
    MayDay::Error(
      ("TriangleCollection::TriangleCollection - could not read mesh file '" + a_filename + "': " + e.what()).c_str());
  }

  if (m_faces.empty()) {
    MayDay::Error(
      ("TriangleCollection::TriangleCollection - no faces were read from file '" + a_filename + "'.").c_str());
  }
}

TriangleCollection::~TriangleCollection() noexcept
{}

Real
TriangleCollection::interpolate(const Vec3& a_point) const noexcept
{
  const auto closest = m_mesh->closestPoint(a_point);

  const std::vector<size_t>& face = m_faces[closest.faceId];
  const Vec3&                p    = closest.point;

  // The face is cut into the fan EBGeometry cuts it into: from the vertex whose smallest fan triangle is largest, the
  // first such vertex on a tie. On a planar face the closest point lies on one of its triangles, so in that triangle
  // every barycentric weight is non-negative up to rounding; the triangle whose smallest weight is largest is that one.
  // A face that is not planar has no such triangle, so the weights are clipped to zero and renormalized, which keeps
  // the value between the values of the face's vertices.
  const size_t numVertices = face.size();

  const auto position = [&](const size_t a_i) -> const Vec3& {
    return m_vertices[face[a_i % numVertices]];
  };

  size_t apex = 0;

  if (numVertices > 3) {
    Real bestSmallest = -1.0;

    for (size_t a = 0; a < numVertices; a++) {
      Real smallest = std::numeric_limits<Real>::max();

      for (size_t j = 1; j + 1 < numVertices; j++) {
        const Real area2 = (position(a + j) - position(a)).cross(position(a + j + 1) - position(a)).length();

        smallest = std::min(smallest, area2);
      }

      if (smallest > bestSmallest) {
        bestSmallest = smallest;
        apex         = a;
      }
    }
  }

  Real   bestMinimum     = -std::numeric_limits<Real>::max();
  Real   bestWeights[3]  = {1.0, 0.0, 0.0};
  size_t bestVertices[3] = {face[apex], face[apex], face[apex]};

  const size_t ia = face[apex];
  const Vec3&  a  = m_vertices[ia];

  for (size_t i = 1; i + 1 < numVertices; i++) {
    const size_t ib = face[(apex + i) % numVertices];
    const size_t ic = face[(apex + i + 1) % numVertices];

    const Vec3 v0 = m_vertices[ib] - a;
    const Vec3 v1 = m_vertices[ic] - a;
    const Vec3 v2 = p - a;

    const Real d00   = dot(v0, v0);
    const Real d01   = dot(v0, v1);
    const Real d11   = dot(v1, v1);
    const Real d20   = dot(v2, v0);
    const Real d21   = dot(v2, v1);
    const Real denom = d00 * d11 - d01 * d01;

    if (denom <= 0.0) {
      continue;
    }

    const Real v = (d11 * d20 - d01 * d21) / denom;
    const Real w = (d00 * d21 - d01 * d20) / denom;
    const Real u = 1.0 - v - w;

    const Real minimum = std::min(u, std::min(v, w));

    if (minimum > bestMinimum) {
      bestMinimum = minimum;

      bestWeights[0] = u;
      bestWeights[1] = v;
      bestWeights[2] = w;

      bestVertices[0] = ia;
      bestVertices[1] = ib;
      bestVertices[2] = ic;
    }
  }

  Real sum   = 0.0;
  Real value = 0.0;

  for (int k = 0; k < 3; k++) {
    const Real weight = std::max(bestWeights[k], Real(0.0));

    sum += weight;
    value += weight * m_vertexData[bestVertices[k]];
  }

  return value / sum;
}

#include <CD_NamespaceFooter.H>
