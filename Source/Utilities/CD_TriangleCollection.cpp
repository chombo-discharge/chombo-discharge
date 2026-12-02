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

  // Barycentric coordinates of p in the fan triangles (v0, vi, vi+1) of the face. The closest point lies on the face,
  // so in one of them every weight is non-negative up to rounding; the triangle whose smallest weight is largest is
  // that one.
  Real bestValue   = 0.0;
  Real bestMinimum = -std::numeric_limits<Real>::max();

  const Vec3& a = m_vertices[face[0]];

  for (size_t i = 1; i + 1 < face.size(); i++) {
    const Vec3& b = m_vertices[face[i]];
    const Vec3& c = m_vertices[face[i + 1]];

    const Vec3 v0 = b - a;
    const Vec3 v1 = c - a;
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
      bestValue   = u * m_vertexData[face[0]] + v * m_vertexData[face[i]] + w * m_vertexData[face[i + 1]];
    }
  }

  return bestValue;
}

#include <CD_NamespaceFooter.H>
