/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGFile.cpp
 * @brief  Implementation of CD_EBGFile.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <cmath>
#include <exception>
#include <sstream>
#include <string>
#include <vector>

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>
#include <ParmParse.H>
#include <SPMD.H>

// EBGeometry includes
#include <Source/EBGeometry_Language.hpp>

// Our includes
#include <CD_EBGFile.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

EBGFile::EBGFile()
{
  CH_TIME("EBGFile::EBGFile");

  namespace Language = EBGeometry::Language;

  m_electrodes.resize(0);
  m_dielectrics.resize(0);

  ParmParse pp("EBGFile");

  std::string file;

  pp.get("file", file);

  try {
    // Every EBGFile.param.<name> in the input overrides the file's param <name>. ParmParse cannot list its keys, so
    // they are taken from its table dump, one entry per line as "(type,count) name :: values". The reader stops on a
    // name the file does not define.
    Language::Overrides overrides;

    std::ostringstream table;

    pp.dumpTable(table);

    std::istringstream entries(table.str());
    std::string        entry;
    const std::string  prefix = "EBGFile.param.";

    while (std::getline(entries, entry)) {
      std::istringstream words(entry);
      std::string        type;
      std::string        name;

      words >> type >> name;

      if (name.size() > prefix.size() && name.compare(0, prefix.size(), prefix) == 0) {
        const std::string key = name.substr(std::string("EBGFile.").size());

        Vector<std::string> parts(pp.countval(key.c_str()));

        pp.getarr(key.c_str(), parts, 0, parts.size());

        std::string value;

        for (int i = 0; i < parts.size(); i++) {
          value += (i == 0 ? "" : " ") + parts[i];
        }

        overrides[name.substr(prefix.size())] = value;
      }
    }

    const Language::Model<Real> model = Language::read<Real>(file, *m_ebgPool, overrides);

    if (procID() == 0) {
      for (const Language::Diagnostic& warning : model.warnings()) {
        MayDay::Warning(warning.str().c_str());
      }
    }

    const EBGeometryIF::Tape tape(*m_ebgPool, model.object(), model.tapeOptions());

    const EBGeometry::ExprIndex<Real>& index      = model.index();
    const uint32_t                     numRegions = index.getNumRegions();

    // Where a region is written, for messages; the file alone where the text does not say.
    auto regionSpan = [&](const uint32_t a_region) -> Language::Span {
      const Language::NodeSite* site = model.siteOfNode(index.getRegion(a_region).m_node);

      if (site != nullptr && site->m_span.m_line > 0) {
        return site->m_span;
      }

      Language::Span span;

      span.m_file = file;

      return span;
    };

    auto regionName = [&](const uint32_t a_region) -> std::string {
      const std::string& name = index.getRegion(a_region).m_name;

      return name.empty() ? "region " + std::to_string(a_region) : "region '" + name + "'";
    };

    // The sets the phase functions are made of: every electrode and dielectric region, and every dielectric region.
    std::vector<uint32_t> objectSet(numRegions, EBGeometry::Subdomains::None);
    std::vector<uint32_t> dielectricSet(numRegions, EBGeometry::Subdomains::None);
    std::vector<Real>     permittivityOf(numRegions, -1.0);

    // A material's kind, as its index among the names Properties::code() is given, and the keys each kind takes.
    constexpr uint32_t electrodeKind  = 0;
    constexpr uint32_t dielectricKind = 1;

    const std::vector<std::vector<std::string>> allowedKeys = {{"kind", "live", "voltage_fraction"},
                                                               {"kind", "permittivity"},
                                                               {"kind"}};

    // Region 0 is the outside of the object.
    for (uint32_t r = 1; r < numRegions; r++) {
      const EBGeometry::MaterialLabelId material = index.getMaterialOf(r);

      if (material.isNone()) {
        throw Language::Error(regionSpan(r), regionName(r) + " has no material, so it has no kind");
      }

      const Language::Properties& properties = model.materialProperties(material.value());

      const uint32_t kind = properties.code("kind", {"electrode", "dielectric", "gas"});

      for (const std::string& key : properties.keys()) {
        const std::vector<std::string>& allowed = allowedKeys[kind];

        if (std::find(allowed.begin(), allowed.end(), key) == allowed.end()) {
          std::string list;

          for (const std::string& a : allowed) {
            list += (list.empty() ? "" : ", ") + a;
          }

          throw Language::Error(properties.spanOf(key),
                                "material '" + index.getMaterialLabelName(material) + "' has the unknown key '" + key +
                                  "'; a material of this kind takes " + list);
        }
      }

      if (kind == electrodeKind) {
        const bool live            = properties.flag("live");
        const Real voltageFraction = properties.number("voltage_fraction", 1.0);

        m_electrodes.push_back(
          Electrode(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, tape, r, true, 0.0)), live, voltageFraction));

        m_electrodes.back().setMaterial(index.getMaterialLabelName(material));

        objectSet[r] = 0;
      }
      else if (kind == dielectricKind) {
        const Real permittivity = properties.number("permittivity");

        if (!(permittivity > 0.0)) {
          throw Language::Error(properties.spanOf("permittivity"), "the permittivity must be positive");
        }

        m_dielectrics.push_back(
          Dielectric(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, tape, r, true, 0.0)), permittivity));

        m_dielectrics.back().setMaterial(index.getMaterialLabelName(material));

        objectSet[r]      = 0;
        dielectricSet[r]  = 0;
        permittivityOf[r] = permittivity;
      }
    }

    if (m_electrodes.size() == 0 && m_dielectrics.size() == 0) {
      Language::Span span;

      span.m_file = file;

      throw Language::Error(span, "the file has no electrode or dielectric regions");
    }

    // There is one solid phase, so two dielectrics in contact have no boundary between them: each cell takes the
    // permittivity of the dielectric that contains it. The list of interfaces is conservative, so a pair may not touch.
    for (const auto& [a, b] : index.getInterfaces()) {
      if (permittivityOf[a] > 0.0 && permittivityOf[b] > 0.0 && permittivityOf[a] != permittivityOf[b]) {
        const std::string message = "EBGFile: " + regionName(a) + " and " + regionName(b) +
                                    " may touch and have different permittivities. The field solver does not resolve "
                                    "an interface between two dielectrics; each cell takes the permittivity of the "
                                    "dielectric that contains it.";

        if (procID() == 0) {
          MayDay::Warning(message.c_str());
        }
      }
    }

    // A domain named "refinement" limits how far geometric tags refine near each of its surface groups.
    for (uint32_t d = 0; d < model.getNumDomains(); d++) {
      const Language::ModelDomain& domain = model.domain(d);

      if (domain.name() != "refinement") {
        continue;
      }

      if (domain.getNumSubdomains() > 0) {
        throw Language::Error(domain.subdomainSpan(0), "the refinement domain takes surface groups, not subdomains");
      }

      m_refinement.emplace(*m_ebgPool, tape, domain.setup());
      m_maxRefine.resize(domain.getNumSurfaceGroups());

      for (uint32_t g = 0; g < domain.getNumSurfaceGroups(); g++) {
        const Language::Properties& properties = domain.surfaceGroupProperties(g);

        for (const std::string& key : properties.keys()) {
          if (key != "max_refine") {
            throw Language::Error(properties.spanOf(key),
                                  "surface group '" + domain.surfaceGroupName(g) + "' has the unknown key '" + key +
                                    "'; a group of the refinement domain takes max_refine");
          }
        }

        const double maxRefine = properties.number("max_refine");

        if (!(maxRefine >= 0.0) || maxRefine != std::floor(maxRefine) || maxRefine > 1000.0) {
          throw Language::Error(properties.spanOf("max_refine"), "max_refine must be a whole number from 0 to 1000");
        }

        m_maxRefine[g] = static_cast<int>(maxRefine);
      }
    }

    const EBGeometry::Subdomains objects(*m_ebgPool, objectSet, 1);
    const EBGeometry::Subdomains dielectrics(*m_ebgPool, dielectricSet, 1);

    m_gasFunction = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, tape, objects, 0, true, 0.0));

    if (m_dielectrics.size() > 0) {
      m_solidFunction = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, tape, dielectrics, 0, false, 0.0));
    }
  } catch (const std::exception& e) {
    const std::string message = std::string("EBGFile: ") + e.what();

    MayDay::Error(message.c_str());
  }
}

EBGFile::~EBGFile()
{
  CH_TIME("EBGFile::~EBGFile");
}

int
EBGFile::getMaxGeometricTagDepth(const RealVect& a_cellCenter, const RealVect& a_dx) const
{
  int depth = ComputationalGeometry::getMaxGeometricTagDepth(a_cellCenter, a_dx);

  if (m_refinement) {
    const EBGeometryIF::Tape& tape = m_refinement->tape();

    // The cell center and the cell's corners, each mapped to the surface closest to it within the region it is in.
    for (int corner = -1; corner < (1 << SpaceDim); corner++) {
      RealVect pos = a_cellCenter;

      if (corner >= 0) {
        for (int dir = 0; dir < SpaceDim; dir++) {
          pos[dir] += (((corner >> dir) & 1) == 1 ? 0.5 : -0.5) * a_dx[dir];
        }
      }

#if CH_SPACEDIM == 2
      const EBGeometry::Vec3T<Real> p(pos[0], pos[1], 0.0);
#else
      const EBGeometry::Vec3T<Real> p(pos[0], pos[1], pos[2]);
#endif

      const uint32_t group = m_refinement->surfaceGroupOf(tape.closestSurface(p, tape.region(p)));

      if (group != EBGeometry::SurfaceGroups::None) {
        depth = std::min(depth, m_maxRefine[group]);
      }
    }
  }

  return depth;
}

void
EBGFile::buildImplicitFunctions()
{
  CH_TIME("EBGFile::buildImplicitFunctions");

  m_ebgPool->freeze();

  m_implicitFunctionGas   = m_gasFunction;
  m_implicitFunctionSolid = m_solidFunction;
}

#include <CD_NamespaceFooter.H>
