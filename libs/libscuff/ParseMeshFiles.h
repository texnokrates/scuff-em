/* Copyright (C) 2026 M. Nečada
 *
 * This file is part of SCUFF-EM.
 *
 * SCUFF-EM is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * SCUFF-EM is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

/*
 * ParseMeshFiles.h -- internal declarations shared by SCUFF-EM mesh readers
 */

#ifndef SCUFF_PARSE_MESH_FILES_H
#define SCUFF_PARSE_MESH_FILES_H

#include <cstddef>
#include <cstdio>
#include <unordered_map>
#include <vector>

#include "libscuff.h"

namespace scuff {

// Maps arbitrary (possibly sparse, 64-bit) GMSH node tags to 0-based dense
// vertex indices in VertexCoordinates. Uses a flat vector when tags are dense
// and falls back to an unordered_map when tags are sparse.
class NodeTagTable {
 public:
  void Reserve(std::size_t NumNodes, std::size_t MaxTag = 0);
  void Insert(std::size_t Tag, int DenseIndex);
  [[nodiscard]] int Lookup(std::size_t Tag) const;

 private:
  bool UseDense = false;
  std::vector<int> Dense{};
  std::unordered_map<std::size_t, int> Sparse{};
};

// Apply optional SCUFF_PIXEL_SIZE rounding and mesh-scale-relative vertex
// welding (WELD_RELTOL * bounding-box diagonal) to VertexCoordinates.
// Returns a remap vector of length NumVertices mapping each original 0-based
// vertex index to its surviving welded index.
std::vector<int> PostProcessMeshVertices(dVec &VertexCoordinates,
                                         const char *FileName);

char *ParseGMSHFile(FILE *MeshFile, const char *FileName, int MeshTag,
                    dVec &VertexCoordinates, iVec &PanelVertexIndices);

char *ParseComsolFile(FILE *MeshFile, const char *FileName, int MeshTag,
                      dVec &VertexCoordinates, iVec &PanelVertexIndices);

// Modern COMSOL mesh formats (versioned Mesh objects, v2/v4):
// ParseComsolMeshFile dispatches .mphtxt content between the modern text
// layout and the classic export layout above; ParseMPHBinFile reads the
// binary .mphbin twin.
char *ParseComsolMeshFile(FILE *MeshFile, const char *FileName, int MeshTag,
                          dVec &VertexCoordinates, iVec &PanelVertexIndices);

char *ParseMPHBinFile(FILE *MeshFile, const char *FileName, int MeshTag,
                      dVec &VertexCoordinates, iVec &PanelVertexIndices);

char *ParseMeshWithLibGmsh(const char *FullPath, int MeshTag,
                           dVec &VertexCoordinates, iVec &PanelVertexIndices);

} // namespace scuff

#endif // SCUFF_PARSE_MESH_FILES_H
