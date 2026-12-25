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
 * GmshMeshReader.cc -- optional libgmsh C-API (gmshc.h) mesh loader backend.
 *
 * Uses only the C ABI (gmshc.h) to stay insulated from C++ standard library
 * ABI differences across builds, serializes all calls with a process-wide
 * mutex (libgmsh uses non-reentrant global state), and preserves any
 * pre-existing host Gmsh initialization and current model.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif

#include "ParseMeshFiles.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <mutex>
#include <string>
#include <vector>

#ifdef HAVE_LIBGMSH

extern "C" {
#include <gmshc.h>
}

namespace scuff {

namespace {

constexpr int GMSH_TYPE_TRIANGLE = 2;
constexpr const char *SCUFF_TEMP_MODEL = "__scuff_em_mesh_loader__";

template <typename T>
class GmshBuffer {
 public:
  GmshBuffer() = default;
  ~GmshBuffer() { Reset(); }

  GmshBuffer(const GmshBuffer &) = delete;
  GmshBuffer &operator=(const GmshBuffer &) = delete;

  void Reset()
  {
    if (Ptr != nullptr)
     { gmshFree(Ptr);
       Ptr = nullptr;
     }
    Count = 0;
  }

  T **PtrAddress() { return &Ptr; }
  std::size_t *CountAddress() { return &Count; }
  [[nodiscard]] T *Data() const { return Ptr; }
  [[nodiscard]] std::size_t Size() const { return Count; }

 private:
  T *Ptr = nullptr;
  std::size_t Count = 0;
};

std::string GetLastGmshError()
{
  GmshBuffer<char> Msg;
  int Err = 0;
  gmshLoggerGetLastError(Msg.PtrAddress(), &Err);
  if (Err == 0 && Msg.Data() != nullptr && Msg.Data()[0] != '\0')
   return {Msg.Data()};
  return "unknown libgmsh error";
}

// Serializes access to libgmsh's global singleton state and isolates
// initialization, terminal verbosity, and a temporary model.
class GmshSessionGuard {
 public:
  GmshSessionGuard() : Lock(GlobalMutex())
  {
    int Err = 0;
    const int AlreadyInit = gmshIsInitialized(&Err);
    if (Err != 0)
     { InitError = "gmshIsInitialized failed: " + GetLastGmshError();
       return;
     }

    if (AlreadyInit == 0)
     { gmshInitialize(0, nullptr, /*readConfigFiles=*/0, /*run=*/0, &Err);
       if (Err != 0)
        { InitError = "gmshInitialize failed: " + GetLastGmshError();
          return;
        }
       WeInitialized = true;
       gmshOptionSetNumber("General.Terminal", 0.0, &Err);
     }
    else
     { gmshOptionGetNumber("General.Terminal", &SavedTerminal, &Err);
       if (Err == 0)
        { RestoreTerminal = true;
          gmshOptionSetNumber("General.Terminal", 0.0, &Err);
        }
       GmshBuffer<char> CurModel;
       Err = 0;
       gmshModelGetCurrent(CurModel.PtrAddress(), &Err);
       if (Err == 0 && CurModel.Data() != nullptr && CurModel.Data()[0] != '\0')
        SavedModel = CurModel.Data();
     }

    Err = 0;
    gmshModelAdd(SCUFF_TEMP_MODEL, &Err);
    if (Err != 0)
     { InitError = "gmshModelAdd failed: " + GetLastGmshError();
       return;
     }
    ModelAdded = true;
  }

  ~GmshSessionGuard()
  {
    int Err = 0;
    if (ModelAdded)
     gmshModelRemove(&Err);

    if (WeInitialized)
     { Err = 0;
       gmshFinalize(&Err);
     }
    else
     { if (RestoreTerminal)
        { Err = 0;
          gmshOptionSetNumber("General.Terminal", SavedTerminal, &Err);
        }
       if (!SavedModel.empty())
        { Err = 0;
          gmshModelSetCurrent(SavedModel.c_str(), &Err);
        }
     }
  }

  GmshSessionGuard(const GmshSessionGuard &) = delete;
  GmshSessionGuard &operator=(const GmshSessionGuard &) = delete;

  [[nodiscard]] bool Ok() const { return InitError.empty(); }
  [[nodiscard]] const std::string &Error() const { return InitError; }

 private:
  static std::mutex &GlobalMutex()
  {
    static std::mutex Mtx;
    return Mtx;
  }

  std::unique_lock<std::mutex> Lock;
  bool WeInitialized = false;
  bool ModelAdded = false;
  bool RestoreTerminal = false;
  double SavedTerminal = 0.0;
  std::string SavedModel;
  std::string InitError;
};

} // namespace

char *ParseMeshWithLibGmsh(const char *FullPath, int MeshTag,
                           dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  GmshSessionGuard Session;
  if (!Session.Ok())
   return vstrdup("%s: %s", FullPath, Session.Error().c_str());

  int Err = 0;
  gmshMerge(FullPath, &Err);
  if (Err != 0)
   return vstrdup("%s: libgmsh failed to load mesh (%s)",
                  FullPath, GetLastGmshError().c_str());

  // Extract all nodes in the merged model.
  GmshBuffer<std::size_t> NodeTags;
  GmshBuffer<double> Coords;
  GmshBuffer<double> ParamCoords;
  gmshModelMeshGetNodes(NodeTags.PtrAddress(), NodeTags.CountAddress(),
                        Coords.PtrAddress(), Coords.CountAddress(),
                        ParamCoords.PtrAddress(), ParamCoords.CountAddress(),
                        /*dim=*/-1, /*tag=*/-1,
                        /*includeBoundary=*/0, /*returnParametricCoord=*/0,
                        &Err);
  if (Err != 0)
   return vstrdup("%s: libgmsh failed to query nodes (%s)",
                  FullPath, GetLastGmshError().c_str());
  if (Coords.Size() != 3 * NodeTags.Size())
   return vstrdup("%s: libgmsh returned inconsistent node/coordinate counts (%zu vs %zu)",
                  FullPath, NodeTags.Size(), Coords.Size());

  std::size_t MaxTag = 0;
  for (std::size_t i = 0; i < NodeTags.Size(); ++i)
   MaxTag = std::max(MaxTag, NodeTags.Data()[i]);

  VertexCoordinates.clear();
  VertexCoordinates.reserve(Coords.Size());
  NodeTagTable NodeMap;
  NodeMap.Reserve(NodeTags.Size(), MaxTag);

  for (std::size_t i = 0; i < NodeTags.Size(); ++i)
   { VertexCoordinates.push_back(Coords.Data()[3 * i + 0]);
     VertexCoordinates.push_back(Coords.Data()[3 * i + 1]);
     VertexCoordinates.push_back(Coords.Data()[3 * i + 2]);
     NodeMap.Insert(NodeTags.Data()[i], static_cast<int>(i));
   }

  // Collect 3-node triangle node tags, filtered by physical surface MeshTag if requested.
  std::vector<std::size_t> RawTriangleNodeTags;
  auto AppendTrianglesForEntity = [&](int EntityTag) -> char * {
    GmshBuffer<std::size_t> ElemTags;
    GmshBuffer<std::size_t> ElemNodeTags;
    int LocalErr = 0;
    gmshModelMeshGetElementsByType(GMSH_TYPE_TRIANGLE,
                                   ElemTags.PtrAddress(), ElemTags.CountAddress(),
                                   ElemNodeTags.PtrAddress(), ElemNodeTags.CountAddress(),
                                   EntityTag, /*task=*/0, /*numTasks=*/1, &LocalErr);
    if (LocalErr != 0)
     return vstrdup("%s: libgmsh failed to query triangles (%s)",
                    FullPath, GetLastGmshError().c_str());
    if (ElemNodeTags.Size() != 3 * ElemTags.Size())
     return vstrdup("%s: libgmsh returned unexpected triangle node count", FullPath);
    RawTriangleNodeTags.insert(RawTriangleNodeTags.end(),
                               ElemNodeTags.Data(),
                               ElemNodeTags.Data() + ElemNodeTags.Size());
    return nullptr;
  };

  if (MeshTag == -1)
   { char *TriErr = AppendTrianglesForEntity(-1);
     if (TriErr != nullptr)
      return TriErr;
   }
  else
   { // Check whether physical surface group MeshTag exists before querying its entities.
     GmshBuffer<int> PhysGroups;
     gmshModelGetPhysicalGroups(PhysGroups.PtrAddress(), PhysGroups.CountAddress(),
                                /*dim=*/2, &Err);
     if (Err != 0)
      return vstrdup("%s: libgmsh failed to query physical groups (%s)",
                     FullPath, GetLastGmshError().c_str());

     bool FoundGroup = false;
     for (std::size_t i = 0; i + 1 < PhysGroups.Size(); i += 2)
      if (PhysGroups.Data()[i] == 2 && PhysGroups.Data()[i + 1] == MeshTag)
       { FoundGroup = true;
         break;
       }

     if (FoundGroup)
      { GmshBuffer<int> EntityTags;
        gmshModelGetEntitiesForPhysicalGroup(/*dim=*/2, MeshTag,
                                             EntityTags.PtrAddress(),
                                             EntityTags.CountAddress(), &Err);
        if (Err != 0)
         return vstrdup("%s: libgmsh failed to query entities for physical surface %d (%s)",
                        FullPath, MeshTag, GetLastGmshError().c_str());
        for (std::size_t e = 0; e < EntityTags.Size(); ++e)
         { char *TriErr = AppendTrianglesForEntity(EntityTags.Data()[e]);
           if (TriErr != nullptr)
            return TriErr;
         }
      }
   }

  const std::vector<int> WeldMap = PostProcessMeshVertices(VertexCoordinates, FullPath);

  PanelVertexIndices.clear();
  PanelVertexIndices.reserve(RawTriangleNodeTags.size());
  for (const std::size_t Tag : RawTriangleNodeTags)
   { const int DenseIdx = NodeMap.Lookup(Tag);
     if (DenseIdx < 0)
      return vstrdup("%s: libgmsh triangle references undefined node tag %zu", FullPath, Tag);
     PanelVertexIndices.push_back(WeldMap[static_cast<std::size_t>(DenseIdx)]);
   }

  return nullptr;
}

} // namespace scuff

#else // !HAVE_LIBGMSH

namespace scuff {

char *ParseMeshWithLibGmsh(const char *FullPath, int /*MeshTag*/,
                           dVec & /*VertexCoordinates*/,
                           iVec & /*PanelVertexIndices*/)
{
  std::string Ext = std::filesystem::path(FullPath).extension().string();
  if (!Ext.empty())
   return vstrdup("file %s: unknown extension %s (built-in readers support .msh, .mphtxt, and .mphbin; "
                  "rebuild with -DSCUFF_WITH_GMSH=ON to read other formats via libgmsh)",
                  FullPath, Ext.c_str());
  return vstrdup("file %s: libgmsh backend not enabled (rebuild with -DSCUFF_WITH_GMSH=ON)",
                 FullPath);
}

} // namespace scuff

#endif // HAVE_LIBGMSH
