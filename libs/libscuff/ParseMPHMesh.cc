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
 * ParseMPHMesh.cc -- native reader for the modern COMSOL Multiphysics mesh
 * file formats: text .mphtxt and binary .mphbin files carrying versioned
 * "Mesh" objects (versions 2 and 4), i.e. the layout written by COMSOL
 * 4.x-6.x via File > Export > Mesh.  The classic COMSOL export layout
 * parsed by ParseComsolFile() is still accepted for .mphtxt files (the
 * two are distinguished by content, not extension).
 *
 * Both serializations carry the same token stream: a file version header,
 * tag/type string lists, then objects, each opened by "0 0 1" and a
 * length-prefixed class name ("Mesh", "Selection", ...).  A Mesh object
 * holds its version, the space dimension, the vertex count, the lowest
 * vertex index, the coordinates, and per element type: the node count,
 * the element count, the connectivity, and (when present) one geometric
 * entity index per element.  Mesh version 2 additionally stores element
 * parameter values and up/down element pairs (read past per the FEconv
 * reference reader; scuff-EM needs neither).
 *
 * References: COMSOL's MPH-file format documentation, the independent
 * readers in FEconv (https://github.com/victorsndvg/FEconv,
 * source/mphtxt/module_read_mphtxt.f90) and AWS Palace
 * (https://github.com/awslabs/palace, palace/utils/meshio.hpp), and the
 * real COMSOL files distributed with deal.II's test suite
 * (tests/grid/grids/comsol/), which the unit tests parse.
 */

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <string>
#include <vector>

#include <libhrutil.h>
#include "ParseMeshFiles.h"

namespace scuff {

namespace {

// sanity caps to keep malformed files from provoking absurd allocations
constexpr int      MaxStringLen   = 1024*1024;
constexpr long long MaxListLen    = 100000;
constexpr long long MaxNumVertices = 100 * 1000 * 1000;
constexpr long long MaxNumElements = 200 * 1000 * 1000;
constexpr long long MaxNumETypes  = 10000;

/***************************************************************/
/* token stream over a text (.mphtxt) or binary (.mphbin)      */
/* COMSOL mesh file.                                           */
/*                                                             */
/* Text mode: values are whitespace-separated; '#' starts a    */
/* comment running to the end of the line; a string is its     */
/* length, one blank, and exactly that many payload characters */
/* (which may themselves include blanks and '#').              */
/*                                                             */
/* Binary mode: little-endian int32 values, little-endian      */
/* float64 values, and strings stored as an int32 length       */
/* followed by one int32 code point per character.             */
/***************************************************************/
class MPHTokenStream
{
 public:
  MPHTokenStream(FILE *Fp, const char *pFileName, bool pBinary)
   : Fp(Fp), FileName(pFileName), Binary(pBinary)
   {
     std::uint16_t Probe=1;
     HostIsLittleEndian = (*reinterpret_cast<std::uint8_t *>(&Probe)==1);
   }

  bool ReadInt(int &Val);
  bool ReadDouble(double &Val);
  bool ReadString(std::string &Val);

  // text mode only: consume the remainder of the current line
  bool SkipRestOfLine();

  std::string Where() const
   { char Buffer[64];
     if (Binary)
      snprintf(Buffer, sizeof(Buffer), "token %i", TokenNum);
     else
      snprintf(Buffer, sizeof(Buffer), "line %i", LineNum);
     return std::string(Buffer);
   }

  [[nodiscard]] bool IsBinary() const { return Binary; }
  [[nodiscard]] bool LittleEndianHost() const { return HostIsLittleEndian; }

 private:
  int GetC();
  void UngetC(int c);
  bool NextToken(std::string &Tok);

  FILE *Fp;
  const char *FileName;
  bool Binary;
  bool HostIsLittleEndian=false;
  int LineNum=1;    // text mode: current line number
  int TokenNum=0;   // binary mode: value count read so far
};

int MPHTokenStream::GetC()
{
  int c = std::getc(Fp);
  if (c=='\n')
   LineNum++;
  return c;
}

void MPHTokenStream::UngetC(int c)
{
  if (c==EOF)
   return;
  if (c=='\n')
   LineNum--;
  std::ungetc(c, Fp);
}

// skip whitespace and '#' comments, then collect the next token as a run
// of non-whitespace, non-'#' characters; false at EOF with no token
bool MPHTokenStream::NextToken(std::string &Tok)
{
  Tok.clear();
  int c;
  for(;;)
   { c=GetC();
     if (c=='#')
      { do { c=GetC(); } while (c!='\n' && c!=EOF);
        if (c==EOF)
         return false;
        continue;
      };
     if (c==EOF)
      return false;
     if (std::isspace(c))
      continue;
     break;
   };
  while (c!=EOF && !std::isspace(c) && c!='#')
   { Tok.push_back(static_cast<char>(c));
     c=GetC();
   };
  UngetC(c);
  return true;
}

bool MPHTokenStream::ReadInt(int &Val)
{
  TokenNum++;
  if (Binary)
   { std::int32_t V32;
     if (std::fread(&V32, sizeof(V32), 1, Fp)!=1)
      return false;
     Val=static_cast<int>(V32);
     return true;
   };
  std::string Tok;
  if (!NextToken(Tok))
   return false;
  errno=0;
  char *End=nullptr;
  long long LL = strtoll(Tok.c_str(), &End, 10);
  if (End==Tok.c_str() || *End!='\0' || errno==ERANGE || LL < INT_MIN || LL > INT_MAX)
   return false;
  Val=static_cast<int>(LL);
  return true;
}

bool MPHTokenStream::ReadDouble(double &Val)
{
  TokenNum++;
  if (Binary)
   { unsigned char Buffer[8];
     if (std::fread(Buffer, 1, sizeof(Buffer), Fp)!=sizeof(Buffer))
      return false;
     std::memcpy(&Val, Buffer, sizeof(double));
     return std::isfinite(Val);
   };
  std::string Tok;
  if (!NextToken(Tok))
   return false;
  errno=0;
  char *End=nullptr;
  Val = strtod(Tok.c_str(), &End);
  if (End==Tok.c_str() || *End!='\0' || !std::isfinite(Val))
   return false;
  return true;
}

void AppendUTF8(std::string &Str, std::int32_t CodePoint)
{
  if (CodePoint < 0x80)
   Str.push_back(static_cast<char>(CodePoint));
  else if (CodePoint < 0x800)
   { Str.push_back(static_cast<char>(0xC0 | (CodePoint >> 6)));
     Str.push_back(static_cast<char>(0x80 | (CodePoint & 0x3F)));
   }
  else if (CodePoint < 0x10000)
   { Str.push_back(static_cast<char>(0xE0 | (CodePoint >> 12)));
     Str.push_back(static_cast<char>(0x80 | ((CodePoint >> 6) & 0x3F)));
     Str.push_back(static_cast<char>(0x80 | (CodePoint & 0x3F)));
   }
  else
   { Str.push_back(static_cast<char>(0xF0 | (CodePoint >> 18)));
     Str.push_back(static_cast<char>(0x80 | ((CodePoint >> 12) & 0x3F)));
     Str.push_back(static_cast<char>(0x80 | ((CodePoint >> 6) & 0x3F)));
     Str.push_back(static_cast<char>(0x80 | (CodePoint & 0x3F)));
   };
}

bool MPHTokenStream::ReadString(std::string &Val)
{
  TokenNum++;
  Val.clear();
  int Len;
  if (!ReadInt(Len) || Len < 0 || Len > MaxStringLen)
   return false;
  if (Binary)
   { for (int i=0; i<Len; i++)
      { std::int32_t CodePoint;
        if (std::fread(&CodePoint, sizeof(CodePoint), 1, Fp)!=1)
         return false;
        if (CodePoint < 0 || CodePoint > 0x10FFFF)
         return false;
        AppendUTF8(Val, CodePoint);
      };
     return true;
   };
  // text: one blank separates the length from the payload, whose own
  // leading characters (if any) follow it
  int c=GetC();
  if (c==' ')
   c=GetC();
  for (int i=0; i<Len; i++)
   { if (c==EOF)
      return false;
     Val.push_back(static_cast<char>(c));
     c=GetC();
   };
  UngetC(c);
  return true;
}

bool MPHTokenStream::SkipRestOfLine()
{
  int c;
  while ((c=GetC())!='\n')
   if (c==EOF)
    return false;
  return true;
}

/***************************************************************/
/* one element type inside a Mesh object                       */
/***************************************************************/
struct MPHElementType
{
  std::string Name;
  int NodesPerElement = 0;
  std::vector<int> Conn;         // NumElements * NodesPerElement entries
  std::vector<int> EntityIndex;  // either empty or one entry per element
};

struct MPHMeshObject
{
  int Version = 0;
  int SDim = 0;
  int LowestVertexIndex = 0;
  std::vector<double> Coords;    // SDim * NumVertices entries
  std::vector<MPHElementType> Types;
};

/***************************************************************/
/* skip a Selection object: version, label, the tag of the     */
/* Mesh it selects from, a dimension, and a list of entities   */
/* (layout per the COMSOL-published files, e.g. deal.II's      */
/* busbar_with_selections.mphtxt)                              */
/***************************************************************/
bool SkipMPHSelection(MPHTokenStream &TS, std::string &Err)
{
  int Version;
  if (!TS.ReadInt(Version))
   { Err="error reading Selection object version"; return false; }
  std::string Label, MeshTag;
  int Dimension, NumEntities;
  if (   !TS.ReadString(Label) || !TS.ReadString(MeshTag)
      || !TS.ReadInt(Dimension) || !TS.ReadInt(NumEntities)
      || NumEntities < 0 || NumEntities > MaxListLen)
   { Err="malformed Selection object"; return false; }
  for (int ne=0; ne<NumEntities; ne++)
   { int Entity;
     if (!TS.ReadInt(Entity))
      { Err="truncated Selection entity list"; return false; }
   };
  return true;
}

/***************************************************************/
/* read one Mesh object (version 2 or 4)                       */
/***************************************************************/
bool ReadMPHMeshObject(MPHTokenStream &TS, MPHMeshObject &M, std::string &Err)
{
  auto Fail = [&TS, &Err](const std::string &What)
   { char Buffer[256];
     snprintf(Buffer, sizeof(Buffer), "%s: %s", TS.Where().c_str(), What.c_str());
     Err = Buffer;
     return false;
   };

  if (!TS.ReadInt(M.Version) || (M.Version!=2 && M.Version!=4))
   return Fail("unsupported Mesh object version (supported: 2, 4)");
  if (!TS.ReadInt(M.SDim) || (M.SDim!=2 && M.SDim!=3))
   return Fail("unsupported mesh space dimension sdim (supported: 2, 3)");

  int NumVertices=0;
  if (!TS.ReadInt(NumVertices) || NumVertices < 0 || NumVertices > MaxNumVertices)
   return Fail("invalid number of mesh vertices");
  if (!TS.ReadInt(M.LowestVertexIndex))
   return Fail("error reading lowest mesh vertex index");

  M.Coords.resize(static_cast<std::size_t>(NumVertices) * M.SDim);
  for (auto &Coord : M.Coords)
   if (!TS.ReadDouble(Coord))
    return Fail("error reading mesh vertex coordinates");

  int NumElementTypes=0;
  if (!TS.ReadInt(NumElementTypes) || NumElementTypes < 0 || NumElementTypes > MaxNumETypes)
   return Fail("invalid number of element types");

  for (long long net=0; net<NumElementTypes; net++)
   {
     MPHElementType ET;
     // the type header is just the length-prefixed type name
     // ("3 tri # type name": the '3' is the string length of "tri")
     if (!TS.ReadString(ET.Name))
      return Fail("error reading element type name");
     if (!TS.ReadInt(ET.NodesPerElement) || ET.NodesPerElement < 0)
      return Fail("invalid number of vertices per element for type '" + ET.Name + "'");

     int NumElements=0;
     if (   !TS.ReadInt(NumElements) || NumElements < 0
         || NumElements > MaxNumElements
         || (ET.NodesPerElement > 0
             && NumElements * ET.NodesPerElement > MaxNumElements))
      return Fail("invalid number of elements for type '" + ET.Name + "'");

     ET.Conn.resize(static_cast<std::size_t>(NumElements) * ET.NodesPerElement);
     for (auto &Node : ET.Conn)
      if (!TS.ReadInt(Node))
       return Fail("error reading connectivity of type '" + ET.Name + "'");

     /* Mesh version 2 adds element parameter values and, after the
        geometric entity indices, up/down element pairs; both are
        irrelevant for scuff-EM but must be consumed to stay aligned. */
     if (M.Version==2)
      {
        int LocalNParam=0, NumParams=0;
        if (   !TS.ReadInt(LocalNParam) || !TS.ReadInt(NumParams)
            || LocalNParam < 0 || NumParams < 0
            || (TS.IsBinary()
                && LocalNParam * NumParams * ET.NodesPerElement > MaxNumElements))
         return Fail("invalid element parameter record for type '" + ET.Name + "'");
        if (TS.IsBinary())
         { double Discard;
           for (long long np=0;
                np < NumParams*LocalNParam*ET.NodesPerElement; np++)
            if (!TS.ReadDouble(Discard))
             return Fail("truncated element parameter values of type '" + ET.Name + "'");
         }
        else
         for (long long np=0; np<NumParams; np++)
          if (!TS.SkipRestOfLine())
           return Fail("truncated element parameter values of type '" + ET.Name + "'");
      };

     int NumIndices=0;
     if (!TS.ReadInt(NumIndices) || NumIndices < 0
         || (NumIndices != 0 && NumIndices != NumElements))
      return Fail("invalid number of geometric entity indices for type '" + ET.Name + "'");
     if (NumIndices > 0)
      { ET.EntityIndex.resize(static_cast<std::size_t>(NumIndices));
        for (auto &Index : ET.EntityIndex)
         if (!TS.ReadInt(Index))
          return Fail("error reading geometric entity indices of type '" + ET.Name + "'");
      };

     if (M.Version==2)
      { int NumUpDownPairs=0;
        if (!TS.ReadInt(NumUpDownPairs) || NumUpDownPairs < 0
            || NumUpDownPairs > MaxNumElements)
         return Fail("invalid number of up/down element pairs for type '" + ET.Name + "'");
        for (long long np=0; np<2*NumUpDownPairs; np++)
         { int Discard;
           if (!TS.ReadInt(Discard))
            return Fail("truncated up/down element pairs of type '" + ET.Name + "'");
         };
      };

     M.Types.push_back(std::move(ET));
   };

  return true;
}

/***************************************************************/
/* extract the surface triangulation from a parsed Mesh object */
/* and fill in the VertexCoordinates / PanelVertexIndices       */
/* outputs with the MeshTag-selected triangle set (welded).     */
/***************************************************************/
char *BuildPanelsFromMPHMesh(const MPHMeshObject &M, const char *FileName, int MeshTag,
                             dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  struct RawTriangle { int V[3]; int Entity; };

  std::vector<RawTriangle> Tris;
  std::set<int> AvailableEntities;
  std::vector<std::string> OtherTypeNames;
  bool HaveSurfaceElements=false;
  for (const MPHElementType &ET : M.Types)
   {
     // COMSOL's numbering convention places the corner nodes first for
     // every order (tri2 adds the mid-edge nodes 0-1, 0-2, 1-2 after the
     // corners; quad2 adds its mid-edge and centre nodes likewise), so
     // the first 3/4 connectivity entries of tri*/quad* elements are the
     // corners of the linear triangle/quadrilateral.
     bool IsTri  = (ET.Name.rfind("tri",  0) == 0);
     bool IsQuad = (ET.Name.rfind("quad", 0) == 0);
     if (!IsTri && !IsQuad)
      { if (!ET.Conn.empty())
         OtherTypeNames.push_back(ET.Name);
        continue;
      };

     const int NumCorners = IsTri ? 3 : 4;
     if (ET.NodesPerElement < NumCorners)
      return vstrdup("%s: element type '%s' has %i nodes per element (expected >= %i)",
                     FileName, ET.Name.c_str(), ET.NodesPerElement, NumCorners);

     const std::size_t Stride = static_cast<std::size_t>(ET.NodesPerElement);
     for (std::size_t ne=0; ne+Stride<=ET.Conn.size(); ne+=Stride)
      { const int *E = &ET.Conn[ne];
        const int Entity = ET.EntityIndex.empty() ? 0 : ET.EntityIndex[ne / Stride];
        AvailableEntities.insert(Entity);
        HaveSurfaceElements=true;
        if (IsTri)
         Tris.push_back({{E[0], E[1], E[2]}, Entity});
        else // quad: corners are numbered in tensor order (x fastest), so
             // the vertex ring is E[0], E[1], E[3], E[2]
         { Tris.push_back({{E[0], E[1], E[3]}, Entity});
           Tris.push_back({{E[0], E[3], E[2]}, Entity});
         };
      };
   };

  if (!HaveSurfaceElements)
   { std::string Types;
     for (const std::string &Name : OtherTypeNames)
      { if (!Types.empty())
         Types += ", ";
        Types += Name;
      };
     return vstrdup("%s: mesh contains no triangular or quadrilateral elements "
                    "(element types found: %s)", FileName,
                    Types.empty() ? "none" : Types.c_str());
   };

  if (MeshTag >= 0)
   { std::vector<RawTriangle> Selected;
     for (const RawTriangle &T : Tris)
      if (T.Entity == MeshTag)
       Selected.push_back(T);
     if (Selected.empty())
      { std::string Entities;
        for (int Entity : AvailableEntities)
         { if (!Entities.empty())
            Entities += " ";
           Entities += std::to_string(Entity);
         };
        return vstrdup("%s: MESHFILE tag %i selects no elements "
                       "(available geometric entity indices: %s)",
                       FileName, MeshTag, Entities.c_str());
      };
     Tris.swap(Selected);
   };

  if (Tris.empty())
   return vstrdup("%s: mesh contains no triangular elements", FileName);

  VertexCoordinates.clear();
  VertexCoordinates.reserve(M.Coords.size() + (M.SDim==2 ? M.Coords.size()/2 : 0));
  if (M.SDim==2)
   { // planar mesh: embed in the z=0 plane
     for (std::size_t nv=0; nv<M.Coords.size(); nv+=2)
      { VertexCoordinates.push_back(M.Coords[nv]);
        VertexCoordinates.push_back(M.Coords[nv+1]);
        VertexCoordinates.push_back(0.0);
      };
   }
  else
   VertexCoordinates.assign(M.Coords.begin(), M.Coords.end());

  const long long NumVertices = static_cast<long long>(M.Coords.size()) / M.SDim;
  PanelVertexIndices.clear();
  PanelVertexIndices.reserve(Tris.size()*3);
  for (const RawTriangle &T : Tris)
   for (int k=0; k<3; k++)
    { const long long Index = static_cast<long long>(T.V[k]) - M.LowestVertexIndex;
      if (Index < 0 || Index >= NumVertices)
       return vstrdup("%s: element references vertex %i outside the mesh "
                      "(0-based range after subtracting lowest vertex index %i is "
                      "[0,%lld))", FileName, T.V[k], M.LowestVertexIndex, NumVertices);
      PanelVertexIndices.push_back(static_cast<int>(Index));
    };

  // mesh-scale-relative vertex welding, as for the GMSH readers
  const std::vector<int> WeldMap = PostProcessMeshVertices(VertexCoordinates, FileName);
  for (int &Index : PanelVertexIndices)
   Index = WeldMap[static_cast<std::size_t>(Index)];

  return nullptr;
}

/***************************************************************/
/* shared top-level parser for both serializations             */
/***************************************************************/
char *ParseMPHMeshFileImpl(FILE *Fp, const char *FileName, int MeshTag,
                           dVec &VertexCoordinates, iVec &PanelVertexIndices,
                           bool Binary, bool *RecognizedModern)
{
  *RecognizedModern = false;
  MPHTokenStream TS(Fp, FileName, Binary);
  if (Binary && !TS.LittleEndianHost())
   return vstrdup("%s: reading .mphbin files requires a little-endian host", FileName);

  int Major=0, Minor=0;
  if (!TS.ReadInt(Major) || !TS.ReadInt(Minor))
   return vstrdup("%s: %s: missing COMSOL file version header (expected two integers)",
                  FileName, TS.Where().c_str());

  int NumTags=0;
  if (!TS.ReadInt(NumTags) || NumTags < 0 || NumTags > MaxListLen)
   return vstrdup("%s: %s: invalid number of tags", FileName, TS.Where().c_str());
  for (long long nt=0; nt<NumTags; nt++)
   { std::string Tag;
     if (!TS.ReadString(Tag))
      return vstrdup("%s: %s: error reading tag list", FileName, TS.Where().c_str());
   };

  int NumTypes=0;
  if (!TS.ReadInt(NumTypes) || NumTypes < 0 || NumTypes > MaxListLen)
   return vstrdup("%s: %s: invalid number of types", FileName, TS.Where().c_str());
  for (long long nt=0; nt<NumTypes; nt++)
   { std::string Type;
     if (!TS.ReadString(Type))
      return vstrdup("%s: %s: error reading type list", FileName, TS.Where().c_str());
   };

  MPHMeshObject Mesh;
  bool HaveMesh=false;
  for(;;)
   {
     int A=0, B=0, C=0;
     const bool GotA = TS.ReadInt(A);
     const bool GotB = GotA && TS.ReadInt(B);
     const bool GotC = GotB && TS.ReadInt(C);
     if (!GotC)
      { if (HaveMesh)
         break;   // clean end of file after the Mesh object
        return vstrdup("%s: %s: unexpected end of file before any Mesh object",
                       FileName, TS.Where().c_str());
      };
     if (A!=0 || B!=0 || C!=1)
      { if (HaveMesh)
         break;   // tolerate unrecognized trailing data after the Mesh object
        return vstrdup("%s: %s: malformed object header (%i %i %i; expected 0 0 1)",
                       FileName, TS.Where().c_str(), A, B, C);
      };

     std::string Class;
     if (!TS.ReadString(Class))
      return vstrdup("%s: %s: error reading object class name",
                     FileName, TS.Where().c_str());

     if (Class == "Mesh")
      { if (HaveMesh)
         break;   // use the first Mesh object in the file
        *RecognizedModern = true;   // a Mesh object was found: this IS a
                                    // modern file even if its contents fail
                                    // to parse
        std::string Err;
        if (!ReadMPHMeshObject(TS, Mesh, Err))
         return vstrdup("%s: %s: %s", FileName, TS.Where().c_str(), Err.c_str());
        HaveMesh=true;
      }
     else if (Class == "Selection")
      { std::string Err;
        if (!SkipMPHSelection(TS, Err))
         { if (HaveMesh)
            break;
           return vstrdup("%s: %s: %s", FileName, TS.Where().c_str(), Err.c_str());
         };
      }
     else
      { if (HaveMesh)
         break;   // unknown object; its length cannot be known, so stop here
        return vstrdup("%s: unsupported object class '%s' before any Mesh object "
                       "(scuff-EM reads COMSOL mesh files, not full .mph model files)",
                       FileName, Class.c_str());
      };
   };

  char *ErrMsg = BuildPanelsFromMPHMesh(Mesh, FileName, MeshTag,
                                        VertexCoordinates, PanelVertexIndices);
  if (ErrMsg)
   *RecognizedModern = true;
  return ErrMsg;
}

} // namespace

/***************************************************************/
/* read a .mphtxt file: try the modern (versioned-object)      */
/* layout first, then fall back to the classic COMSOL export   */
/* layout parsed by ParseComsolFile().                         */
/***************************************************************/
char *ParseComsolMeshFile(FILE *Fp, const char *FileName, int MeshTag,
                          dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  bool RecognizedModern = false;
  char *ModernErr = ParseMPHMeshFileImpl(Fp, FileName, MeshTag,
                                         VertexCoordinates, PanelVertexIndices,
                                         /*Binary=*/false, &RecognizedModern);
  if (ModernErr==nullptr)
   return nullptr;
  if (RecognizedModern)
   return ModernErr;   // modern content failed to parse: a classic-layout
                       // retry would only misparse the same bytes

  std::rewind(Fp);
  char *ClassicErr = ParseComsolFile(Fp, FileName, MeshTag,
                                     VertexCoordinates, PanelVertexIndices);
  if (ClassicErr==nullptr)
   { free(ModernErr); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory) -- vstrdup results are freed, matching the library's char*-string convention
     return nullptr;
   };

  char *Combined = vstrdup("%s: not recognizable as a modern COMSOL mesh file (%s) "
                           "or as a classic COMSOL export (%s)",
                           FileName, ModernErr, ClassicErr);
  free(ModernErr);   // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  free(ClassicErr);  // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  return Combined;
}

/***************************************************************/
/* read a binary .mphbin file (modern layout; the classic      */
/* COMSOL export had no binary serialization)                  */
/***************************************************************/
char *ParseMPHBinFile(FILE *Fp, const char *FileName, int MeshTag,
                      dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  bool RecognizedModern = false;
  return ParseMPHMeshFileImpl(Fp, FileName, MeshTag,
                              VertexCoordinates, PanelVertexIndices,
                              /*Binary=*/true, &RecognizedModern);
}

} // namespace scuff
