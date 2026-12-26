/* Copyright (C) 2005-2011 M. T. Homer Reid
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
 * RWGSurface.cc -- implementation of some methods in the RWGSurface
 *               -- class (this is the class formerly known as RWGObject)
 *
 * homer reid    -- 3/2007
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>
#include <ctype.h>

#include <filesystem>
#include <string>
#include <string_view>
#include <algorithm>
#include <tuple>

#include <libhrutil.h>

#include "libscuff.h"
#include "ParseMeshFiles.h"
#include "cmatheval.h"

namespace scuff {

#define MAXSTR 1000
#define MAXTOK 50  

/*-----------------------------------------------------------------*/
/*- initialize geometric quantities stored within an RWGPanel      */
/*-----------------------------------------------------------------*/
void InitRWGPanel(RWGPanel *P, double *Vertices)
{
  double *V[3]; 
  V[0]=Vertices + 3*P->VI[0];
  V[1]=Vertices + 3*P->VI[1];
  V[2]=Vertices + 3*P->VI[2];

  /* calculate centroid */ 
  for(int i=0; i<3; i++)
   P->Centroid[i]=(V[0][i] + V[1][i] + V[2][i])/3.0;

  /* calculate bounding radius */ 
  P->Radius=VecDistance(P->Centroid,V[0]);
  P->Radius=fmax(P->Radius,VecDistance(P->Centroid,V[1]));
  P->Radius=fmax(P->Radius,VecDistance(P->Centroid,V[2]));

  /* 
   * compute panel normal. notice that this computation preserves a  
   * right-hand rule: if we curl the fingers of our right hand       
   * around the triangle with the edges traversed in the order       
   * V[0]-->V[1], V[1]-->V[2], V[2]-->V[0], then our thumb points
   * in the direction of the panel normal.
   * 
   * 20121114 update: we may subsequently need to flip the sign of 
   * the panel normal to ensure that it points into the exterior 
   * medium for the surface in question, and by that time it 
   * will be too late to reorder the panel vertices (because, 
   * among other things, RWGEdge structures that depend on them 
   * will have been defined) which means that the right-hand-rule
   * convention for the panel normal may not be preserved and must 
   * not be relied upon.
   * TODO: FIXME
   *                  
   */ 
  double VA[3], VB[3];
  VecSub(V[1],V[0],VA);
  VecSub(V[2],V[0],VB);
  VecCross(VA,VB,P->ZHat);
  if (P->ZHatFlipped)
   VecScale(P->ZHat, -1.0);

  P->Area=0.5*VecNormalize(P->ZHat);
}

/*-----------------------------------------------------------------*/
/*- Initialize and return a pointer to a new RWGPanel structure. -*/
/*-----------------------------------------------------------------*/
RWGPanel *NewRWGPanel(double *Vertices, int iV1, int iV2, int iV3, int Index=0)
{ 
  RWGPanel *P=(RWGPanel *)mallocEC(sizeof *P);
  P->VI[0]=iV1;
  P->VI[1]=iV2;
  P->VI[2]=iV3;
  P->Index=Index;
  P->ZHatFlipped=false;
  InitRWGPanel(P, Vertices);
  return P;
}

/*--------------------------------------------------------------*/
/*-  Parser that begins reading an open .scuffgeo file         -*/
/*-  immediately after a line of the form                      -*/
/*   OBJECT MyObjectLabel or SURFACE MySurfaceLabel.           -*/
/*--------------------------------------------------------------*/
char *RWGSurface::ParseOBJECTSURFACESection(FILE *f, int *LineNum)
{ 
  char Line[MAXSTR];
  while ( fgets(Line, MAXSTR, f) )
   { 
     /*--------------------------------------------------------------*/
     /*- skip blank lines and comments ------------------------------*/
     /*--------------------------------------------------------------*/
     (*LineNum)++;
     char LineCopy[MAXSTR];
     strncpy(LineCopy,Line,MAXSTR);
     char *Tokens[MAXTOK];
     int NumTokens=Tokenize(LineCopy, Tokens, MAXTOK);
     if ( NumTokens==0 || Tokens[0][0]=='#' )
      continue; 

     /*--------------------------------------------------------------*/
     /*- switch off based on first token on the line ----------------*/
     /*--------------------------------------------------------------*/
     if ( !StrCaseCmp(Tokens[0],"MESHFILE") )
      { if (NumTokens!=2) return strdupEC("MESHFILE keyword requires one argument");
        MeshFileName=strdupEC(Tokens[1]);
      }
     else if ( !StrCaseCmp(Tokens[0],"MESHTAG") )
      { if (NumTokens!=2) return strdupEC("MESHTAG keyword requires one argument");
        sscanf(Tokens[1],"%i",&MeshTag);
      }
     else if ( !StrCaseCmp(Tokens[0],"MATERIAL") )
      { 
        if (NumTokens!=2) return strdupEC("MATERIAL keyword requires one argument");
        if (!IsObject) return strdupEC("MATERIAL keyword may not be used in SURFACE...ENDSURFACE sections");
        MaterialName = strdupEC(Tokens[1]);
        RegionLabels[0] = strdupEC("EXTERIOR");
        RegionLabels[1] = strdupEC(Label); // i.e. this->Label
        MaterialRegionsLineNum = *LineNum;
        IsPEC = !StrCaseCmp(MaterialName,"PEC");
      }
     else if ( !StrCaseCmp(Tokens[0],"REGIONS") )
      { 
        if (IsObject) return strdupEC("REGIONS keyword may not be used in OBJECT...ENDOBJECT sections");
        if (NumTokens<2 || NumTokens>3) return strdupEC("REGIONS keyword requires one or two arguments");
        MaterialRegionsLineNum = *LineNum;
        IsPEC = (NumTokens==2);
        RegionLabels[0] = strdupEC(Tokens[1]);
        RegionLabels[1] = strdupEC( IsPEC ? "PEC" : Tokens[2] );
      }
     else if ( !StrCaseCmp(Tokens[0],"DISPLACED") || !StrCaseCmp(Tokens[0],"ROTATED") )
      { 
        // try to parse the line as a geometrical transformation.
        // note that OTGT is used as a running GTransformation that may
        // be augmented by multiple DISPLACED ... and/or ROTATED ...
        // lines within the OBJECT...ENDOBJECT or SURFACE...ENDSURFACE section, 
        // and which is applied to the object at its birth and subsequently 
        // discarded.
        // in particular, OTGT is NOT stored as the 'GT' field inside 
        // the RWGSurface class, which is intended to be used for
        // transformations that are applied and later un-applied 
        // during the life of the object/surface.
        int TokensConsumed;
	auto NewOTGT = std::make_unique<GTransformation>(Tokens, NumTokens, &ErrMsg, &TokensConsumed);
        if (ErrMsg) return ErrMsg;
        if (TokensConsumed!=NumTokens) return strdupEC("junk at end of line");
        if (OTGT==nullptr)
         OTGT=std::move(NewOTGT);
        else
         OTGT->Transform(*NewOTGT);
      }
     else if ( !StrCaseCmp(Tokens[0],"SURFACE_IMPEDANCE") )
      { if (NumTokens<2) return strdupEC("no argument specified for SURFACE_CONDUCTIVITY");

        /* try to create a cevaluator for the user's function */
        char *ZetaString=Line; 
        while (strchr(" \t\n",*ZetaString)) // skip forward to the start of the 
         ZetaString++;                        //  actual expression
        ZetaString+=strlen("SURFACE_IMPEDANCE");
        int SSLength=strlen(ZetaString);
        if (SSLength>=1 && ZetaString[SSLength-1]=='\n') 
         ZetaString[SSLength-1]=0;
        SurfaceZeta=cevaluator_create(ZetaString);
        if (SurfaceZeta==nullptr) return vstrdup("invalid SURFACE_IMPEDANCE %s",ZetaString);

        /* these calls are required for thread safety, and they     */
        /* mandate that the w, x, y, z values be specified in that  */
        /* order in the 'values' parameter to cevaluator_evaluate() */ 
        cevaluator_set_var_index(SurfaceZeta, "w", 0);
        cevaluator_set_var_index(SurfaceZeta, "x", 1);
        cevaluator_set_var_index(SurfaceZeta, "y", 2);
        cevaluator_set_var_index(SurfaceZeta, "z", 3);
        Log("Surface %s has surface impedance Zeta=%s.\n",Label,cevaluator_get_string(SurfaceZeta));
      }
     else if (   !StrCaseCmp(Tokens[0],"ENDOBJECT") || !StrCaseCmp(Tokens[0],"ENDSURFACE") )
      return nullptr; // successfully parsed section in file
     else
      return vstrdup("unknown keyword %s in %s section",Tokens[0],IsObject ? "OBJECT" : "SURFACE");
   }
 return vstrdup("unexpected end of file (unterminated %s section)",IsObject ? "OBJECT" : "SURFACE" );
}

/***************************************************************/
/* Non-class-method helper subroutine for the RWGSurface       */
/* constructor that attempts to read vertices and panels from  */
/* one of a number of supported mesh file types.               */
/* On error, the return value is an error-message string.      */
/* On success, the return value is NULL and the *MeshFileDir,  */
/* VertexCoordinates, and PanelVertexIndices fields are        */
/* filled in.                                                  */
/***************************************************************/
char *ParseMeshFile(char *MeshFileName, int MeshTag, char **MeshFileDir,
                    dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  /*------------------------------------------------------------*/
  /*- try to open the mesh file. we look in several places:     */
  /*- (a) the current working directory                         */
  /*- (b) any directories that may have been specified by       */
  /*-     MESHPATH statements in .scuffgeo files or via the     */
  /*-     SCUFF_MESH_PATH environment variable                  */
  /*------------------------------------------------------------*/
  char *Dir=nullptr;
  FILE *MeshFile=fopenPath(getenv("SCUFF_MESH_PATH"), MeshFileName, "rb", &Dir);
  if (!MeshFile) return vstrdup("could not open file %s",MeshFileName);
  struct FileCloser {
    FILE *Fp = nullptr;
    ~FileCloser() { if (Fp != nullptr) fclose(Fp); } // NOLINT(cppcoreguidelines-owning-memory) -- fopenPath returns raw FILE*
  } Closer{MeshFile};

  std::error_code FsEc;
  const std::string FullPath =
    (std::filesystem::exists(MeshFileName, FsEc) || Dir == nullptr || Dir[0] == '\0')
      ? std::string(MeshFileName)
      : (std::string(Dir) + "/" + MeshFileName);
  Log(" Opened mesh file %s", FullPath.c_str());
  *MeshFileDir = Dir ? strdup(Dir) : nullptr;

  /*------------------------------------------------------------*/
  /*- Switch off based on the file type to read the mesh file:  */
  /*-  1. SCUFF_USE_LIBGMSH=1 (when built with libgmsh)         */
  /*-  2. file extension=.msh    --> ParseGMSHFile (native)     */
  /*-  3. file extension=.mphtxt --> ParseComsolMeshFile        */
  /*-                                (modern + classic layouts) */
  /*-  4. file extension=.mphbin --> ParseMPHBinFile (native)   */
  /*-  5. other extensions       --> ParseMeshWithLibGmsh       */
  /*------------------------------------------------------------*/
  const char *UseLibGmshEnv = getenv("SCUFF_USE_LIBGMSH");
  if (UseLibGmshEnv != nullptr && std::string_view(UseLibGmshEnv) == "1")
   { fclose(Closer.Fp); // NOLINT(cppcoreguidelines-owning-memory) -- release handle before libgmsh opens path
     Closer.Fp = nullptr;
     return ParseMeshWithLibGmsh(FullPath.c_str(), MeshTag, VertexCoordinates, PanelVertexIndices);
   }

  /* extension without the leading dot (the GetFileExtension contract) */
  std::string Ext = std::filesystem::path(MeshFileName).extension().string();
  if (!Ext.empty())
   Ext.erase(0, 1);
  if (!StrCaseCmp(Ext.c_str(), "msh"))
   return ParseGMSHFile(MeshFile, MeshFileName, MeshTag, VertexCoordinates, PanelVertexIndices);
  if (!StrCaseCmp(Ext.c_str(), "mphtxt"))
   return ParseComsolMeshFile(MeshFile, MeshFileName, MeshTag, VertexCoordinates, PanelVertexIndices);
  if (!StrCaseCmp(Ext.c_str(), "mphbin"))
   return ParseMPHBinFile(MeshFile, MeshFileName, MeshTag, VertexCoordinates, PanelVertexIndices);

  fclose(Closer.Fp); // NOLINT(cppcoreguidelines-owning-memory) -- release handle before libgmsh opens path
  Closer.Fp = nullptr;
  return ParseMeshWithLibGmsh(FullPath.c_str(), MeshTag, VertexCoordinates, PanelVertexIndices);
}

/*--------------------------------------------------------------*/
/*-  RWGSurface class constructor that begins reading an open  -*/
/*-  .scuffgeo file immediately after a line like either       -*/ 
/*   OBJECT MyObjectLabel or SURFACE MySurfaceLabel.           -*/
/*-  (Keyword is either "OBJECT" or "SURFACE.")                -*/
/*-  On return, if an object was successfully created, its     -*/
/*-   ErrMsg field is NULL, and the file read pointer points   -*/
/*-   the line immediately following the ENDOBJECT/ENDSURFACE  -*/
/*-   line.                                                    -*/
/*-  If there was an error in parsing the section, the ErrMsg  -*/
/*-   field points to an error message.                        -*/
/*--------------------------------------------------------------*/
RWGSurface::RWGSurface(FILE *f, const char *pLabel, int *LineNum, const char *Keyword)
{ 
  SurfaceZeta=nullptr;
  MeshTag=-1;
  MeshFileName=MeshFileDir=nullptr;
  MaterialName=nullptr;
  RegionLabels[0]=RegionLabels[1]=nullptr;
  Label = strdupEC(pLabel);
  IsPEC=true;
  IsObject=!StrCaseCmp(Keyword, "OBJECT");

  ErrMsg = ParseOBJECTSURFACESection(f, LineNum);
  if (ErrMsg) return;

  if (MeshFileName==nullptr)
   { ErrMsg=vstrdup("%s section must include a MESHFILE specification",Keyword);
     return;
   }

  dVec VertexCoordinates;
  iVec PanelVertexIndices;
  ErrMsg=ParseMeshFile(MeshFileName, MeshTag, &MeshFileDir, VertexCoordinates, PanelVertexIndices);
  if (ErrMsg) return;

  // if we are an OBJECT and there was no MATERIAL specification,
  // or we are a SURFACE and there was no REGIONS specification, then
  // we consider ourselves to be a PEC surface in the exterior medium.
  if ( RegionLabels[0]==nullptr )
   { IsPEC=true;
     RegionLabels[0] = strdupEC("EXTERIOR");
     RegionLabels[1] = strdupEC("PEC");
   }

  // ok, all checks passed, now on to the main body of the class constructor.
  ErrMsg=InitRWGSurface(VertexCoordinates, PanelVertexIndices);
}

/*--------------------------------------------------------------*/
/*- This construct creates an RWGSurface that does not belong  -*/
/*- to any RWGGeometry. Useful for flux meshes, etc.           -*/
/*--------------------------------------------------------------*/
RWGSurface::RWGSurface(const char *MeshFile, int pMeshTag)
{
  MeshFileName=strdup(MeshFile);
  MeshFileDir=nullptr;
  MeshTag=pMeshTag;
  Label=strdup(MeshFile);
  SurfaceZeta=nullptr;
  MaterialName=RegionLabels[0]=RegionLabels[1]=nullptr;
  IsPEC=true;
  dVec VertexCoordinates;
  iVec PanelVertexIndices;
  ErrMsg=ParseMeshFile(MeshFileName, MeshTag, &MeshFileDir, VertexCoordinates, PanelVertexIndices);
  if (ErrMsg) return;
  ErrMsg=InitRWGSurface(VertexCoordinates, PanelVertexIndices);
}

/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
RWGSurface::RWGSurface(dVec VertexCoordinates, iVec PanelVertexIndices, const char *pLabel)
{ 
  if ( VertexCoordinates.size() % 3) 
   ErrExit("number of vertex coordinates must be a multiple of 3");
  if ( PanelVertexIndices.size() % 3)
   ErrExit("number of panel vertex indices must be a multiple of 3");

  Label = strdup( pLabel ? pLabel : "ByHand");
  MeshFileName=vstrdup("Manual_NV%zu_NP%zu",VertexCoordinates.size() / 3, PanelVertexIndices.size() / 3 );
  MeshFileDir=nullptr;
  MeshTag=0;
  SurfaceZeta=nullptr;
  MaterialName=RegionLabels[0]=RegionLabels[1]=nullptr;
  IsPEC=1;
  ErrMsg=InitRWGSurface(VertexCoordinates,PanelVertexIndices);
}

/*--------------------------------------------------------------*/
/* Quadrilateral surface with corners at {X0 + n1*L1 + n2*L2 }  */
/* (n1,n2 \in [0,1]) meshed with N1, N2 triangles.              */
/*--------------------------------------------------------------*/
RWGSurface::RWGSurface(dVec X0, dVec L1, dVec L2, int N1, int N2, const char *pLabel)
{ 
  if ( X0.size()!=3 || L1.size()!=3 || L2.size()!=3 || N1==0 )
   { ErrMsg=vstrdup("invalid quadrilateral specified for RWGSurface");
     return;
   }

  if (N2==0) N2=N1;

  dVec VertexCoordinates;
  for(int n1=0; n1<=N1; n1++)
   for(int n2=0; n2<=N2; n2++)
    for(int Mu=0; Mu<3; Mu++)
     VertexCoordinates.push_back( X0[Mu] + n1*L1[Mu]/N1 + n2*L2[Mu]/N2);

  iVec PanelVertexIndices;
  for(int n1=0; n1<N1; n1++)
   for(int n2=0; n2<N2; n2++)
    { PanelVertexIndices.push_back( (n1+0)*(N2+1) + (n2+0) );
      PanelVertexIndices.push_back( (n1+1)*(N2+1) + (n2+0) );
      PanelVertexIndices.push_back( (n1+0)*(N2+1) + (n2+1) );
      PanelVertexIndices.push_back( (n1+1)*(N2+1) + (n2+0) );
      PanelVertexIndices.push_back( (n1+1)*(N2+1) + (n2+1) );
      PanelVertexIndices.push_back( (n1+0)*(N2+1) + (n2+1) );
    }

  MeshFileName=vstrdup("Screen_%i_%i",N1,N2);
  Label = strdup( pLabel ? pLabel : MeshFileName );
  MeshFileDir=MaterialName=RegionLabels[0]=RegionLabels[1]=nullptr;
  MeshTag=0;
  SurfaceZeta=nullptr;
  IsPEC=IsObject=true;
  ErrMsg=InitRWGSurface(VertexCoordinates,PanelVertexIndices);
}

/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
/*- Main body of RWGSurface constructor: Create an RWGSurface   */
/*- from a mesh file describing a discretized object,           */
/*- optionally with a rotation and/or displacement applied.     */
/*-                                                             */
/*- This routine assumes that the following internal class      */
/*- fields have been initialized: MeshFileName, MeshTag,        */
/*- Label, SurfaceZeta, RegionLabels, IsPEC, Vertices,          */
/*- NumVertices, Panels, NumPanels.                             */
/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
char *RWGSurface::InitRWGSurface(dVec VertexCoordinates, iVec PanelVertexIndices)
{ 
  /*------------------------------------------------------------*/
  /*- initialize simple fields ---------------------------------*/
  /*------------------------------------------------------------*/
  NumEdges=NumHalfRWGEdges=NumBCs=0;
  Edges=nullptr;
  HalfRWGEdges=nullptr;
  BCEdges=nullptr;
  NumBCEdges=nullptr;
  WhichBC=nullptr;
  ErrMsg=nullptr;
  kdPanels=nullptr;
  NumEdges=TotalStraddlers=0;
  PhasedBFCs=nullptr;
  tolVecClose=0.0;
  Origin[0]=Origin[1]=Origin[2]=0.0;

  NumVertices = VertexCoordinates.size() / 3;
  Vertices = (double *)memdup( &(VertexCoordinates[0]), 3*NumVertices*sizeof(double));
  if (OTGT) 
   { OTGT->Apply(Vertices, NumVertices);
     OTGT->Apply(Origin);
   }
  NumPanels = PanelVertexIndices.size() / 3;
  Panels=(RWGPanel **)mallocEC(NumPanels*sizeof(Panels[0]));
  for(int np=0; np<NumPanels; np++)
   Panels[np]=NewRWGPanel(Vertices,PanelVertexIndices[3*np+0],
                                   PanelVertexIndices[3*np+1],
                                   PanelVertexIndices[3*np+2],
                                   np);

  /* Upstream issue #139: zero-area panels (collapsed by vertex welding of
     an out-of-units mesh, duplicated elements, ...) silently poison every
     panel-pair kernel: the FIPPI/Taylor-Duffy cubatures divide by the panel
     size and yield SIGFPE or NaN avalanches. Diagnose at read time instead,
     naming the surface and the offending panels. */
  {
    int NumDegenerate=0, FirstDegenerate=-1;
    for(int np=0; np<NumPanels; np++)
     if ( !(Panels[np]->Area > 0.0) ) // catches zero and nonfinite
      { if (FirstDegenerate < 0) FirstDegenerate=np;
        NumDegenerate++; };
    if (NumDegenerate > 0)
     { RWGPanel *P0=Panels[FirstDegenerate];
       const ptrdiff_t V0Off = 3 * static_cast<ptrdiff_t>(P0->VI[0]);
       /* reported through the constructor's ErrMsg contract (not ErrExit):
          an ErrExit thrown from inside the constructor would skip the
          destructor and leak the panel/vertex arrays allocated above */
       return vstrdup("surface %s (mesh %s): %i of %i panels have zero or nonfinite"
               " area (first: panel %i, vertices %i %i %i at %g %g %g);"
               " the mesh is degenerate -- typically a length-unit mismatch"
               " (default unit is microns) welding distinct vertices"
               " together, or duplicated elements",
               Label ? Label : "unnamed",
               MeshFileName ? MeshFileName : "?",
               NumDegenerate, NumPanels, FirstDegenerate,
               P0->VI[0], P0->VI[1], P0->VI[2],
               Vertices[V0Off], Vertices[V0Off+1],
               Vertices[V0Off+2]);
     };
  }

  /* Upstream issue #139, second failure mode: mesh files that
     contain duplicated surface elements (pygmsh-generated meshes
     with coincident interfaces, or zero-area triangles that become
     exact duplicates after vertex welding) produce coincident panel
     pairs whose separation vanishes identically; the FIPPI cubature
     integrands then divide by that separation (SIGFPE under
     SCUFF_ABORT_ON_FPE, NaN avalanches otherwise). Detect duplicate
     vertex-index triples at read time and abort with a named
     diagnostic. (Coincident panels arising from *distinct* SURFACE
     clauses, e.g. stacked films, are unaffected: this check is
     per-surface.) */
  {
    struct TriKey { int a,b,c;
      bool operator<(const TriKey &o) const
       { return std::tie(a,b,c) < std::tie(o.a,o.b,o.c); } };
    std::vector<TriKey> tris;
    tris.reserve(NumPanels);
    for(int np=0; np<NumPanels; np++)
     { RWGPanel *P=Panels[np];
       int v[3]={ P->VI[0], P->VI[1], P->VI[2] };
       std::sort(v, v+3);
       tris.push_back({v[0],v[1],v[2]}); }
    std::sort(tris.begin(), tris.end());
    int FirstDup=-1, NumDup=0;
    for(int n=1; n<NumPanels; n++)
     if (!(tris[n] < tris[n-1]) && !(tris[n-1] < tris[n]))
      { if (FirstDup < 0) FirstDup=n;
        NumDup++; };
    if (NumDup > 0)
     return vstrdup("surface %s (mesh %s): %i duplicated mesh elements (first:"
             " vertices %i %i %i): coincident panels make the panel-pair"
             " singular integrals ill-defined (upstream issue #139 FPE/NaN"
             " avalanche); remove the duplicate elements from the mesh",
             Label ? Label : "unnamed",
             MeshFileName ? MeshFileName : "?",
             NumDup, tris[FirstDup].a, tris[FirstDup].b, tris[FirstDup].c);
  }

  /*------------------------------------------------------------*/
  /*- note: the 'OTGT' parameter to this function is distinct   */
  /*- from the 'GT' field inside the class body. the former is  */
  /*- an optional 'One-Time Geometrical Transformation' that is */
  /*- applied to the object once at its creation and is never   */
  /*- un-applied. the latter is designed to store a subsequent  */
  /*- temporary transformation that may be applied and then un- */
  /*- applied to the surface.                                   */
  /*------------------------------------------------------------*/

  /*------------------------------------------------------------*/
  /* gather necessary edge connectivity info. this is           */
  /* complicated enough to warrant its own separate routine.    */
  /*------------------------------------------------------------*/
  ErrMsg=InitEdgeList();
  if (ErrMsg) return ErrMsg;

  /*------------------------------------------------------------*/
  /*- After InitEdgeList, the Edges array has length NumEdges   */
  /*- and contains only full RWG edges, while the HalfRWGEdges  */
  /*- array has length NumHalfRWGEdges=NumExteriorEdges and     */
  /*- contains only half-RWG edges. (If any point-like RWGPorts */
  /*- are subsequently added, the HalfRWGEdges array will grow  */
  /*- to accommodate the resulting half-RWG edges, and          */
  /*- NumHalfRWGEdges will increase, but NumExteriorEdges will  */
  /*- remain constant.)                                         */
  /*-                                                           */
  /*- By default the HalfRWGEdges are not treated as degrees of */
  /*- freedom for expanding induced surface currents. This is   */
  /*- overridden if RWGGeometry::UserHRWGFunctions==true, in    */
  /*- which case the full content of the HalfRWGEdges array is  */
  /*- on to the end of the Edges array and NumEdges (and */
  /*- NumBFs, and thus the dimension of the SIE system) grows   */
  /*- accordingly.                                              */
  /*------------------------------------------------------------*/
  // NumHalfRWGEdges==0 (closed surface) leaves HalfRWGEdges null via
  // mallocEC(0), which made the unconditional memcpy below a
  // null-pointer-passed-to-nonnull UB hit under SCUFF_HALF_RWG for any
  // geometry mixing junction shells with closed bodies.
  if ( RWGGeometry::UseHRWGFunctions && NumHalfRWGEdges>0 )
   { Edges = (RWGEdge **)realloc(Edges, (NumEdges + NumHalfRWGEdges)*sizeof(RWGEdge *));
     memcpy(Edges + NumEdges, HalfRWGEdges, NumHalfRWGEdges * sizeof(RWGEdge *));
     for(int ne=NumEdges; ne<NumEdges + NumHalfRWGEdges; ne++)
      Edges[ne]->Index = ne;
     NumEdges += NumHalfRWGEdges;
     Log("Promoted %i exterior edges for surface %s to half-RWG basis functions.",NumHalfRWGEdges,Label);
   }

  /*------------------------------------------------------------*/
  /*- now that we have put the edges into a list, we can go    -*/
  /*- back and fill in the EdgeIndices field in each RWGPanel. -*/
  /*- EdgeIndices[i] = index of panel edge #i within the       -*/
  /*- parent RWGSurface. (This index is negative if the edge is-*/
  /*- an exterior (half-RWG) edge and UseHRWGFunctions==false. -*/
  /*------------------------------------------------------------*/
  for(int ne=0; ne<NumEdges; ne++)
   { RWGEdge *E = Edges[ne];
     Panels[ E->iPPanel ] -> EI[ E->PIndex ] = ne;
     if ( E->iMPanel!=-1 )
      Panels[ E->iMPanel ] -> EI[ E->MIndex ] = ne;
   }
  if ( !(RWGGeometry::UseHRWGFunctions) )
   for(int ne=0; ne<NumHalfRWGEdges; ne++)
    { RWGEdge *E=HalfRWGEdges[ne];
      Panels[E->iPPanel]->EI[E->PIndex] = -(ne+1);
    }

  /*------------------------------------------------------------*/
  /*- the number of basis functions that this object takes up   */
  /*- in the full BEM system is the number of internal edges    */
  /*- if it is a perfect electrical conductor, or 2 times the   */
  /*- number of internal edges otherwise.                       */
  /*------------------------------------------------------------*/
  NumBFs = IsPEC ? NumEdges : 2*NumEdges;
  IsClosed = (NumExteriorEdges == 0);

  UpdateBoundingBox();

  /*------------------------------------------------------------*/
  /*- 20150929 initialize the kdtri by default, instead of      */
  /*-          waiting until the first call to Contains()       */
  /*-          to do so. The reason for this change is that we  */
  /*-          want to make sure we form the kdtri prior to any */
  /*-          geometric transformation that may be carried out */
  /*-          on the object; this way, the kdtri always        */
  /*-          reflects the UNTRANSFORMED object, and hence when*/
  /*-          Contains(x) is called for an object that has been*/
  /*-          transformed, we can just untransform x to make   */
  /*-          the Contain() work correctly.                    */
  /*------------------------------------------------------------*/
  InitkdPanels(false);

  return nullptr;
} 

/***************************************************************/
/* RWGSurface destructor.                                       */
/***************************************************************/
RWGSurface::~RWGSurface()
{
  /* The free calls below are the ownership implementation for members
     malloc'd during mesh parsing; converting them to containers is part
     of the containerization backlog (G3.6).  InitEdgeList()'s error
     paths release their own state, but guard the arrays anyway so that
     any partially-constructed surface (NumEdges set before the arrays
     are filled) tears down safely. */
  // NOLINTBEGIN(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  if(Vertices) free(Vertices); // NOLINT(cppcoreguidelines-no-malloc)

  for(int np=0; np<NumPanels; np++)
   free(Panels[np]); // NOLINT(cppcoreguidelines-no-malloc)
  if(Panels) free(Panels); // NOLINT(cppcoreguidelines-no-malloc,bugprone-multi-level-implicit-pointer-conversion,cppcoreguidelines-owning-memory) -- legacy raw owning arrays, containerization backlog G3.6

  if (Edges)
   { for(int ne=0; ne<NumEdges; ne++)
      free(Edges[ne]);
     free(Edges); // NOLINT(cppcoreguidelines-no-malloc,bugprone-multi-level-implicit-pointer-conversion,cppcoreguidelines-owning-memory) -- legacy raw owning arrays, containerization backlog G3.6
   }

  // With SCUFF_HALF_RWG, the promoted half-RWG edge objects were copied
  // into the Edges array above, which then owns them: freeing them again
  // here was a double-free at teardown for every junction (open-surface)
  // geometry. Without promotion, HalfRWGEdges remains sole owner.
  // (Lattice surfaces may additionally have defragmented/reindexed the
  // array in AddStraddlers, where no promotion took place either.)
  if (!(RWGGeometry::UseHRWGFunctions) && HalfRWGEdges)
   for(int ne=0; ne<NumHalfRWGEdges; ne++)
    free(HalfRWGEdges[ne]);
  if (HalfRWGEdges) free(HalfRWGEdges); // NOLINT(cppcoreguidelines-no-malloc,bugprone-multi-level-implicit-pointer-conversion,cppcoreguidelines-owning-memory) -- legacy raw owning arrays, containerization backlog G3.6

  for(int nbc=0; nbc<NumBCs; nbc++)
   free(BCEdges[nbc]); // NOLINT(cppcoreguidelines-no-malloc,bugprone-multi-level-implicit-pointer-conversion,cppcoreguidelines-owning-memory) -- legacy raw owning arrays, containerization backlog G3.6
  if (BCEdges) free(BCEdges);
  if (NumBCEdges) free(NumBCEdges);
  if (WhichBC) free(WhichBC);

  if (PhasedBFCs) free(PhasedBFCs);
  if (SurfaceZeta) cevaluator_destroy(SurfaceZeta);

  if (MeshFileName) free(MeshFileName);
  if (MeshFileDir) free(MeshFileDir);
  if (Label) free(Label);
  if (ErrMsg) free(ErrMsg);

  if (MaterialName) free(MaterialName);
  if (RegionLabels[0]) free(RegionLabels[0]);
  if (RegionLabels[1]) free(RegionLabels[1]);

  kdtri_destroy(kdPanels);
  // NOLINTEND(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
}


/***************************************************************/
/* Evaluate this surface's SURFACE_IMPEDANCE expression at      */
/* frequency Omega and spatial point X. Returns 0 for surfaces  */
/* without a SURFACE_IMPEDANCE specification. The w,x,y,z       */
/* variable order matches the cevaluator_set_var_index calls    */
/* performed in the OBJECT/SURFACE section parser.              */
/***************************************************************/
cdouble RWGSurface::GetZeta(cdouble Omega, const double X[3]) const
{
  if (SurfaceZeta==nullptr) return 0.0;
  char *ParmNames[4]={ const_cast<char *>("w"),
                       const_cast<char *>("x"),
                       const_cast<char *>("y"),
                       const_cast<char *>("z") };
  cdouble ParmValues[4]={ Omega*MatProp::FreqUnit, X[0], X[1], X[2] };
  return cevaluator_evaluate(SurfaceZeta, 4, ParmNames, ParmValues);
}

/***************************************************************/
/* Representative point of the edge pair (neAlpha,neBeta): the  */
/* centroid of the panel shared by both edges (or of the edge   */
/* itself if the edges coincide or share no panel). This mirrors*/
/* the location at which AddSurfaceZetaContributionToBEMMatrix  */
/* evaluates position-dependent surface impedances.             */
/***************************************************************/
const double *RWGSurface::GetEdgePairPoint(int neAlpha, int neBeta) const
{
  RWGEdge *EAlpha = Edges[neAlpha];
  RWGEdge *EBeta  = Edges[neBeta];
  if (neAlpha==neBeta)
   return EAlpha->Centroid;
  if (   EAlpha->iPPanel==EBeta->iPPanel
      || EAlpha->iPPanel==EBeta->iMPanel )
   return Panels[EAlpha->iPPanel]->Centroid;
  if ( (EAlpha->iMPanel!=-1) &&
       (   (EAlpha->iMPanel==EBeta->iPPanel)
        || (EAlpha->iMPanel==EBeta->iMPanel) ) )
   return Panels[EAlpha->iMPanel]->Centroid;
  return EAlpha->Centroid;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void RWGSurface::UpdateBoundingBox()
{
  RMax[0] = RMax[1] = RMax[2] = -1.0e89;
  RMin[0] = RMin[1] = RMin[2] = +1.0e89;
  for(int np=0; np<NumPanels; np++)
   for(int nv=0; nv<3; nv++)
    for(int Mu=0; Mu<3; Mu++)
     { /* NB: nv is the panel-local vertex index; VI[nv] selects the
          global vertex.  The previous code indexed Vertices[3*nv+Mu],
          which covered only global vertices #0,#1,#2 regardless of
          the mesh, deflating RMin/RMax for every surface. */
       double *V=Vertices + static_cast<ptrdiff_t>(3)*(Panels[np]->VI[nv]);
       RMax[Mu] = fmax(RMax[Mu], V[Mu]);
       RMin[Mu] = fmin(RMin[Mu], V[Mu]);
     }
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void RWGSurface::Transform(const GTransformation *DeltaGT)
{ 
  if (DeltaGT==nullptr)
   return;

  /***************************************************************/
  /*- first apply the transformation to all points whose         */
  /*- coordinates we store inside the RWGSurface structure:      */
  /*- vertices, edge centroids, panel centroids, and the origin  */
  /*- of coordinates.                                            */
  /***************************************************************/
  /* vertices */
  DeltaGT->Apply(Vertices, NumVertices);

  /* edge centroids */
  for(int ne=0; ne<NumEdges; ne++)
    DeltaGT->Apply(Edges[ne]->Centroid, 1);
  for(int ne=0; ne<NumHalfRWGEdges; ne++)
    DeltaGT->Apply(HalfRWGEdges[ne]->Centroid, 1);

  /* origin */
  DeltaGT->Apply(Origin);

  /***************************************************************/
  /* reinitialize geometric data on panels (which takes care of  */ 
  /* transforming the panel centroids)                           */ 
  /***************************************************************/
  for(int np=0; np<NumPanels; np++)
   InitRWGPanel(Panels[np], Vertices);

  UpdateBoundingBox();

  /***************************************************************/
  /* update the internally stored GTransformation ****************/
  /***************************************************************/
  if (!GT)
    GT = std::make_unique<GTransformation>(DeltaGT);
  else
    GT->Transform(DeltaGT);
}

void RWGSurface::Transform(const char *format,...)
{
  va_list ap;
  char buffer[MAXSTR];
  va_start(ap,format);
  vsnprintfEC(buffer,MAXSTR,format,ap);

  GTransformation MyGT(buffer, &ErrMsg);
  if (ErrMsg)
   ErrExit(ErrMsg);
  Transform(&MyGT);
}

void RWGSurface::UnTransform()
{
  if (!GT)
   return;
 
  /***************************************************************/
  /* untransform vertices, edge centroids, origin                */
  /***************************************************************/
  GT->UnApply(Vertices, NumVertices);

  for(int ne=0; ne<NumEdges; ne++)
   GT->UnApply(Edges[ne]->Centroid, 1);
  for(int ne=0; ne<NumHalfRWGEdges; ne++)
   GT->UnApply(HalfRWGEdges[ne]->Centroid, 1);

  GT->UnApply(Origin);

  GT->Reset();

  /***************************************************************/
  /* reinitialize internal geometric data                        */ 
  /***************************************************************/
  for(int np=0; np<NumPanels; np++)
   InitRWGPanel(Panels[np], Vertices);
  UpdateBoundingBox();
}

/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
/*--------------------------------------------------------------*/
RWGEdge *RWGSurface::GetEdgeByIndex(int ne) const
{ if ( 0<=ne && ne<NumEdges )
   return Edges[ne];
  else if ( (-ne+1) < NumHalfRWGEdges )
   return HalfRWGEdges[ -(ne+1) ];
  else
   ErrExit("%s:%i: internal error(%i,%i,%i)",__FILE__,__LINE__,Index,NumEdges,ne);
  return nullptr; // never get here
}

} // namespace scuff
