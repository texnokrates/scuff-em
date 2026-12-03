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
 * RWGPorts.cc -- scuff-rf module for handling of 'ports' in
 *             -- RF/microwave structures
 *
 * homer reid  -- 9/2011
 */

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include <utility>
#include <vector>

#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>
#include <libscuffInternals.h>
#include <libSGJC.h>

#include "RWGPorts.h"

#define II cdouble(0.0,1.0)

#ifdef USE_OPENMP
#  include <omp.h>
#endif

/***************************************************************/
/* strict numeric conversions for port-file parsing (sscanf()  */
/* does not report conversion errors on malformed input)       */
/***************************************************************/
static bool ParseDouble(const char *s, double *d)
{
  char *End=nullptr;
  errno=0;
  double Value=strtod(s,&End);
  if ( End==s || *End!='\0' || errno==ERANGE )
   return false;
  *d=Value;
  return true;
}

static bool ParseInt(const char *s, int *i)
{
  char *End=nullptr;
  errno=0;
  long Value=strtol(s,&End,10);
  if ( End==s || *End!='\0' || errno==ERANGE )
   return false;
  *i=static_cast<int>(Value);
  return true;
}

using namespace scuff;

/***************************************************************/
/***************************************************************/
/***************************************************************/

/* slightly tricky: the panels associated with what we call the 'positive
 * edge' of an RWGPort carry the *negative* of the RWG subdomain function
 * associated with the port edge (in the sense that on these panels the
 * current flows *toward* the apex vertex and is sunk there, as opposed to
 * being sourced from there). Accordingly, throughout the code below the
 * contributions of positive-terminal panels enter the field/RHS expressions
 * with a minus sign, and the contributions of negative-terminal panels with
 * a plus sign. */

/***************************************************************/
/* compute the normal to the triangle defined by three points  */
/***************************************************************/
static void GetNormal(double *V1, double *V2, double *V3, double *Z)
{
  double A[3], B[3];
  VecSub(V2, V1, A);
  VecSub(V3, V2, B);
  VecCross(A, B, Z);
}

/***************************************************************/
/* return the cosine of the angle between two 3-vectors ********/
/***************************************************************/
static double CosAngle(double *L1, double *L2)
{
  double L1L1 = L1[0]*L1[0] + L1[1]*L1[1] + L1[2]*L1[2];
  double L2L2 = L2[0]*L2[0] + L2[1]*L2[1] + L2[2]*L2[2];
  double L1L2 = L1[0]*L2[0] + L1[1]*L2[1] + L1[2]*L2[2];
  return L1L2 / sqrt(L1L1*L2L2);
}

/***************************************************************/
/* return true if X lies on the line segment connecting V1 and V2 */
/*  (more specifically: if the shortest distance from X to the   */
/*   line segment is <1e-6 * the length of the line segment)     */
/***************************************************************/
static bool PointOnLineSegment(double *X, double *V1, double *V2)
{
  double A[3], B[3];

  VecSub( X, V1, A);
  VecSub(V2, V1, B);
  double A2  = A[0]*A[0] + A[1]*A[1] + A[2]*A[2];
  double B2  = B[0]*B[0] + B[1]*B[1] + B[2]*B[2];

  if ( A2<1.0e-12*B2 || fabs(A2-B2)<1.0e-12*B2 )
   return true;
  if ( A2 > B2 )
   return false;

  // the cosine of the angle between A and B is AdB/sqrt(A2*B2)
  // define the point to lie on the segment if the shortest
  // distance from the point to the segment is < 1e-6*length of segment
  // sqrt(A2) * sin(angle) < 1e-6*sqrt(B2)
  // A2 * (1-AdB^2/A2B2) < 1e-12*B2
  // (A2*B2 - AdB^2)  < 1e-12*B2*B2

  double AdB = A[0]*B[0] + A[1]*B[1] + A[2]*B[2];
  if (AdB<0.0)
   return false;
  if ( (A2*B2-AdB*AdB) > 1.0e-12*B2*B2 )
   return false;

  return true;

}

/***************************************************************/
/* return true if the point X lies within the polygon defined  */
/* by vertices V. (If V has only two vertices, i.e. it is a    */
/* line segment, this amounts to testing whether X lies on     */
/* that line segment.)                                         */
/*                                                             */
/* X[0..2] = X,Y,Z coordinates of evaluation point             */
/*                                                             */
/* V[0..2] = X,Y,Z coordinates of polygon vertex 1             */
/* V[3..5] = X,Y,Z coordinates of polygon vertex 2             */
/* etc.                                                        */
/*                                                             */
/* V must have (at least) 3*NumVertices entries.               */
/*                                                             */
/* All vertices should be coplanar; this is not checked.       */
/*                                                             */
/* If X coincides with one of the vertices, then the return    */
/* value is true.                                              */
/***************************************************************/
static bool PointInPolygon(double *X, double *V, int NumVertices)
{
  if (NumVertices==0)
   return false;
  else if (NumVertices==1)
   return VecEqualFloat(X,V);
  else if (NumVertices==2)
   return PointOnLineSegment(X, V+0, V+3);

  /*--------------------------------------------------------------*/
  /* 3 or more vertices; check that the normals to the triangles  */
  /* formed by X and all sequential pairs of vertices are parallel*/
  /*--------------------------------------------------------------*/
  double FirstZ[3], ThisZ[3], AD=0.0;
  GetNormal(V+0, V+3, X, FirstZ);
  for(int nv=1; nv<NumVertices; nv++)
   { GetNormal(V + static_cast<ptrdiff_t>(3)*nv,
               V + static_cast<ptrdiff_t>(3)*((nv+1)%NumVertices), X, ThisZ);
     AD=fabs(1.0-CosAngle(ThisZ,FirstZ)); // 'angle deviation'
     if (AD>1.0e-12)
      return false;
   };
  return true;
}

/***************************************************************/
/* construct a port-terminal entry for exterior edge #EI of S  */
/***************************************************************/
static RWGPortEdge MakeEdgePortEntry(RWGSurface *S, int EI)
{
  RWGEdge *E=S->HalfRWGEdges[EI];
  RWGPortEdge Entry;
  Entry.Surface    = S;
  Entry.PanelIndex = E->iPPanel;
  Entry.PaneliQ    = E->PIndex;
  Entry.Length     = E->Length;

  double *V1=S->Vertices + static_cast<ptrdiff_t>(3)*S->Panels[E->iPPanel]->VI[(E->PIndex+1)%3];
  double *V2=S->Vertices + static_cast<ptrdiff_t>(3)*S->Panels[E->iPPanel]->VI[(E->PIndex+2)%3];
  for(int d=0; d<3; d++)
   Entry.RefPoint[d]=0.5*(V1[d]+V2[d]);

  return Entry;
}

/***************************************************************/
/* append to Edges all exterior edges of S whose two endpoints */
/* both lie within the given polygon (if NumVertices==2 this   */
/* amounts to lying on the given line segment). Returns the    */
/* number of edges appended.                                   */
/***************************************************************/
static int CollectEdgesInPolygon(RWGSurface *S, double *PolygonVertices,
                                 int NumVertices,
                                 std::vector<RWGPortEdge> &Edges)
{
  int NumAdded=0;
  for(int nei=0; nei<S->NumExteriorEdges; nei++)
   {
     RWGEdge *E=S->HalfRWGEdges[nei];
     double *V1 = S->Vertices + static_cast<ptrdiff_t>(3)*E->iV1;
     double *V2 = S->Vertices + static_cast<ptrdiff_t>(3)*E->iV2;

     if (    PointInPolygon(V1, PolygonVertices, NumVertices)
          && PointInPolygon(V2, PolygonVertices, NumVertices)
        )
      { Edges.push_back(MakeEdgePortEntry(S, nei));
        NumAdded++;
      };
   };

  return NumAdded;
}

/***************************************************************/
/* append to Edges an entry for every panel in the geometry    */
/* that has a vertex at (or within SnapTol of) point X.        */
/* Returns the number of entries appended.                     */
/***************************************************************/
static int CollectPanelsAtPoint(RWGGeometry *G, const double X[3], double SnapTol,
                                std::vector<RWGPortEdge> &Edges)
{
  int NumAdded=0;
  for(int ns=0; ns<G->NumSurfaces; ns++)
   {
     RWGSurface *S=G->Surfaces[ns];
     for(int np=0; np<S->NumPanels; np++)
      {
        RWGPanel *Panel=S->Panels[np];
        for(int iv=0; iv<3; iv++)
         {
           double *V=S->Vertices + static_cast<ptrdiff_t>(3)*Panel->VI[iv];
           if ( VecDistance(X,V) > SnapTol )
            continue;

           // the port-terminal subdomain function on this panel is the
           // RWG-type function with apex at vertex iv; its reference
           // length is the length of the opposite edge in the panel
           double *V1=S->Vertices + static_cast<ptrdiff_t>(3)*Panel->VI[(iv+1)%3];
           double *V2=S->Vertices + static_cast<ptrdiff_t>(3)*Panel->VI[(iv+2)%3];

           RWGPortEdge Entry;
           Entry.Surface    = S;
           Entry.PanelIndex = np;
           Entry.PaneliQ    = iv;
           Entry.Length     = VecDistance(V1,V2);
           memcpy(Entry.RefPoint, V, 3*sizeof(double));

           Edges.push_back(Entry);
           NumAdded++;
         };
      };
   };

  return NumAdded;
}

/***************************************************************/
/* choose the terminal reference points as the (midpoints of)   */
/* the pair of port edges that are closest to each other; this  */
/* is a heuristic meant to identify the two sides of the 'gap'  */
/* at which the port voltage is to be measured.                 */
/***************************************************************/
static void AutoSelectRefPoints(RWGPort *Port)
{
  const std::vector<RWGPortEdge> &PEs=Port->P.Edges;
  const std::vector<RWGPortEdge> &MEs=Port->M.Edges;

  if ( !PEs.empty() )
   memcpy(Port->P.RefPoint, PEs[0].RefPoint, 3*sizeof(double));
  if ( !MEs.empty() )
   memcpy(Port->M.RefPoint, MEs[0].RefPoint, 3*sizeof(double));

  if ( PEs.empty() || MEs.empty() )
   { /* an unspecified negative terminal sits 'at infinity'; give its
        reference point a well-defined value (unused downstream) */
     if ( MEs.empty() )
      memcpy(Port->M.RefPoint, Port->P.RefPoint, 3*sizeof(double));
     return;
   };

  double MinDistance=VecDistance(PEs[0].RefPoint, MEs[0].RefPoint);
  for(size_t nppe=0; nppe<PEs.size(); nppe++)
   for(size_t nmpe=0; nmpe<MEs.size(); nmpe++)
    {
      double ThisDistance=VecDistance(PEs[nppe].RefPoint, MEs[nmpe].RefPoint);
      if ( ThisDistance < MinDistance )
       { MinDistance=ThisDistance;
         memcpy(Port->P.RefPoint, PEs[nppe].RefPoint, 3*sizeof(double));
         memcpy(Port->M.RefPoint, MEs[nmpe].RefPoint, 3*sizeof(double));
       };
    };
}

/***************************************************************/
/* state of the port clause currently being parsed             */
/***************************************************************/
struct PortUnderConstruction
{
  std::vector<RWGPortEdge> PEdges;
  std::vector<RWGPortEdge> MEdges;
  double PRefPoint[3]={0.0, 0.0, 0.0};
  double MRefPoint[3]={0.0, 0.0, 0.0};
  bool PRefPointSpecified=false;
  bool MRefPointSpecified=false;
};

/***************************************************************/
/* assemble the finished port from the state of the clause     */
/* currently being parsed                                      */
/***************************************************************/
static RWGPort FinishPort(PortUnderConstruction &PC,
                          const char *PortFileName, int LineNum)
{
  if ( PC.PEdges.empty() )
   ErrExit("%s:%i: no edges specified or detected for positive port",
           PortFileName,LineNum);

  RWGPort Port;
  Port.P.Edges=std::move(PC.PEdges);
  Port.M.Edges=std::move(PC.MEdges);

  for(const RWGPortEdge &Edge : Port.P.Edges) Port.P.Perimeter+=Edge.Length;
  for(const RWGPortEdge &Edge : Port.M.Edges) Port.M.Perimeter+=Edge.Length;

  AutoSelectRefPoints(&Port);

  if ( PC.PRefPointSpecified )
   memcpy(Port.P.RefPoint, PC.PRefPoint, 3*sizeof(double));
  if ( PC.MRefPointSpecified )
   memcpy(Port.M.RefPoint, PC.MRefPoint, 3*sizeof(double));

  return Port;
}

/***************************************************************/
/* port file syntax                                            */
/*                                                             */
/* (new, documented syntax) 1 or more PORT...ENDPORT clauses,  */
/* each defining the port terminals through vertex lists:      */
/*  PORT                                                       */
/*   POSITIVE x1 y1 z1 [x2 y2 z2 ...]                          */
/*   NEGATIVE x1 y1 z1 [x2 y2 z2 ...]                          */
/*  ENDPORT                                                    */
/* A single vertex defines a point terminal (all mesh panels   */
/* with a vertex at the given point); two vertices define a    */
/* line-segment terminal; 3 or more vertices define a polygon  */
/* terminal (all exterior mesh edges with both endpoints in    */
/* the polygon). POSITIVE/NEGATIVE may be repeated within a    */
/* clause, in which case the individual selections are         */
/* unioned, and the panels/edges selected may lie on any       */
/* surface of the geometry. A clause with no NEGATIVE keyword  */
/* describes a port whose negative terminal lies at spatial    */
/* infinity.                                                   */
/*                                                             */
/* (legacy syntax, still accepted)                             */
/*  PORT                                                       */
/*   POBJECT   ObjectLabel      (default: first object)        */
/*   PSURFACE  SurfaceLabel                                    */
/*   MOBJECT   ObjectLabel                                     */
/*   MSURFACE  SurfaceLabel                                    */
/*   PEDGES pe1 pe2 ... peN     (exterior-edge indices)        */
/*   MEDGES me1 me2 ... meN                                    */
/*   PPOLYGON A1 A2 A3 B1 B2 B3 ... (>=2 vertices, on the      */
/*                                   previously selected       */
/*                                   P-side surface)           */
/*   MPOLYGON A1 A2 A3 B1 B2 B3 ...                            */
/*   PLINE FROM x1 y1 z1 TO x2 y2 z2                           */
/*   MLINE FROM x1 y1 z1 TO x2 y2 z2                           */
/*   PREFPOINT x1 x2 x3 <optional>                             */
/*   MREFPOINT x1 x2 x3 <optional>                             */
/*  ENDPORT                                                    */
/***************************************************************/
std::vector<RWGPort> ParsePortFile(RWGGeometry *G, const char *PortFileName)
{
  /***************************************************************/
  /* try to open the file ****************************************/
  /***************************************************************/
  gsl::owner<FILE *> f=fopen(PortFileName,"r");
  if (f==nullptr)
   ErrExit("could not open file %s",PortFileName);

  /***************************************************************/
  /* characteristic geometric length scale, used to decide       */
  /* whether the reference point of a point-defined port         */
  /* terminal lies on the mesh                                   */
  /***************************************************************/
  double GMin[3]={HUGE_VAL,HUGE_VAL,HUGE_VAL};
  double GMax[3]={-HUGE_VAL,-HUGE_VAL,-HUGE_VAL};
  for(int ns=0; ns<G->NumSurfaces; ns++)
   for(int np=0; np<G->Surfaces[ns]->NumPanels; np++)
    for(int iv=0; iv<3; iv++)
     { double *V=G->Surfaces[ns]->Vertices
             + static_cast<ptrdiff_t>(3)*(G->Surfaces[ns]->Panels[np]->VI[iv]);
       for(int d=0; d<3; d++)
        { GMin[d]=fmin(GMin[d],V[d]);
          GMax[d]=fmax(GMax[d],V[d]);
        };
     };
  double GDiag=VecDistance(GMin,GMax);
  double PointSnapTol=1.0e-6*(GDiag>0.0 ? GDiag : 1.0);

  /***************************************************************/
  /* read through the file and parse lines one-at-a-time *********/
  /***************************************************************/
  std::vector<RWGPort> Ports;
  PortUnderConstruction PC;
  RWGSurface *PSurface=G->Surfaces[0], *MSurface=G->Surfaces[0];
  bool InPortSection=false;

  char buffer[1000];
  int LineNum=0;
  while( fgets(buffer, sizeof(buffer), f) )
   {
     LineNum++;
     if ( strlen(buffer)==sizeof(buffer)-1 && buffer[sizeof(buffer)-2]!='\n' )
      ErrExit("%s:%i: line too long",PortFileName,LineNum);

     sVec Tokens=Tokenize(buffer);
     size_t NumTokens=Tokens.size();
     if ( NumTokens==0 || Tokens[0][0]=='#' )
      continue;

     /*--------------------------------------------------------------*/
     /*- parse lines separately depending on whether or not we are  -*/
     /*- in a 'PORT...ENDPORT' section                              -*/
     /*--------------------------------------------------------------*/
     if ( !InPortSection )
      {
        if ( StrCaseCmp(Tokens[0],"PORT") )
         ErrExit("%s:%i: syntax error",PortFileName,LineNum);
        InPortSection=true;
        PC={};
        PSurface=MSurface=G->Surfaces[0];
      }
     else if ( !StrCaseCmp(Tokens[0],"ENDPORT") )
      {
        Ports.push_back(FinishPort(PC, PortFileName, LineNum));
        if ( Ports.back().M.IsEmpty() )
         Warn("Port %zu: negative terminal not specified; placed at spatial infinity",
              Ports.size());
        InPortSection=false;
      }
     else if ( !StrCaseCmp(Tokens[0],"PORT") )
      {
        ErrExit("%s:%i: syntax error (missing ENDPORT?)",PortFileName,LineNum);
      }
     else if (   !StrCaseCmp(Tokens[0],"POSITIVE") || !StrCaseCmp(Tokens[0],"NEGATIVE")
              || !StrCaseCmp(Tokens[0],"PPOLYGON") || !StrCaseCmp(Tokens[0],"MPOLYGON")
             )
      {
        /*--------------------------------------------------------------*/
        /*- POSITIVE/NEGATIVE/PPOLYGON/MPOLYGON specify a list of       */
        /*- polygon vertices; the exterior mesh edges (or, for a       */
        /*- single vertex, the mesh panels) selected by the polygon    */
        /*- are added to the positive/negative terminal.               */
        /*--------------------------------------------------------------*/
        bool IsPositive = !StrCaseCmp(Tokens[0],"POSITIVE") || !StrCaseCmp(Tokens[0],"PPOLYGON");
        bool NewStyle   = !StrCaseCmp(Tokens[0],"POSITIVE") || !StrCaseCmp(Tokens[0],"NEGATIVE");

        if ( NumTokens<4 || ((NumTokens-1)%3)!=0 )
         ErrExit("%s:%i: arguments to %s must be a list of 3N vertex coordinates",
                 PortFileName,LineNum,Tokens[0]);

        std::vector<double> VertexCoordinates(NumTokens-1);
        for(size_t nt=1; nt<NumTokens; nt++)
         if ( !ParseDouble(Tokens[nt], &(VertexCoordinates[nt-1])) )
          ErrExit("%s:%i: invalid vertex coordinate %s",PortFileName,LineNum,Tokens[nt]);
        int NumVertices=static_cast<int>((NumTokens-1)/3);

        if ( !NewStyle && NumVertices<2 )
         ErrExit("%s:%i: %s requires at least 2 vertices",PortFileName,LineNum,Tokens[0]);

        std::vector<RWGPortEdge> &Edges = IsPositive ? PC.PEdges : PC.MEdges;

        int NumAdded=0;
        if ( NumVertices==1 )
         {
           /*--------------------------------------------------------------*/
           /*- point-defined terminal: select all mesh panels with a      -*/
           /*- vertex at the given point                                  -*/
           /*--------------------------------------------------------------*/
           NumAdded=CollectPanelsAtPoint(G, &(VertexCoordinates[0]), PointSnapTol, Edges);
           if (NumAdded==0)
            ErrExit("%s:%i: no mesh vertex found at or near (%g,%g,%g)",
                    PortFileName,LineNum,VertexCoordinates[0],
                    VertexCoordinates[1],VertexCoordinates[2]);
         }
        else
         {
           /*--------------------------------------------------------------*/
           /*- exterior-edge terminal: select all exterior mesh edges     -*/
           /*- with both endpoints in the polygon. The new-style          */
           /*- keywords search all surfaces in the geometry; the          */
           /*- legacy keywords search the previously selected surface.    */
           /*--------------------------------------------------------------*/
           if ( NewStyle )
            for(int ns=0; ns<G->NumSurfaces; ns++)
             NumAdded+=CollectEdgesInPolygon(G->Surfaces[ns], &(VertexCoordinates[0]),
                                             NumVertices, Edges);
           else
            NumAdded=CollectEdgesInPolygon(IsPositive ? PSurface : MSurface,
                                           &(VertexCoordinates[0]), NumVertices, Edges);
           Log("Port %zu, %s terminal: %s matched %i exterior edges",
               Ports.size()+1, IsPositive ? "positive" : "negative", Tokens[0], NumAdded);
           if ( NumAdded==0 )
            Warn("%s:%i: %s specification matched no exterior mesh edges",
                 PortFileName,LineNum,Tokens[0]);
         };
      }
     else if ( !StrCaseCmp(Tokens[0],"PLINE") || !StrCaseCmp(Tokens[0],"MLINE") )
      {
        /*--------------------------------------------------------------*/
        /*- PLINE/MLINE FROM x1 y1 z1 TO x2 y2 z2 selects the exterior  */
        /*- mesh edges lying on the straight line segment (legacy      */
        /*- scuff-microstrip syntax, equivalent to a 2-vertex           */
        /*- PPOLYGON/MPOLYGON).                                        */
        /*--------------------------------------------------------------*/
        bool IsPositive = !StrCaseCmp(Tokens[0],"PLINE");

        if ( NumTokens!=8 || StrCaseCmp(Tokens[1],"FROM") || StrCaseCmp(Tokens[5],"TO") )
         ErrExit("%s:%i: syntax error (%s FROM x1 y1 z1 TO x2 y2 z2)",
                 PortFileName,LineNum,Tokens[0]);

        double V[6];
        for(int nt=0; nt<6; nt++)
         if ( !ParseDouble(Tokens[2+nt], V+nt) )
          ErrExit("%s:%i: invalid vertex coordinate %s",PortFileName,LineNum,Tokens[2+nt]);

        int NumAdded=CollectEdgesInPolygon(IsPositive ? PSurface : MSurface, V, 2,
                                           IsPositive ? PC.PEdges : PC.MEdges);
        Log("Port %zu, %s terminal: %s matched %i exterior edges",
            Ports.size()+1, IsPositive ? "positive" : "negative", Tokens[0], NumAdded);
        if ( NumAdded==0 )
         Warn("%s:%i: %s specification matched no exterior mesh edges",
              PortFileName,LineNum,Tokens[0]);
      }
     else if (   !StrCaseCmp(Tokens[0],"POBJECT") || !StrCaseCmp(Tokens[0],"PSURFACE")
              || !StrCaseCmp(Tokens[0],"MOBJECT") || !StrCaseCmp(Tokens[0],"MSURFACE")
             )
      {
        /*--------------------------------------------------------------*/
        /*- POBJECT/PSURFACE or MOBJECT/MSURFACE selects the            */
        /*- RWGSurface on which subsequent legacy P-/M-side keywords    */
        /*- operate                                                     */
        /*--------------------------------------------------------------*/
        if ( NumTokens!=2 )
         ErrExit("%s:%i: syntax error",PortFileName,LineNum);

        RWGSurface *WhichSurface=G->GetSurfaceByLabel(Tokens[1]);
        if ( !WhichSurface )
         ErrExit("%s:%i: could not find object/surface %s in geometry %s",
                 PortFileName,LineNum,Tokens[1],G->GeoFileName);

        if ( toupper(Tokens[0][0])=='P' )
         PSurface=WhichSurface;
        else
         MSurface=WhichSurface;
      }
     else if ( !StrCaseCmp(Tokens[0],"PEDGES") || !StrCaseCmp(Tokens[0],"MEDGES") )
      {
        /*--------------------------------------------------------------*/
        /*- PEDGES/MEDGES specifies a list of exterior edge indices     */
        /*- for the positive/negative terminal                         -*/
        /*--------------------------------------------------------------*/
        bool IsPositive = !StrCaseCmp(Tokens[0],"PEDGES");
        if ( NumTokens<2 )
         ErrExit("%s:%i: syntax error",PortFileName,LineNum);

        RWGSurface *S = IsPositive ? PSurface : MSurface;
        std::vector<RWGPortEdge> &Edges = IsPositive ? PC.PEdges : PC.MEdges;

        for(size_t nt=1; nt<NumTokens; nt++)
         {
           int EI=0;
           if ( !ParseInt(Tokens[nt], &EI) )
            ErrExit("%s:%i: syntax error %s",PortFileName,LineNum,Tokens[nt]);
           if ( EI<0 || EI>=S->NumExteriorEdges )
            ErrExit("object %s(%s): invalid exterior edge index %i",
                    S->Label,S->MeshFileName,EI);
           Edges.push_back(MakeEdgePortEntry(S,EI));
         };
      }
     else if ( !StrCaseCmp(Tokens[0],"PREFPOINT") || !StrCaseCmp(Tokens[0],"MREFPOINT") )
      {
        /*--------------------------------------------------------------*/
        /*- PREFPOINT/MREFPOINT specifies the cartesian coordinates of  */
        /*- the positive/negative terminal reference point             -*/
        /*--------------------------------------------------------------*/
        bool IsPositive = !StrCaseCmp(Tokens[0],"PREFPOINT");

        double *Target = IsPositive ? PC.PRefPoint : PC.MRefPoint;
        if (    NumTokens!=4
             || !ParseDouble(Tokens[1],Target+0)
             || !ParseDouble(Tokens[2],Target+1)
             || !ParseDouble(Tokens[3],Target+2)
           )
         ErrExit("%s:%i: syntax error",PortFileName,LineNum);

        if (IsPositive)
         PC.PRefPointSpecified=true;
        else
         PC.MRefPointSpecified=true;
      }
     else
      ErrExit("%s:%i: unknown keyword %s",PortFileName,LineNum,Tokens[0]);

   }; // while( fgets(buffer, 1000, f) )
  fclose(f);

  if ( InPortSection )
   ErrExit("%s: unterminated PORT clause (missing ENDPORT?)",PortFileName);
  if ( Ports.empty() )
   ErrExit("%s: no ports defined",PortFileName);

  return Ports;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void AddPortContributionsToRHS(RWGGeometry *G,
                               const std::vector<RWGPort> &Ports,
                               const std::vector<cdouble> &PortCurrents,
                               cdouble Omega, HVector *KN)
{
  cdouble IK=II*Omega;

  GetPPIArgStruct GPPIArgsBuffer, *GPPIArgs=&GPPIArgsBuffer;
  InitGetPPIArgs(GPPIArgs);
  GPPIArgs->k=Omega; // this assumes the exterior medium is vacuum

  /***************************************************************/
  /* fill in (actually augment) entries of the RHS vector one-by-*/
  /* one                                                         */
  /***************************************************************/
  int BFIndex=0;
  for(int ns=0; ns<G->NumSurfaces; ns++)
   {
     RWGSurface *DestSurface=G->Surfaces[ns];
     for(int ne=0; ne<DestSurface->NumEdges; ne++, BFIndex++)
      {
        RWGEdge *E=DestSurface->Edges[ne];

        int DestPPanelIndex  = E->iPPanel;
        int DestPPaneliQ     = E->PIndex;

        int DestMPanelIndex  = E->iMPanel;
        int DestMPaneliQ     = E->MIndex;

        double DestLength       = E->Length;

        /***************************************************************/
        /* get contribution of all ports to this element of the vector.*/
        /* note: at the conclusion of this loop, we have that          */
        /* EFieldIntegral is the inner product of basis function #ne   */
        /* on object O with the total E-field produced by all driven   */
        /* ports. the corresponding contribution to the RHS vector is  */
        /* then simply -EFieldIntegral.                                */
        /***************************************************************/
        cdouble EFieldIntegral=0.0;
        for(size_t nPort=0; nPort<Ports.size(); nPort++)
         {
           if (PortCurrents[nPort]==0.0) continue;

           const RWGPort *Port=&Ports[nPort];

           /***************************************************************/
           /* get contributions of panels on the positive side of the port*/
           /***************************************************************/
           if ( !Port->P.IsEmpty() )
            {
              cdouble Weight=PortCurrents[nPort]/(Port->P.Perimeter);
              for(const RWGPortEdge &SourceEdge : Port->P.Edges)
               {
                 GPPIArgs->Sa  = SourceEdge.Surface;
                 GPPIArgs->npa = SourceEdge.PanelIndex;
                 GPPIArgs->iQa = SourceEdge.PaneliQ;

                 GPPIArgs->Sb  = DestSurface;
                 GPPIArgs->npb = DestPPanelIndex;
                 GPPIArgs->iQb = DestPPaneliQ;
                 GetPanelPanelInteractions(GPPIArgs);
                 EFieldIntegral -= Weight*SourceEdge.Length*DestLength*IK*GPPIArgs->H[0];

                 GPPIArgs->npb = DestMPanelIndex;
                 GPPIArgs->iQb = DestMPaneliQ;
                 GetPanelPanelInteractions(GPPIArgs);
                 EFieldIntegral += Weight*SourceEdge.Length*DestLength*IK*GPPIArgs->H[0];
               };
            };

           /***************************************************************/
           /* get contributions of panels on the negative side of the port*/
           /***************************************************************/
           if ( !Port->M.IsEmpty() )
            {
              cdouble Weight=PortCurrents[nPort]/(Port->M.Perimeter);
              for(const RWGPortEdge &SourceEdge : Port->M.Edges)
               {
                 GPPIArgs->Sa  = SourceEdge.Surface;
                 GPPIArgs->npa = SourceEdge.PanelIndex;
                 GPPIArgs->iQa = SourceEdge.PaneliQ;

                 GPPIArgs->Sb  = DestSurface;
                 GPPIArgs->npb = DestPPanelIndex;
                 GPPIArgs->iQb = DestPPaneliQ;
                 GetPanelPanelInteractions(GPPIArgs);
                 EFieldIntegral += Weight*SourceEdge.Length*DestLength*IK*GPPIArgs->H[0];

                 GPPIArgs->npb = DestMPanelIndex;
                 GPPIArgs->iQb = DestMPaneliQ;
                 GetPanelPanelInteractions(GPPIArgs);
                 EFieldIntegral -= Weight*SourceEdge.Length*DestLength*IK*GPPIArgs->H[0];
               };
            };
         }; // for(size_t nPort=0; nPort<Ports.size(); nPort++)

        KN->AddEntry(BFIndex, -1.0*EFieldIntegral );

      }; // for(ne=0; ne<S->NumEdges; ne++)
   }; // for(ns=0=; ns<G->NumSurfaces; ns++)

}

/***************************************************************/
/* contribution of port currents to panel source densities     */
/***************************************************************/
void AddPortContributionsToPSD(RWGGeometry *G,
                               const std::vector<RWGPort> &Ports,
                               const std::vector<cdouble> &PortCurrents,
                               cdouble Omega, HMatrix *PSD)
{
  cdouble IW = II*Omega;

  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  if (PSD==nullptr || PSD->NR!=G->TotalPanels || PSD->NC!=13 || PSD->RealComplex!=LHM_COMPLEX)
   { if (PSD)
      Warn("invalid PSD matrix passed to AddPortContributionsToPSD (skipping)");
     return;
   };

  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  for(size_t nPort=0; nPort<Ports.size(); nPort++)
   {
     if (PortCurrents[nPort]==0.0) continue;
     const RWGPort *Port=&Ports[nPort];

     /*--------------------------------------------------------------*/
     /*- contributions of positive port edges -----------------------*/
     /*--------------------------------------------------------------*/
     if ( !Port->P.IsEmpty() )
      {
        cdouble Weight=PortCurrents[nPort]/(Port->P.Perimeter);
        for(const RWGPortEdge &Edge : Port->P.Edges)
         {
           RWGSurface *S=Edge.Surface;
           int PIOffset=G->PanelIndexOffset[S->Index];
           RWGPanel *Panel=S->Panels[Edge.PanelIndex];
           double *Q=S->Vertices + static_cast<ptrdiff_t>(3)*Edge.PaneliQ;

           // prefactor is *negative* for positive port edges
           cdouble PreFac = -1.0*Edge.Length * Weight / (2.0*Panel->Area);
           double XmQ[3];
           VecSub(Panel->Centroid, Q, XmQ);

           PSD->AddEntry( PIOffset + Edge.PanelIndex,  4, 2.0*PreFac/ IW);  // rho
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  5, PreFac*XmQ[0] );  // K_x
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  6, PreFac*XmQ[1] );  // K_y
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  7, PreFac*XmQ[2] );  // K_z
         };
      };

     /*--------------------------------------------------------------*/
     /*- contributions of negative port edges -----------------------*/
     /*--------------------------------------------------------------*/
     if ( !Port->M.IsEmpty() )
      {
        cdouble Weight=PortCurrents[nPort]/(Port->M.Perimeter);
        for(const RWGPortEdge &Edge : Port->M.Edges)
         {
           RWGSurface *S=Edge.Surface;
           int PIOffset=G->PanelIndexOffset[S->Index];
           RWGPanel *Panel=S->Panels[Edge.PanelIndex];
           double *Q=S->Vertices + static_cast<ptrdiff_t>(3)*Edge.PaneliQ;

           // prefactor is *positive* for negative port edges
           cdouble PreFac = +1.0*Edge.Length * Weight / (2.0*Panel->Area);
           double XmQ[3];
           VecSub(Panel->Centroid, Q, XmQ);

           PSD->AddEntry( PIOffset + Edge.PanelIndex,  4, 2.0*PreFac/ IW);  // rho
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  5, PreFac*XmQ[0] );  // K_x
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  6, PreFac*XmQ[1] );  // K_y
           PSD->AddEntry( PIOffset + Edge.PanelIndex,  7, PreFac*XmQ[2] );  // K_z
         };
      };

   }; // for(size_t nPort=0; nPort<Ports.size(); nPort++)
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void PlotPortsInGMSH(const std::vector<RWGPort> &Ports, const char *format, ...)
{
  /***************************************************************/
  /* open the file ***********************************************/
  /***************************************************************/
  va_list ap;
  char FileName[1000];
  va_start(ap,format);
  vsnprintfEC(FileName,997,format,ap);
  va_end(ap);

  gsl::owner<FILE *> f=fopen(FileName,"w");
  if (!f)
   { Warn("could not open file %s (skipping port plot)",FileName);
     return;
   };
  fprintf(f,"View.LineWidth = 5;\n");
  fprintf(f,"View.LineType  = 1;\n");
  fprintf(f,"View.CustomMax = %i;\n",+(static_cast<int>(Ports.size())+1));
  fprintf(f,"View.CustomMin = %i;\n",-(static_cast<int>(Ports.size())+1));
  fprintf(f,"View.RangeType = 2;\n");
  fprintf(f,"View.ShowScale = 0;\n");

  /***************************************************************/
  /* loop over all ports on all surfaces *************************/
  /***************************************************************/
  for(size_t nPort=0; nPort<Ports.size(); nPort++)
   for(int Polarity=0; Polarity<2; Polarity++)
    {
      /* Polarity==1 designates the positive terminal */
      const RWGPortTerminal &Terminal = Polarity ? Ports[nPort].P : Ports[nPort].M;
      if ( Terminal.IsEmpty() ) continue;

      int Value = (Polarity ? 1 : -1 ) * (static_cast<int>(nPort)+1);

      fprintf(f,"View \"Port %zu %s terminal\" {\n",nPort+1,
              Polarity ? "positive" : "negative");

      /*--------------------------------------------------------------*/
      /*- scalar point for the terminal reference point               -*/
      /*--------------------------------------------------------------*/
      fprintf(f,"SP(%e,%e,%e) {%i};\n", Terminal.RefPoint[0],
              Terminal.RefPoint[1],Terminal.RefPoint[2],Value);

      /*--------------------------------------------------------------*/
      /*- scalar lines for the terminal's port edges                  -*/
      /*--------------------------------------------------------------*/
      for(const RWGPortEdge &Edge : Terminal.Edges)
       {
         RWGSurface *S=Edge.Surface;
         RWGPanel *Panel=S->Panels[Edge.PanelIndex];
         double *V1 = S->Vertices + static_cast<ptrdiff_t>(3)*Panel->VI[(Edge.PaneliQ+1)%3];
         double *V2 = S->Vertices + static_cast<ptrdiff_t>(3)*Panel->VI[(Edge.PaneliQ+2)%3];
         fprintf(f,"SL(%e,%e,%e,%e,%e,%e) {%i,%i};\n",
                    V1[0],V1[1],V1[2],V2[0],V2[1],V2[2],Value,Value);
         fprintf(f,"\n\n");
       };

      fprintf(f,"};\n");

   };

  fclose(f);

}
