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
 * ProcessEPFile.cc -- scuff-rf code file for evaluating radiated fields 
 *                  -- at user-specified evaluation points 
 * 
 * homer reid       -- 9/2011
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <algorithm>
#include <cerrno>
#include <memory>
#include <string>

#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>
#include <libIncField.h>

#include "RWGPorts.h"

#define FREQ2OMEGA (2.0*M_PI/300.0)
#define II cdouble(0.0,1.0)

using namespace scuff;

/***************************************************************/
/***************************************************************/
/***************************************************************/
void GetPanelPotentials2(RWGSurface *O, int np, int iQ,
                         cdouble Omega, double *X, 
                         cdouble *A, cdouble *CurlA, cdouble *GradPhi);

/***************************************************************/
/***************************************************************/
/***************************************************************/
static void GetFieldOfDrivenPorts(const std::vector<RWGPort> &Ports,
                                  const std::vector<cdouble> &PortCurrents,
                                  cdouble Omega, double *X, cdouble *EH)
{
  cdouble A[3], CurlA[3], GradPhi[3];
  cdouble IZK=II*ZVAC*Omega, IZoK=II*ZVAC/Omega;

  std::fill(EH, EH+6, cdouble(0.0,0.0));
  for(size_t nPort=0; nPort<Ports.size(); nPort++)
   {
     if (PortCurrents[nPort]==0.0) continue;
     const RWGPort *Port=&Ports[nPort];

     /***************************************************************/
     /* contributions of panels on the positive side of the port    */
     /***************************************************************/
     if ( !Port->P.IsEmpty() )
      {
        cdouble Weight=PortCurrents[nPort]/(Port->P.Perimeter);
        for(const RWGPortEdge &Edge : Port->P.Edges)
         {
           GetPanelPotentials2(Edge.Surface, Edge.PanelIndex, Edge.PaneliQ,
                               Omega, X, A, CurlA, GradPhi );

           EH[0] -= Weight*(IZK*A[0] - IZoK*GradPhi[0]);
           EH[1] -= Weight*(IZK*A[1] - IZoK*GradPhi[1]);
           EH[2] -= Weight*(IZK*A[2] - IZoK*GradPhi[2]);
           EH[3] -= Weight*CurlA[0];
           EH[4] -= Weight*CurlA[1];
           EH[5] -= Weight*CurlA[2];
         }; // for(const RWGPortEdge &Edge : Port->P.Edges)
      };

     /***************************************************************/
     /* contributions of panels on the negative side of the port    */
     /***************************************************************/
     if ( !Port->M.IsEmpty() )
      {
        cdouble Weight=PortCurrents[nPort]/(Port->M.Perimeter);
        for(const RWGPortEdge &Edge : Port->M.Edges)
         {
           GetPanelPotentials2(Edge.Surface, Edge.PanelIndex, Edge.PaneliQ,
                               Omega, X, A, CurlA, GradPhi );

           EH[0] += Weight*(IZK*A[0] - IZoK*GradPhi[0]);
           EH[1] += Weight*(IZK*A[1] - IZoK*GradPhi[1]);
           EH[2] += Weight*(IZK*A[2] - IZoK*GradPhi[2]);
           EH[3] += Weight*CurlA[0];
           EH[4] += Weight*CurlA[1];
           EH[5] += Weight*CurlA[2];
         }; // for(const RWGPortEdge &Edge : Port->M.Edges)
      };

   }; // for(size_t nPort=0; nPort<Ports.size(); nPort++)

}
  
/***************************************************************/
/***************************************************************/
/***************************************************************/
void ProcessEPFile(RWGGeometry *G, HVector *KN, cdouble Omega,
                   const std::vector<RWGPort> &Ports,
                   const std::vector<cdouble> &PortCurrents,
                   const char *EPFile, const char *FileBase)
{
  /***************************************************************/
  /* read in the list of evaluation points  **********************/
  /***************************************************************/
  auto XMatrix=std::make_unique<HMatrix>(EPFile,LHM_TEXT,"--ncol 3");
  if (XMatrix->ErrMsg)
   ErrExit("%s: %s",EPFile,XMatrix->ErrMsg);

  /***************************************************************/
  /* create the output file **************************************/
  /***************************************************************/
  std::string FieldBase = std::string(FileBase) + ".fields";
  char FieldFileName[1000]{};
  std::unique_ptr<FILE, int (*)(FILE *)> FieldFile(
      CreateUniqueFile(FieldBase.c_str(), 1, FieldFileName), &fclose);
  if (!FieldFile)
   ErrExit("could not open file %s for writing (%s)",
           FieldFileName[0] != '\0' ? FieldFileName : FieldBase.c_str(),
           strerror(errno));

  /***************************************************************/
  /* call the usual scuff-EM routine to get the contribution of  */
  /* the main structure to the fields                            */
  /***************************************************************/
  auto FMatrix=G->GetFields(nullptr,KN,Omega,XMatrix.get());

  /***************************************************************/
  /* now go through the list of evaluation points and add the    */
  /* contributions of driven ports to the fields at each point   */
  /***************************************************************/
  double X[3]{};
  cdouble EH[6]{};
  for(int np=0; np<XMatrix->NR; np++)
   {
     X[0]=XMatrix->GetEntryD(np, 0);
     X[1]=XMatrix->GetEntryD(np, 1);
     X[2]=XMatrix->GetEntryD(np, 2);
     fprintf(FieldFile.get(),"%e %e %e ",X[0],X[1],X[2]);

     GetFieldOfDrivenPorts(Ports, PortCurrents, Omega, X, EH);

     for(int nc=0; nc<6; nc++)
      {
        EH[nc] += FMatrix->GetEntry(np, nc);
        fprintf(FieldFile.get(),"%.8e %.8e ",real(EH[nc]),imag(EH[nc]));
      };

     fprintf(FieldFile.get(),"\n");
     fflush(FieldFile.get());
   };

  FieldFile.reset();
  printf("Components of radiated fields written to file %s.\n",FieldFileName);

}

/***************************************************************/
/***************************************************************/
/***************************************************************/
using RFMeshData = struct RFMeshData
 { RWGGeometry *G=nullptr;
   HVector *KN=nullptr;
   cdouble Omega=0.0;
   const std::vector<RWGPort> *Ports=nullptr;
   const std::vector<cdouble> *PortCurrents=nullptr;
 };

std::unique_ptr<HMatrix> RFFluxMDF(void *UserData, HMatrix *XMatrix,
                                   const char ***pDataNames)
{
  static const char *DataNames[]=
   { "Ex", "Ey", "Ez", "|E|", "|H|", "Radial Poynting flux" };
  int NumData = static_cast<int>(std::size(DataNames));
  *pDataNames = DataNames;

  auto *Data        = static_cast<RFMeshData *>(UserData);
  RWGGeometry *G    = Data->G;
  HVector *KN       = Data->KN;
  cdouble Omega     = Data->Omega;
  const std::vector<RWGPort> &Ports     = *(Data->Ports);
  const std::vector<cdouble> &PortCurrents = *(Data->PortCurrents);

  /* the MakeMeshPlot() convention is XMatrix(3,NX): rows are the
     coordinate components, columns the evaluation points */
  int NX = XMatrix->NC;
  Log("Generating FVMesh data for %i points...",NX);

  /***************************************************************/
  /* call the usual scuff-EM routine to get the contribution of  */
  /* the main structure to the fields                            */
  /***************************************************************/
  auto XTMatrix = XMatrix->Copy();
  XTMatrix->Transpose();
  auto FMatrix=G->GetFields(nullptr,KN,Omega,XTMatrix.get());

  /***************************************************************/
  /* now go through the list of evaluation points and add the    */
  /* contributions of driven ports to the fields at each point,  */
  /* then fill in the appropriate colums of the DataMatrix.      */
  /***************************************************************/
  auto DataMatrix=std::make_unique<HMatrix>(NX, NumData, LHM_REAL);
  DataMatrix->Zero();
  for(int nx=0; nx<NX; nx++)
   {
     double X[3];
     XMatrix->GetEntriesD("0:2", nx, X);

     cdouble EH[6], *E=EH+0, *H=EH+3;
     GetFieldOfDrivenPorts(Ports, PortCurrents, Omega, X, EH);
     for(int nc=0; nc<6; nc++)
      EH[nc] += FMatrix->GetEntry(nx, nc);

     double ENorm = sqrt( norm(E[0]) + norm(E[1]) + norm(E[2]) );
     double HNorm = sqrt( norm(H[0]) + norm(H[1]) + norm(H[2]) );

     double PV[3];
     PV[0] = 0.5*real( conj(E[1])*H[2] - conj(E[2])*H[1] );
     PV[1] = 0.5*real( conj(E[2])*H[0] - conj(E[0])*H[2] );
     PV[2] = 0.5*real( conj(E[0])*H[1] - conj(E[1])*H[0] );
     double Pr = (X[0]*PV[0] + X[1]*PV[1] + X[2]*PV[2])/VecNorm(X);

     DataMatrix->SetEntry(nx, 0, EH[0]);
     DataMatrix->SetEntry(nx, 1, EH[1]);
     DataMatrix->SetEntry(nx, 2, EH[2]);
     DataMatrix->SetEntry(nx, 3, ENorm);
     DataMatrix->SetEntry(nx, 4, HNorm);
     DataMatrix->SetEntry(nx, 5, Pr );
   };

  return DataMatrix;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
const char *PPOptions=
 //"General.ScaleX   = 3;\n"
 //"General.ScaleY   = 3;\n"
 //"General.ScaleZ   = 3;\n"
 //"General.Axes     = 0;\n"
 "View.Light   = 0;\n"
 "View.Visible = 0;\n";

void ProcessFVMesh(RWGGeometry *G, HVector *KN, cdouble Omega,
                   const std::vector<RWGPort> &Ports,
                   const std::vector<cdouble> &PortCurrents,
                   const char *FVMesh, const char *FileBase)
{
  RFMeshData MyData;
  MyData.G            = G;
  MyData.KN           = KN;
  MyData.Omega        = Omega;
  MyData.Ports        = &Ports;
  MyData.PortCurrents = &PortCurrents;

  /* MakeMeshPlot's signature is (MDFunc, UserData, MeshFile, TransFile,
     OutFileBase, PPOptions); there is no transformation file here, and
     MakeMeshPlot itself appends ".<MeshFileBase>" to OutFileBase. */
  MakeMeshPlot(RFFluxMDF, &MyData, FVMesh, /*TransFile=*/nullptr,
               FileBase, PPOptions);
}
