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
 * OutputModules.cc -- calculations of various types of output quantities
 *                  -- for the scuff-EM scuffSolver module
 * 
 * homer reid       -- 9/2011 - 4/2018
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <filesystem>
#include <string>

#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>
#include <libIncField.h>

#include "scuffSolver.h"

#define II cdouble(0.0,1.0)

using namespace scuff;

namespace scuff {

/***************************************************************/
/***************************************************************/
/***************************************************************/
bool scuffSolver::ReadyToPostprocess() const
{
  if (M==nullptr || G->StoredOmega!=OmegaSIE)
   { Warn("AssembleSystemMatrix() must be called before postprocessing");
     return false;
   }
  if (KN==nullptr)
   { Warn("Solve() must be called before postprocessing");
     return false;
   }
  return true;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void scuffSolver::PlotSurfaceCurrents(const char *FileBase)
{
  if (!ReadyToPostprocess()) return;
  std::string DefaultBase;
  if (!FileBase)
   { DefaultBase=SolverName;
     FileBase=DefaultBase.c_str();
   }
  G->PlotSurfaceCurrents(KN.get(), OmegaSIE, FileBase);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
zVec scuffSolver::GetFields(dVec X, const char *WhichFields)
{
  zVec Fields;

  bool RetainIncident=true, RetainScattered=true;
  if (WhichFields && !strcasecmp(WhichFields, "incident") )
   RetainScattered=false;
  if (WhichFields && !strcasecmp(WhichFields, "scattered") )
   RetainIncident=false;

  if (RetainScattered && !ReadyToPostprocess()) return Fields;

  if (X.size() % 3)
    { Warn("length of first argument to GetFields must be a multiple of 3");
      return Fields;
    }
  int NX = X.size() / 3;
  HMatrix XMatrix(NX, 3);
  for(int nx=0; nx<NX; nx++)
   XMatrix.SetEntriesD(nx, ":", &(X[3*nx]));

  auto FMatrix=G->GetFields(RetainIncident  ? CachedIF.get() : nullptr,
                            RetainScattered ? KN.get() : nullptr, OmegaSIE, &XMatrix);

  for(int nfc=0; nfc<6*NX; nfc++)
   Fields.push_back(FMatrix->ZM[nfc]);
  return Fields;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
static bool ParsePFTString(PFTOptions *Options, const char *Method)
{
  InitPFTOptions(Options);
  if (Method) 
   { if ( !strcasecmp(Method,"EMT") )
      Options->PFTMethod=SCUFF_PFT_EMT; // note this is the default
     else if ( !strncasecmp(Method,"DSI",3) )
      { Options->PFTMethod=SCUFF_PFT_DSI;
        sscanf(Method,"DSI %le %i",&(Options->DSIRadius),&(Options->DSIPoints));
      }
     else
      { Warn("invalid PFT method %s (skipping)",Method);
        return false;
      }
   }
  return true;
}

dVec scuffSolver::GetPFT(const char *SurfaceLabel, const char *Method)
{
  dVec PFT(NUMPFT,0.0);
  if (!ReadyToPostprocess()) return PFT;

  int ns;
  if (!G->GetSurfaceByLabel(SurfaceLabel, &ns))
   { Warn("could not find surface with label %s",SurfaceLabel);
     return PFT;
   }

  PFTOptions Options;
  if (!ParsePFTString(&Options, Method)) return PFT;
  Options.IF = CachedIF.get();

  printf("Computing PFT for surface %s(%i) via ",SurfaceLabel,ns);
  if (Options.PFTMethod==SCUFF_PFT_EMT)
   printf("EMT method\n");
  else
   printf("DSI method (R=%e, NumPts=%i)\n",Options.DSIRadius,Options.DSIPoints);

  G->GetPFT(ns, KN.get(), OmegaSIE, &(PFT[0]), &Options);
  return PFT;
}

std::unique_ptr<HMatrix> scuffSolver::GetPFTMatrix(const char *Method)
{
  if (!ReadyToPostprocess()) return nullptr;
  PFTOptions Options;
  if (!ParsePFTString(&Options, Method)) return nullptr;
  Options.IF = CachedIF.get();
  return G->GetPFTMatrix(KN.get(), OmegaSIE, &Options);
}
  
/***************************************************************/
/***************************************************************/
/***************************************************************/
void scuffSolver::ProcessEPFile(const char *EPFile, const char *OutFileName)
{
  /***************************************************************/
  /* read in the list of evaluation points                       */
  /***************************************************************/
  auto XMatrix=std::make_unique<HMatrix>(EPFile);
  if (XMatrix->NC!=3)
   { Warn("ProcessEPFile: file %s should have exactly 3 coordinates per line (skipping)",EPFile);
     return;
   }
  XMatrix->Transpose();

  /***************************************************************/
  /* Get matrix of field components at evaluation points         */
  /***************************************************************/
  auto PFMatrix = GetRFFields(XMatrix.get());

  /***************************************************************/
  /* write field components to output file ***********************/
  /***************************************************************/
  char FileNameBuffer[100];
  if (!OutFileName)
   { snprintf(FileNameBuffer,sizeof(FileNameBuffer),"%s.%s.fields",SolverName.c_str(),
              std::filesystem::path(EPFile).stem().c_str());
     OutFileName = FileNameBuffer;
   }
  FILE *f=fopen(OutFileName,"w");
  if (!f) 
   { Warn("ProcessEPFile: could not open file %s (skipping)",OutFileName); 
     return;
   }

  char TimeString[200];
  time_t MyTime=time(nullptr);
  struct tm *MyTm=localtime(&MyTime);
  strftime(TimeString,30,"%D::%T",MyTm);
  fprintf(f,"# scuffSolver::ProcessEPFile ran on %s (%s)\n",getenv("HOST"),TimeString);
  fprintf(f,"# columns:\n");
  fprintf(f,"#   1-3: x, y, z\n");
  fprintf(f,"#   4,5: re, im Ex \n");
  fprintf(f,"#   6,7: re, im Ey \n");
  fprintf(f,"#   8,9: re, im Ez \n");
  fprintf(f,"# 10,11: re, im iwAx\n");
  fprintf(f,"# 12,13: re, im iwAy\n");
  fprintf(f,"# 14,15: re, im iwAz\n");
  fprintf(f,"# 16,17: re, im Phi\n");
  fprintf(f,"# 18,19: re, im -dxPhi \n");
  fprintf(f,"# 20,21: re, im -dyPhi \n");
  fprintf(f,"# 22,23: re, im -dzPhi \n");
  cdouble Omega=G->StoredOmega;
  for(int nx=0; nx<XMatrix->NC; nx++)
   { 
     double *X   = (double *)XMatrix->GetColumnPointer(nx);
     cdouble *PF = (cdouble *)PFMatrix->GetColumnPointer(nx);
     cdouble E[3], iwA[3], mdPhi[3], Phi=PF[_PF_PHI];
     for(int i=0; i<3; i++)
      { iwA[i]   = II*Omega*PF[_PF_AX    + i];
        mdPhi[i] =     -1.0*PF[_PF_DXPHI + i];
        E[i]     = iwA[i] + mdPhi[i];
      }
     fprintVec(f,X);
     fprintVec(f,E);
     fprintVec(f,iwA);
     fprintVec(f,&Phi,1);
     fprintVecCR(f,mdPhi);
   }
  fclose(f);

}

/***************************************************************/
/***************************************************************/
/***************************************************************/
static const char *DataNames[]=
   { "#RS_re Phi",       "#IS_im Phi",   "#MS_|Phi|",
     "#RV_re E",nullptr,nullptr,     "#IV_im E",nullptr,nullptr, "#MS_|E|",
     "#RS_re Sigma",     "#IS_im Sigma",
     "#RV_re K",nullptr,nullptr,     "#IV_im K",nullptr,nullptr,
     "#RS_re K dot iwA", "#IS_im K dot iwA",
     "#RS_re SigmaPhi",  "#IS_im SigmaPhi",
     "#RS_re Kdot E",    "#RS_im Kdot E"
   };
#define NUMDATA_WITHPSDS    (sizeof(DataNames)/sizeof(DataNames[0]))
#define NUMDATA_WITHOUTPSDS 10
  
std::unique_ptr<HMatrix> RFFieldsMDF(void *UserData, HMatrix *XMatrix, const char ***pDataNames)
{
  scuffSolver *Solver      = (scuffSolver *)UserData;

  RWGGeometry *G        = Solver->G.get();
  cdouble Omega         = G->StoredOmega;

  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  double zMax=XMatrix->GetEntryD(2,0), zMin=zMax;
  int NX = XMatrix->NC;
  for(int nx=1; nx<NX; nx++)
   { zMax = fmax(zMax, XMatrix->GetEntryD(2,nx) );
     zMin = fmin(zMin, XMatrix->GetEntryD(2,nx) );
   }
  double zSubstrate = 0.0;
  if (G->Substrate && (G->Substrate->NumInterfaces==1))
   zSubstrate = G->Substrate->zInterface[0];
  bool GetPSDs = ( EqualFloat(zMax, zMin) && EqualFloat(zMax, zSubstrate) );
  int NumData = GetPSDs ? NUMDATA_WITHPSDS : NUMDATA_WITHOUTPSDS;
  *pDataNames = DataNames;

  Log("Computing FVMesh data: %i quantities at %i points",NumData,NX);
  auto PFMatrix = Solver->GetRFFields(XMatrix);

  /***************************************************************/
  /* Q[0,1,2][nd] = {total, BF contribution, Port contribution}  */
  /*                to data quantity #nd                         */
  /***************************************************************/
  cdouble iw=II*Omega;
  auto DataMatrix=std::make_unique<HMatrix>(NX, NumData, LHM_COMPLEX);
  for(int nx=0; nx<NX; nx++)
   { 
     cdouble iwA[3], Phi, mdPhi[3];
     iwA[0]   = iw*PFMatrix->GetEntry(_PF_AX,nx);
     iwA[1]   = iw*PFMatrix->GetEntry(_PF_AY,nx);
     iwA[2]   = iw*PFMatrix->GetEntry(_PF_AZ,nx);
     Phi      =    PFMatrix->GetEntry(_PF_PHI,nx);
     mdPhi[0] = -1.0*PFMatrix->GetEntry(_PF_DXPHI,nx);
     mdPhi[1] = -1.0*PFMatrix->GetEntry(_PF_DYPHI,nx);
     mdPhi[2] = -1.0*PFMatrix->GetEntry(_PF_DZPHI,nx);

     cdouble E[3];
     VecAdd(iwA, mdPhi, E);
     double EMagnitude = sqrt( norm(E[0]) + norm(E[1]) + norm(E[2]) );

     int nc=0;
     DataMatrix->SetEntry(nx,nc++,Phi);
     DataMatrix->SetEntry(nx,nc++,Phi);
     DataMatrix->SetEntry(nx,nc++,Phi);
     DataMatrix->SetEntry(nx,nc++,E[0]);
     DataMatrix->SetEntry(nx,nc++,E[1]);
     DataMatrix->SetEntry(nx,nc++,E[2]);
     DataMatrix->SetEntry(nx,nc++,E[0]);
     DataMatrix->SetEntry(nx,nc++,E[1]);
     DataMatrix->SetEntry(nx,nc++,E[2]);
     DataMatrix->SetEntry(nx,nc++,EMagnitude);

     if (GetPSDs)
      { 
        double *X = (double *)XMatrix->GetColumnPointer(nx);
        cdouble iwSigmaK[4];
        Solver->EvalSourceDistribution(X, iwSigmaK);

        cdouble K[3], Sigma, KdotiwA, SigmaPhi, KdotE;
        Sigma    = iwSigmaK[0] / iw;
        K[0]     = iwSigmaK[1];
        K[1]     = iwSigmaK[2];
        K[2]     = iwSigmaK[3];
        KdotiwA  = K[0]*iwA[0] + K[1]*iwA[1] + K[2]*iwA[2];
        SigmaPhi = Sigma*Phi;
        KdotE    = K[0]*E[0]   + K[1]*E[1]   + K[2]*E[2];

        DataMatrix->SetEntry(nx,nc++,Sigma);
        DataMatrix->SetEntry(nx,nc++,Sigma);
        DataMatrix->SetEntry(nx,nc++,K[0]);
        DataMatrix->SetEntry(nx,nc++,K[1]);
        DataMatrix->SetEntry(nx,nc++,K[2]);
        DataMatrix->SetEntry(nx,nc++,K[0]);
        DataMatrix->SetEntry(nx,nc++,K[1]);
        DataMatrix->SetEntry(nx,nc++,K[2]);
        DataMatrix->SetEntry(nx,nc++,KdotiwA);
        DataMatrix->SetEntry(nx,nc++,KdotiwA);
        DataMatrix->SetEntry(nx,nc++,SigmaPhi);
        DataMatrix->SetEntry(nx,nc++,SigmaPhi);
        DataMatrix->SetEntry(nx,nc++,KdotE);
        DataMatrix->SetEntry(nx,nc++,KdotE);
      }
   }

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

std::unique_ptr<HMatrix> scuffSolver::ProcessFVMesh(const char *FVMesh, const char *TransFile, const char *OutFileBase)
{
  char FileBaseBuffer[100];
  if (!OutFileBase)
   { snprintf(FileBaseBuffer,sizeof(FileBaseBuffer),"%s.%s",SolverName.c_str(),
              std::filesystem::path(FVMesh).stem().c_str());
     OutFileBase = FileBaseBuffer;
    }
  auto Integrals = MakeMeshPlot(RFFieldsMDF, reinterpret_cast<void *>(this), FVMesh, TransFile, OutFileBase, PPOptions);

/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/
#if 0
  char *s = getenv("SCUFF_WRITE_MESH_INTEGRALS");
  if (s && s[0]=='1')
   { 
     bool WithPSDs = (Integrals->NR == NUMDATA_WITHPSDS);
     const char **DataNames = WithPSDs ? DataNamesWithPSDs : DataNamesWithoutPSDs;
     FILE *f=vfopen("/tmp/%s.%s.MeshIntegrals","a",FileBase,FVMesh);
     for(int nt=0; nt<Integrals->NC; nt++)
      { fprintf(f,"\n Data quantities at f=%g, transform %i:\n",real(OMEGA2FREQ*Omega),nt);
        for(int nd=0; nd<Integrals->NR; nd++)
         fprintf(f,"%+8e # %s\n",Integrals->GetEntryD(nd,nt),DataNames[nd]);
      }
     fclose(f);
   }
#endif
/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/
  return Integrals;
}

std::unique_ptr<HVector> scuffSolver::PlotRFFields(dVec X0, dVec L1, dVec L2, iVec NVec, const char *OutFileBase)
{ return MakeMeshPlot(RFFieldsMDF, (void *)this, X0, L1, L2, NVec, OutFileBase, PPOptions); }

std::unique_ptr<HMatrix> scuffSolver::PlotRFFields()
{
  std::unique_ptr<HMatrix> Integrals;
  for(int ns=0; ns<G->NumSurfaces; ns++)
   Integrals=ProcessFVMesh(G->Surfaces[ns]->MeshFileName,nullptr,G->Surfaces[ns]->Label);
  return Integrals;
}

/***************************************************************/
/* on entry: column #np of KMatrix =                           */
/*  vector of basis-function weights obtained by solving       */
/*  BEM system for unit-strength current input into port #np   */
/*                                                             */
/* Z_{pq} -= I_q * DeltaV_{p}                                  */
/*                                                             */
/* where I_q == 1                                              */
/*       DeltaV_p = V_p^+ -V_p^-                               */
/*       V_p^\pm = average value of Phi at \pm terminal of     */
/*                 port p due to unit current input to port q  */
/***************************************************************/
void scuffSolver::AddMinusIdVTermsToZMatrix(HMatrix *KMatrix, HMatrix *ZMatrix)
{
  int NBF           = G->TotalBFs;
  int NumPortEdges  = PortList->PortEdges.size();
  auto XMatrix      = std::make_unique<HMatrix>(3, NumPortEdges, LHM_REAL);
  for(int npe=0; npe<NumPortEdges; npe++)
   {
     RWGPortEdge *PE = PortList->PortEdges[npe].get();
     RWGSurface *S   = G->Surfaces[PE->ns];
     RWGEdge *E      = S->GetEdgeByIndex(PE->ne);
     XMatrix->SetEntriesD(":",npe,E->Centroid);
   }
  auto PFMatrix     = std::make_unique<HMatrix>(NPFC, NumPortEdges, LHM_COMPLEX);

  for(int SourcePort=0; SourcePort<NumPorts; SourcePort++)
   {
     // get fields at centroids of all port edges due to unit-strength current into SourcePort
     HVector KNSource(NBF, LHM_COMPLEX, KMatrix->GetColumnPointer(SourcePort));
     if (!KN) KN=G->AllocateRHSVector();
     KN->Copy(&KNSource);
     CachedPortCurrents.assign(NumPorts, 0.0);
     CachedPortCurrents[SourcePort]=1.0;
     GetRFFields(XMatrix.get(), PFMatrix.get());

     // sum contributions to mean voltage gaps across all destination ports
     for(int npe=0; npe<NumPortEdges; npe++)
      { RWGPortEdge *DestPE = PortList->PortEdges[npe].get();
        int DestPort        = DestPE->nPort;
        int DestPol         = DestPE->Pol;
        double DestSign     = (DestPol==_PLUS ? 1.0 : -1.0);
	double NDest        = (double)(PortList->Ports[DestPort]->PortEdges[DestPol].size());
        cdouble PhiDest     = PFMatrix->GetEntry(_PF_PHI, npe);
        ZMatrix->AddEntry(DestPort, SourcePort, -1.0*DestSign*PhiDest/NDest);
      }
    }

}

/***************************************************************/
/* compute the NPxNP impedance matrix (NP=number of ports),    */
/* using the delta-gap port-voltage model:                     */
/*                                                             */
/*  Z_{pq} = -[V_p^+ - V_p^-] for unit current into port q     */
/*          (mean scalar potential at the destination port's   */
/*           terminal edges, due to the full surface-current   */
/*           distribution plus the driven port current)        */
/*                                                             */
/* Historically this routine also added the "reaction-form"    */
/* terms -ZVAC R^T W R + ZVAC PPI from the scuff-rf memo's     */
/* complex-power derivation on top of the delta-gap terms,     */
/* although the two evaluations describe the same physics and  */
/* are not additive.  The mixed sum violated passivity         */
/* (Re(Z_11) < 0 for passive single-port structures such as    */
/* the MicrostripDevices edge-fed patch antenna) and disagreed */
/* with the delta-gap port-voltage evaluation used by the      */
/* scuff-rf application for free-space calculations; only the  */
/* delta-gap terms are retained now.  (The delta-gap model     */
/* neglects the line integral of iwA between terminal reference */
/* points, which is the standard small-gap approximation and   */
/* is exact when the negative terminal is a substrate ground   */
/* plane.)                                                     */
/***************************************************************/
HMatrix *scuffSolver::GetZMatrix(HMatrix *ZMatrix, bool AllTerms)
{
  if (AllTerms)
   Log("NOTE: GetZMatrix() AllTerms option is deprecated; "
       "only delta-gap terms are computed.");

  AssemblePortBFInteractionMatrix(G->StoredOmega);

  // solve M * W = R once; column #np of W is the vector of
  // basis-function weights for unit-strength current into port #np
  HMatrix *RMatrix=PBFIMatrix.get();
  auto WRMatrix = std::make_unique<HMatrix>(*RMatrix);
  M->LUSolve(WRMatrix.get());

  ZMatrix=CheckHMatrix(ZMatrix, NumPorts, NumPorts, LHM_COMPLEX, "GetZMatrix");
  ZMatrix->Zero();
  AddMinusIdVTermsToZMatrix(WRMatrix.get(), ZMatrix);

  return ZMatrix;

}

HMatrix *scuffSolver::GetFullZMatrix()
{ return GetZMatrix(nullptr,true); }

/***************************************************************/
/* routines for transforming impedance parameters into         */
/* scattering parameters                                       */
/*                                                             */
/* formulas: S = (Z-z0*I)*(Z+z0*I)^{-1}                        */
/*           Z = z0* (I-S)^{-1} * (I+S)                        */
/*                                                             */
/* where z0 = characteristic impedance, I=identity matrix      */
/*                                                             */

} // namespace scuff
