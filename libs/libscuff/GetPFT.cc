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
 * GetPFT.cc   -- master (switchboard) routines for SCUFF algorithms
 *             -- for computing power, force, and torque
 *
 * homer reid  -- 1/2015
 */

#include "libscuff.h"
#include "PFTOptions.h"

namespace scuff { 

/***************************************************************/
/* function prototypes for the various PFT algorithms.         */
/*                                                             */
/* Note: In an effort to improve modularity and readability,   */
/*       the specific PFT algorithms are implemented as        */
/*       standalone (non-class-method) functions.              */
/*       Only the master GetPFT() routine is a class method in */
/*       RWGGeometry; it is just a switchboard routine that    */
/*       hands off to the various non-class-method functions   */
/*       to do the computation.                                */
/***************************************************************/

// PFT by overlap method
void GetOPFT(RWGGeometry *G, int SurfaceIndex, cdouble Omega,
             HVector *KNVector, HVector *RHS, HMatrix *DRMatrix,
             double PFT[NUMPFT], double **ByEdge=nullptr,
             double *kBloch=nullptr);

// PFT by cartesian multipole-moment method
HMatrix *GetMomentPFTMatrix(RWGGeometry *G, cdouble Omega,
                            IncField *IF,
                            HVector *KNVector, HMatrix *DRMatrix=nullptr,
                            HMatrix *PFTMatrix=nullptr, bool Itemize=false);

// PFT by displaced-surface-integral method
void GetDSIPFT(RWGGeometry *G, cdouble Omega, double *kBloch,
               HVector *KN, IncField *IF, double PFT[NUMPFT],
               const char *BSMesh, double R, int NumPoints,
               bool FarField, const char *PlotFileName,
               GTransformation *GT1, GTransformation *GT2);

HMatrix *GetEMTPFTMatrix(RWGGeometry *G, cdouble Omega, IncField *IF,
                         HVector *KNVector, HMatrix *DRMatrix=nullptr,
                         HMatrix *PFTMatrix=nullptr, bool Interior=false,
                         int EMTPFTIMethod=SCUFF_EMTPFTI_DEFAULT,
                         bool Itemize=false,
                         double *PFTByEdge=nullptr);

// matrix-trace version of DSIPFT for non-equilibrium calculations
void GetDSIPFTTrace(RWGGeometry *G, cdouble Omega, HMatrix *DRMatrix, double *kBloch,
                    double PFT[NUMPFT],
                    const char *DSIMesh=nullptr, double DSIRadius=0.0, int DSIPoints=302,
                    bool FarField=false, const char *PlotFileName=nullptr,
                    GTransformation *GT1=nullptr, GTransformation *GT2=nullptr,
                    HMatrix *RFMatrix=nullptr, bool RFMatrixDirty=true);

/***************************************************************/
/***************************************************************/
/***************************************************************/
double AutodetectDSIRadius(RWGSurface *S, GTransformation *GT1, GTransformation *GT2)
{
  double X0[3]={0.0, 0.0, 0.0};
  if (GT1) GT1->Apply(X0);
  if (GT2) GT2->Apply(X0);
  double Radius=0.0;
  for(int np=0; np<S->NumPanels; np++)
    { double *XP=S->Panels[np]->Centroid;
      Radius = fmax(Radius, VecDistance(X0, XP));
    };
  return 1.5*Radius;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void GetKNBilinears(HVector *KNVector, HMatrix *DRMatrix,
                    bool IsPECA, int KNIndexA,
                    bool IsPECB, int KNIndexB,
                    cdouble Bilinears[4])
{
  cdouble KK, KN, NK, NN;
  if (KNVector && (IsPECA || IsPECB) )
   { 
     cdouble kAlpha =  KNVector->GetEntry(KNIndexA);
     cdouble kBeta  =  KNVector->GetEntry(KNIndexB);
     KK = conj(kAlpha) * kBeta;
     KN = NK = NN = 0.0;
   }
  else if (KNVector)
   { 
     cdouble kAlpha =       KNVector->GetEntry(KNIndexA+0);
     cdouble nAlpha = -ZVAC*KNVector->GetEntry(KNIndexA+1);
     cdouble kBeta  =       KNVector->GetEntry(KNIndexB+0);
     cdouble nBeta  = -ZVAC*KNVector->GetEntry(KNIndexB+1);

     KK = conj(kAlpha) * kBeta;
     KN = conj(kAlpha) * nBeta;
     NK = conj(nAlpha) * kBeta;
     NN = conj(nAlpha) * nBeta;
   }
  else
   { // the dressed-Rytov (fluctuation-correlation) matrix: each edge has
     // a K slot at KNIndex, plus an N slot at KNIndex+1 only on non-PEC
     // surfaces; PEC/SURFACE_IMPEDANCE sheets carry no magnetic current,
     // so bilinears involving their (nonexistent) N slots must vanish
     // (mirroring the corresponding KNVector branches above).
     KK = DRMatrix->GetEntry(KNIndexB+0, KNIndexA+0);
     KN = IsPECB ? 0.0 : DRMatrix->GetEntry(KNIndexB+1, KNIndexA+0);
     NK = IsPECA ? 0.0 : DRMatrix->GetEntry(KNIndexB+0, KNIndexA+1);
     NN = (IsPECA || IsPECB) ? 0.0 : DRMatrix->GetEntry(KNIndexB+1, KNIndexA+1);
   }

  Bilinears[0]=KK;
  Bilinears[1]=KN;
  Bilinears[2]=NK;
  Bilinears[3]=NN;
}

void GetKNBilinears(RWGGeometry *G, int neA, int neB,
                    HVector *KNVector, HMatrix *DRMatrix,
                    cdouble Bilinears[4])
{
  int nbfA, nbfB;
  RWGSurface *SA=G->ResolveEdge(neA, nullptr, nullptr, &nbfA);
  RWGSurface *SB=G->ResolveEdge(neB, nullptr, nullptr, &nbfB);

  GetKNBilinears(KNVector, DRMatrix, 
                 SA->IsPEC, nbfA, SB->IsPEC, nbfB,
                 Bilinears);
}

/***************************************************************/
/* Get the power, force, and torque on surface #SurfaceIndex.  */
/***************************************************************/
void RWGGeometry::GetPFT(int SurfaceIndex, HVector *KN,
                         cdouble Omega, double PFT[NUMPFT],
                         PFTOptions *Options)
{
  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  PFTOptions DefaultOptions;
  if (Options==nullptr)
   { Options=&DefaultOptions;
     InitPFTOptions(Options);
   };
  int PFTMethod      = Options->PFTMethod;
  char *FluxFileName = Options->FluxFileName;
  RWGSurface *S      = Surfaces[SurfaceIndex];
  IncField *IF       = Options->IF;
  HMatrix *DRMatrix  = Options->DRMatrix;

  /***************************************************************/
  /* allocate arrays for the edge-by-edge contributions if the   */
  /* user requested flux plots                                   */
  /***************************************************************/
  double **ByEdge=nullptr;
  if (FluxFileName && PFTMethod!=SCUFF_PFT_DSI )
   { 
     int NE = S->NumEdges;
     ByEdge=(double **)mallocEC(NUMPFT*sizeof(double *));
     ByEdge[0]=(double *)mallocEC(NUMPFT*NE*sizeof(double));
     for(int nq=1; nq<NUMPFT; nq++)
      ByEdge[nq] = ByEdge[nq-1] + NE;
   };

  /***************************************************************/
  /* hand off to the individual PFT algorithms to do the         */
  /* computation                                                 */
  /***************************************************************/
  if ( PFTMethod==SCUFF_PFT_OVERLAP )
   { 
     HVector *RHSVector = Options->RHSVector;
     GetOPFT(this, SurfaceIndex, Omega, KN,
             RHSVector, DRMatrix, PFT, ByEdge, Options->kBloch);
   }
  else if ( PFTMethod==SCUFF_PFT_DSI )
   { 
     const char *DSIMesh        = Options->DSIMesh;
     double DSIRadius     = Options->DSIRadius;
     int DSIPoints        = Options->DSIPoints;
     bool DSIFarField     = Options->DSIFarField;
     double *kBloch       = Options->kBloch;
     GTransformation *GT1 = S->OTGT.get();
     GTransformation *GT2 = S->GT.get();

     if (DSIRadius==0)
      DSIRadius=AutodetectDSIRadius(S, GT1, GT2);

     if (DRMatrix==nullptr)
      GetDSIPFT(this, Omega, kBloch, KN, IF, PFT,
                DSIMesh, DSIRadius, DSIPoints,
                DSIFarField, FluxFileName, GT1, GT2);
     else
      GetDSIPFTTrace(this, Omega, DRMatrix, kBloch, PFT,
                     DSIMesh, DSIRadius, DSIPoints,
                     DSIFarField, FluxFileName, GT1, GT2);
   }
  else if (PFTMethod==SCUFF_PFT_MOMENTS)
   {
     auto PFTMatrix = std::make_unique<HMatrix>(NumSurfaces, NUMPFT);
     GetMomentPFTMatrix(this, Omega, IF, KN, DRMatrix, PFTMatrix.get());
     PFTMatrix->GetEntriesD(SurfaceIndex, ":", PFT);
   }
  else if (PFTMethod==SCUFF_PFT_EMT)
   {
     bool Interior      = Options->Interior;
     int  Method        = Options->EMTPFTIMethod;
     auto PFTMatrix = std::make_unique<HMatrix>(NumSurfaces, NUMPFT);
     std::vector<double> EdgePFT;
     double *EdgePFTData = nullptr;
     if (ByEdge)
      { EdgePFT.resize(static_cast<size_t>(TotalEdges)*NUMPFT);
        EdgePFTData = EdgePFT.data();
      };
     GetEMTPFTMatrix(this, Omega, IF, KN, DRMatrix, PFTMatrix.get(),
                     Interior, Method, false, EdgePFTData);
     PFTMatrix->GetEntriesD(SurfaceIndex, ":", PFT);
     if (ByEdge)
      for(int neTot=0; neTot<TotalEdges; neTot++)
       { int ns=0, ne=0, KNIndex=0;
         ResolveEdge(neTot, &ns, &ne, &KNIndex);
         if (ns!=SurfaceIndex) continue;
         for(int nq=0; nq<NUMPFT; nq++)
          ByEdge[nq][ne] = EdgePFT[static_cast<ptrdiff_t>(neTot)*NUMPFT + nq];
       };
   }

  /***************************************************************/
  /* produce flux plots if that was requested ********************/
  /***************************************************************/
  if (ByEdge)
   { 
     static const char *PFTNames[NUMPFT]
      ={"PAbs","PScat","FX","FY","FZ","TX","TY","TZ"};

     for(int nq=0; nq<NUMPFT; nq++)
      { char Tag[20];
        snprintf(Tag,20,"%s(%s)",PFTNames[nq],z2s(Omega));
        S->PlotScalarDensity(ByEdge[nq],2,FluxFileName,Tag);
      };

     free(ByEdge[0]);
     free(ByEdge);

   };
 
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void RWGGeometry::GetPFTMatrix(HVector *KN, cdouble Omega,
                               PFTOptions *Options,
                               HMatrix &PFTMatrix)
{
  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  PFTOptions DefaultOptions;
  if (Options==nullptr)
   { Options=&DefaultOptions;
     InitPFTOptions(Options);
   };
  IncField *IF=Options->IF;
  HMatrix *DRMatrix=Options->DRMatrix;

  /***************************************************************/
  /* the caller's PFTMatrix must have the right dimensions       */
  /***************************************************************/
  if ( PFTMatrix.NR != NumSurfaces || PFTMatrix.NC != NUMPFT )
   ErrExit("wrong-size PFTMatrix (%ix%i) passed to GetPFTMatrix "
           "(expected %ix%i)",PFTMatrix.NR,PFTMatrix.NC,NumSurfaces,NUMPFT);
  
  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  if (Options->PFTMethod==SCUFF_PFT_EMT)
   {
     if (Options->FluxFileName==nullptr)
      GetEMTPFTMatrix(this, Omega, IF, KN, DRMatrix,
                      &PFTMatrix, Options->Interior, Options->EMTPFTIMethod);
     else
      /* per-edge flux plots are produced surface-by-surface through
         GetPFT (whose EMT branch fills its ByEdge arrays from
         GetEMTPFTMatrix's per-edge output); the totals are the same
         as the single-call path */
      for(int ns=0; ns<NumSurfaces; ns++)
       { double PFT[NUMPFT];
         GetPFT(ns, KN, Omega, PFT, Options);
         PFTMatrix.SetEntriesD(ns,":",PFT);
       };
   }
  else if (Options->PFTMethod==SCUFF_PFT_MOMENTS)
   {
     GetMomentPFTMatrix(this, Omega, IF, KN, DRMatrix, &PFTMatrix);
   }
  else
   {
     for(int ns=0; ns<NumSurfaces; ns++)
      { double PFT[NUMPFT];
        GetPFT(ns, KN, Omega, PFT, Options);
        PFTMatrix.SetEntriesD(ns,":",PFT);
      };
   };
}

/***************************************************************/
/* allocating entry point: create the PFTMatrix and delegate.  */
/***************************************************************/
std::unique_ptr<HMatrix> RWGGeometry::GetPFTMatrix(HVector *KN, cdouble Omega,
                                                   PFTOptions *Options)
{
  auto PFTMatrix=std::make_unique<HMatrix>(NumSurfaces, NUMPFT);
  GetPFTMatrix(KN, Omega, Options, *PFTMatrix);
  return PFTMatrix;
}

/***************************************************************/
/* PFTBySurface is an NSxNQ input matrix whose (ns,nq) entry is*/
/* the #nqth PFT quantity for surface #ns.                     */
/* PFTByRegion is an NRxNQ output matrix whose (nr,nq) entry is*/
/* the #nqth PFT quantity for region #nr, calculated by        */
/* summing the surface-resolved PFTs in PFTBySurface, with     */
/* proper signs, for all surfaces bounding region #nr.         */
/***************************************************************/
void GetPFTByRegion(RWGGeometry *G, HMatrix *PFTBySurface,
                    HMatrix &PFTByRegion)
{
  int NS = G->NumSurfaces;
  int NR = G->NumRegions;
  if ( PFTByRegion.NR!=NR || PFTByRegion.NC!=NUMPFT )
   ErrExit("wrong-size PFTByRegion matrix (%ix%i) passed to GetPFTByRegion "
           "(expected %ix%i)",PFTByRegion.NR,PFTByRegion.NC,NR,NUMPFT);

  PFTByRegion.Zero();
  for(int nr=0; nr<NR; nr++)
   for(int ns=0; ns<NS; ns++)
    { 
      RWGSurface *S=G->Surfaces[ns];
      if (S->IsPEC) continue;
      double Sign = 0.0;
      if (S->RegionIndices[0]==nr) 
       Sign=1.0;
      else if (S->RegionIndices[1]==nr) 
       Sign=-1.0;
      else
       continue;
      for(int nq=0; nq<NUMPFT; nq++)
       PFTByRegion.AddEntry(nr, nq, Sign*PFTBySurface->GetEntry(ns, nq));
    };
}

/***************************************************************/
/* routine for initializing a PFTOptions structure to default  */
/* values; creates and returns a new default structure if      */
/* called with Options=NULL or with no argument                */
/***************************************************************/
PFTOptions *InitPFTOptions(PFTOptions *Options)
{
  if (Options==nullptr)
   Options = (PFTOptions *)mallocEC( sizeof(PFTOptions) );

  // general options
  Options->PFTMethod = SCUFF_PFT_DEFAULT;
  Options->FluxFileName=nullptr;
  Options->DRMatrix=nullptr;
  Options->IF=nullptr;
  Options->kBloch=nullptr;

  // options affecting overlap PFT computation
  Options->RHSVector = nullptr;

  // options affecting DSI PFT computation
  // (note: DSIRadius=0 means autodetect the radius)
  Options->DSIMesh=nullptr;
  Options->DSIRadius=0.0;
  Options->DSIPoints=302;
  Options->DSIFarField=false;
 
  // options affecting EMTPFT power computation
  Options->Itemize=false;
  Options->Interior=false;
  Options->EMTPFTIMethod=SCUFF_EMTPFTI_DEFAULT;
  Options->TInterior=Options->TExterior=nullptr;

  // options affecting moment PFT computation
  Options->KeepQpTerm=false;
  Options->MomentFileBase=nullptr;

  Options->GetRegionPFTs=false;

  return Options;
}

} // namespace scuff
