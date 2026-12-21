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
 * GetFlux.cc  -- evaluate the four-matrix-trace formulas that give
 *             -- the spectral density of power/momentum flux at a 
 *             -- single frequency
 *
 * homer reid  -- 2/2012
 *
 */

#include <cerrno>
#include <cstring>
#include "scuff-neq.h"
#include "libscuffInternals.h"

#define II cdouble(0.0,1.0)

namespace {
using UniqueFile = std::unique_ptr<FILE, int (*)(FILE *)>;

UniqueFile OpenAppendOrExit(const std::string &Path)
{
  UniqueFile f(fopen(Path.c_str(), "a"), &fclose);
  if (!f)
   ErrExit("could not open file %s for writing (%s)",
           Path.c_str(), strerror(errno));
  return f;
}
} // namespace

/***************************************************************/
/* Undo the SCUFF-internal normalization of the BEM matrix by   */
/* applying, entrywise, the Hadamard pattern                     */
/*   H = [ (K,K)->ZVAC , (K,N)->-1 ]                            */
/*       [ (N,K)->+1   , (N,N)->-1/ZVAC ]                       */
/* which maps SCUFF's internal basis normalization onto the     */
/* (volts, amperes) reaction convention used by the flux and    */
/* Rytov formulas. Slot types are read from the geometry: PEC   */
/* and SURFACE_IMPEDANCE sheets carry a single electric (K)     */
/* slot per edge, dielectric surfaces a (K,N) pair per edge.    */
/* The former fixed-stride implementation assumed every surface */
/* was dielectric and mis-scaled matrices containing PEC blocks.*/
/* For all-dielectric geometries the two forms agree exactly.   */
/***************************************************************/
void UndoSCUFFMatrixTransformation(const RWGGeometry *G, HMatrix *M)
{
  const int NBF = G->TotalBFs;
  std::vector<char> SlotType(NBF, 0); // 0=K, 1=N
  for(int ns=0; ns<G->NumSurfaces; ns++)
   { const RWGSurface *S=G->Surfaces[ns];
     const int Offset=G->BFIndexOffset[ns];
     if ( !(S->IsPEC) )
      for(int ne=0; ne<S->NumEdges; ne++)
       SlotType[Offset + 2*ne + 1] = 1;
   };

  for(int nr=0; nr<NBF; nr++)
   for(int nc=0; nc<NBF; nc++)
    {
      cdouble Val=M->GetEntry(nr,nc);
      if (SlotType[nr]==0)
       { if (SlotType[nc]==0) Val = ZVAC*Val;       // (K,K)
         else                 Val = -1.0*Val;       // (K,N)
       }
      else
       { if (SlotType[nc]==1) Val = -1.0*Val/ZVAC;  // (N,N)
         else                 continue;             // (N,K): unchanged
       };
      M->SetEntry(nr,nc,Val);
    };
}

/***************************************************************/
/* Compute the dressed Rytov matrix for sources contained in   */
/* SourceSurface. The matrix is stored in the DRMatrix         */
/* field of the SNEQD structure.                               */
/*                                                             */
/* The "bare" Rytov source block is the symmetrized portion of */
/* the BEM matrix belonging to the fluctuating material alone: */
/*  - dielectric bodies: the interior T-matrix block TInt      */
/*  - SURFACE_IMPEDANCE sheets: the sheet block                */
/*    Z_ab = -Zeta(X_ab) <b_a|b_b>, whose Hermitian            */
/*    symmetrization reduces to the dissipative Re(Zeta) part  */
/*    as the fluctuation-dissipation theorem requires          */
/*    (upstream issue #117). Sheets carry electric currents    */
/*    only, hence the single-slot (PEC) basis indexing below.  */
/***************************************************************/
#define RYTOVPF (-4.0/M_PI)
static void ComputeDRMatrix(SNEQData *SNEQD, int SourceSurface, cdouble Omega)
{
  Log("...computing DR matrix");

  RWGGeometry *G  = SNEQD->G.get();
  HMatrix *M      = SNEQD->M.get();
  HMatrix *DR     = SNEQD->DRMatrix.get();

  RWGSurface *S   = G->Surfaces[SourceSurface];
  int NBFS        = S->NumBFs;
  int OffsetS     = G->BFIndexOffset[SourceSurface];
  HMatrix *TInt   = SNEQD->TInt[SourceSurface];

  DR->Zero();

  /***************************************************************/
  /* SURFACE_IMPEDANCE sheet: stamp Sym(Z_corr) into the         */
  /* sheet's NumEdges-wide diagonal block of DRMatrix.           */
  /***************************************************************/
  if (S->IsPEC)
   {
     if (S->SurfaceZeta==nullptr)
      ErrExit("internal error: ComputeDRMatrix called for plain PEC surface");
     HMatrix Zcorr(NBFS, NBFS, LHM_COMPLEX);
     GetSurfaceZetaBEMBlock(S, Omega, &Zcorr);
     for(int a=0; a<NBFS; a++)
      for(int b=a; b<NBFS; b++)
       {
         // the sheet block enters in the same SCUFF-internal
         // normalization as the BEM matrix itself, hence the same
         // (K,K)->ZVAC Hadamard factor used by the matrix rescaling
         cdouble SymZ = 0.5*RYTOVPF*( ZVAC*Zcorr.GetEntry(a,b)
                                    + conj(ZVAC*Zcorr.GetEntry(b,a)) );
         DR->SetEntry(OffsetS+a, OffsetS+b, SymZ);
         DR->SetEntry(OffsetS+b, OffsetS+a, conj(SymZ));
       };
   }
  else
   /***************************************************************/
   /* dielectric body: stamp Sym(T_s) = (T_s + T_s^\dagger) / 2    */
   /* into the sth diagonal block of DRMatrix,                     */
   /* undoing the SCUFF matrix transformation along the way.      */
   /***************************************************************/
   for(int a=0; a<(NBFS/2); a++)
    for(int b=a; b<(NBFS/2); b++)
     {
       cdouble TEEab = ZVAC * TInt->GetEntry(2*a+0, 2*b+0);
       cdouble TEMab = -1.0 * TInt->GetEntry(2*a+0, 2*b+1);
       cdouble TMEab =        TInt->GetEntry(2*a+1, 2*b+0);
       cdouble TMMab = -1.0 * TInt->GetEntry(2*a+1, 2*b+1) / ZVAC;

       cdouble TEEba = ZVAC * TInt->GetEntry(2*b+0, 2*a+0);
       cdouble TEMba = -1.0 * TInt->GetEntry(2*b+0, 2*a+1);
       cdouble TMEba =        TInt->GetEntry(2*b+1, 2*a+0);
       cdouble TMMba = -1.0 * TInt->GetEntry(2*b+1, 2*a+1) / ZVAC;

       cdouble SymTEE = 0.5*RYTOVPF*( TEEab + conj(TEEba) );
       cdouble SymTEM = 0.5*RYTOVPF*( TEMab + conj(TMEba) );
       cdouble SymTME = 0.5*RYTOVPF*( TMEab + conj(TEMba) );
       cdouble SymTMM = 0.5*RYTOVPF*( TMMab + conj(TMMba) );

       DR->SetEntry(OffsetS + 2*a+0, OffsetS + 2*b+0, SymTEE );
       DR->SetEntry(OffsetS + 2*b+0, OffsetS + 2*a+0, conj(SymTEE) );

       DR->SetEntry(OffsetS + 2*a+0, OffsetS + 2*b+1, SymTEM );
       DR->SetEntry(OffsetS + 2*b+1, OffsetS + 2*a+0, conj(SymTEM) );

       DR->SetEntry(OffsetS + 2*a+1, OffsetS + 2*b+0, SymTME );
       DR->SetEntry(OffsetS + 2*b+0, OffsetS + 2*a+1, conj(SymTME) );

       DR->SetEntry(OffsetS + 2*a+1, OffsetS + 2*b+1, SymTMM );
       DR->SetEntry(OffsetS + 2*b+1, OffsetS + 2*a+1, conj(SymTMM) );
    };

  /***************************************************************/
  /* set DR = W * DR * W' ****************************************/
  /* by computing DR = M \ (M \ DR)'       ***********************/
  /***************************************************************/
  M->LUSolve(DR);
  DR->Adjoint();
  M->LUSolve(DR);

  Log("...done with DR matrix");
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
bool DoDSIAtThisFrequency(SNEQData *SNEQD, cdouble Omega)
{
  HVector *OmegaPoints=SNEQD->DSIOmegaPoints.get();
  if (OmegaPoints==0)
   return true;
  for(int n=0; n<OmegaPoints->N; n++)
   if (EqualFloat(Omega, OmegaPoints->GetEntry(n)))
    return true;
  return false;
}

/***************************************************************/
/* evaluate trace formulas for the contribution of sources     */
/* inside SourceSurface to the fluxes of all spatially-        */
/* integrated quantities on all surfaces.                      */
/* return 0 if the calculation was skipped for one reason or   */
/* another, or 1 if the calculation was done.                  */
/***************************************************************/
int GetSIFlux(SNEQData *SNEQD, int SourceSurface, cdouble Omega,
              double *kBloch, const SNEQPFTMethod &PFTEntry, HMatrix *PFTMatrix,
              bool SuppressPlot=false)
{
  RWGGeometry *G      = SNEQD->G.get();
  int NumSurfaces     = G->NumSurfaces;
  bool OmitSelfTerms  = SNEQD->OmitSelfTerms;
  HMatrix *DRMatrix   = SNEQD->DRMatrix.get();
  int DestOnly        = SNEQD->DestOnly;

  if (     PFTEntry.Method==SCUFF_PFT_DSI
       && !DoDSIAtThisFrequency(SNEQD, Omega)
     ) return 0;

  /*--------------------------------------------------------------*/
  /*- initialize PFT options structure ---------------------------*/
  /*--------------------------------------------------------------*/
  PFTOptions *PFTOpts = &(SNEQD->PFTOpts);
  PFTOpts->DRMatrix   = DRMatrix;
  PFTOpts->kBloch     = kBloch;
  PFTOpts->PFTMethod  = PFTEntry.Method;

  if (PFTEntry.Method == SCUFF_PFT_DSI)
   { if (PFTEntry.UseDSIMesh)
      PFTOpts->DSIMesh = SNEQD->DSIMesh.empty() ? nullptr : SNEQD->DSIMesh.c_str();
     else
      { PFTOpts->DSIMesh   = nullptr;
        PFTOpts->DSIPoints = PFTEntry.DSIPoints;
      }
   }

  std::string FluxFileName;
  bool DoPlot = SNEQD->PlotFlux && !SuppressPlot;
  PFTOpts->FluxFileName = nullptr;

  /*--------------------------------------------------------------*/
  /*- do the PFT calculation           ---------------------------*/
  /*--------------------------------------------------------------*/
  if (PFTEntry.Method==SCUFF_PFT_EMT)
   {
     if (!DoPlot)
      G->GetPFTMatrix(nullptr, Omega, PFTOpts, *PFTMatrix);
     else
      /* flux plots for the EMT method are produced surface by
         surface through the GetPFT() entry point (as for the DSI
         and overlap methods); self terms are included, matching
         the GetPFTMatrix() path used when no plots are requested */
      for(int DestSurface=0; DestSurface<NumSurfaces; DestSurface++)
       {
         FluxFileName = std::string(GetFileBase(G->GeoFileName)) + "."
                       + G->Surfaces[SourceSurface]->Label + "To"
                       + G->Surfaces[DestSurface]->Label + ".PFTFlux.pp";
         PFTOpts->FluxFileName = FluxFileName.data();

         double Flux[NUMPFT]{};
         PFTOpts->TInterior=SNEQD->TInt[DestSurface];
         PFTOpts->TExterior=SNEQD->TExt[DestSurface];
         G->GetPFT(DestSurface, nullptr, Omega, Flux, PFTOpts);
         PFTMatrix->SetEntriesD(DestSurface, ":", Flux);
       };
   }
  else
   {
     PFTMatrix->Zero();
     for(int DestSurface=0; DestSurface<NumSurfaces; DestSurface++)
      {
        if ( (SourceSurface==DestSurface) && OmitSelfTerms )
         continue;
        if ( (DestOnly!=-1 && DestSurface!=DestOnly) )
         continue;

        if(DoPlot)
         { FluxFileName = std::string(GetFileBase(G->GeoFileName)) + "."
                        + G->Surfaces[SourceSurface]->Label + "To"
                        + G->Surfaces[DestSurface]->Label + ".PFTFlux.pp";
           PFTOpts->FluxFileName = FluxFileName.data();
         }

        double Flux[NUMPFT]{};
        PFTOpts->TInterior=SNEQD->TInt[DestSurface];
        PFTOpts->TExterior=SNEQD->TExt[DestSurface];
        G->GetPFT(DestSurface, nullptr, Omega, Flux, PFTOpts);
        if (PFTEntry.Method==SCUFF_PFT_DSI)
         Flux[PFT_PSCAT]=-Flux[PFT_PABS];
        PFTMatrix->SetEntriesD(DestSurface, ":", Flux);
      };
   };

  return 1;

}

/***************************************************************/
/***************************************************************/
/***************************************************************/
static bool IsActiveSource(const SNEQData *SNEQD, int nss)
{
  if (SNEQD->SourceOnly != -1 && nss != SNEQD->SourceOnly)
   return false;
  // plain PEC surfaces fluctuate not at all and are skipped;
  // SURFACE_IMPEDANCE sheets (modeled as PEC surfaces with a finite
  // sheet impedance) are lossy and do act as thermal sources
  // (upstream issue #117)
  const RWGSurface *S = SNEQD->G->Surfaces[nss];
  if (S->IsPEC && (S->SurfaceZeta == nullptr))
   return false;
  return true;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
int GetBZIFDim(const SNEQData *SNEQD)
{
  const RWGGeometry *G = SNEQD->G.get();
  int NS = G->NumSurfaces;
  int NR = G->NumRegions;
  int NT = SNEQD->NumTransformations;
  int NumPFTMethods = static_cast<int>(SNEQD->PFTMethods.size());

  int ActiveSources = 0;
  for (int nss = 0; nss < NS; nss++)
   if (IsActiveSource(SNEQD, nss))
    ActiveSources++;

  int PerSource = NumPFTMethods * NS * NUMPFT
                + (SNEQD->SRXMatrix ? SNEQD->NX * NUMSRFLUX : 0);
  int PerTransform = ActiveSources * PerSource
                   + (SNEQD->PFTByRegion ? NumPFTMethods * (NR+1)*(NR+1) * NUMPFT : 0);
  return NT * PerTransform;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
static void EvaluateFlux(SNEQData *SNEQD, cdouble Omega, double *kBloch,
                         double *FluxVector)
{
  /***************************************************************/
  /* extract fields from SNEQData structure **********************/
  /***************************************************************/
  RWGGeometry *G      = SNEQD->G.get();
  HMatrix *M          = SNEQD->M.get();
  HMatrix *const *TExt = SNEQD->TExt.data();
  HMatrix *const *TInt = SNEQD->TInt.data();

  int NS              = G->NumSurfaces;
  const std::string &FileBase = SNEQD->FileBase;
  bool CollectingBZ   = (FluxVector != nullptr);
  const char *ByKSuffix = CollectingBZ ? ".byOmegakBloch" : "";

  if (G->LDim==0)
   Log("Computing neq quantities at omega=%s...",z2s(Omega));
  else if (G->LDim==1)
   Log("Computing neq quantities at (omega,kx)=(%s,%g)...",z2s(Omega),kBloch[0]);
  else
   Log("Computing neq quantities at (omega,kx,ky)=(%s,%g,%g)...",z2s(Omega),kBloch[0],kBloch[1]);

  // For periodic geometries with nonzero kBloch, the BEM matrix is not
  // symmetric (M(nsp, ns) != M(ns, nsp)^T), so lower off-diagonal blocks
  // must be assembled explicitly.
  bool MatrixIsSymmetric = (!kBloch || G->LDim==0
                            || (kBloch[0]==0.0 && (G->LDim<2 || kBloch[1]==0.0)));

  /***************************************************************/
  /* before entering the loop over transformations, we first     */
  /* assemble the (transformation-independent) T matrix blocks.  */
  /***************************************************************/
  for(int nr=0; nr<G->NumRegions; nr++)
   G->RegionMPs[nr]->Zero();
  for(int ns=0; ns<NS; ns++)
   { 
     if (G->Mate[ns]!=-1)
      { Log(" Block %i is identical to %i (reusing T matrices)",ns,G->Mate[ns]);
        continue;
      }
     else
      Log(" Assembling self contributions to T(%i)...",ns);

     if ( !(G->Surfaces[ns]->IsPEC) )
      { G->RegionMPs[ G->Surfaces[ns]->RegionIndices[1] ]->UnZero();
        G->AssembleBEMMatrixBlock(ns, ns, Omega, kBloch, TInt[ns]);
        G->RegionMPs[ G->Surfaces[ns]->RegionIndices[1] ]->Zero();
      };

     G->RegionMPs[ G->Surfaces[ns]->RegionIndices[0] ]->UnZero();
     G->AssembleBEMMatrixBlock(ns, ns, Omega, kBloch, TExt[ns]);
     G->RegionMPs[ G->Surfaces[ns]->RegionIndices[0] ]->Zero();
   };
  for(int nr=0; nr<G->NumRegions; nr++)
   G->RegionMPs[nr]->UnZero();

  /***************************************************************/
  /* now loop over transformations.                              */
  /* note: 'gtc' stands for 'geometrical transformation complex' */
  /***************************************************************/
  int OutIdx = 0;
  for(int nt=0; nt<SNEQD->NumTransformations; nt++)
   { 
     /*--------------------------------------------------------------*/
     /*- transform the geometry -------------------------------------*/
     /*--------------------------------------------------------------*/
     char *Tag=SNEQD->GTCs[nt]->Tag;
     G->Transform(SNEQD->GTCs[nt].get());
     Log(" Computing quantities at geometrical transform %s",Tag);

     /*--------------------------------------------------------------*/
     /* assemble off-diagonal matrix blocks.                         */
     /* note that not all off-diagonal blocks necessarily need to    */
     /* be recomputed for all transformations; this is what the 'if' */
     /* statement here is checking for.                              */
     /*--------------------------------------------------------------*/
     for(int nb=0, ns=0; ns<NS; ns++)
      for(int nsp=ns+1; nsp<NS; nsp++, nb++)
       if ( nt==0 || G->SurfaceMoved[ns] || G->SurfaceMoved[nsp] )
        { G->AssembleBEMMatrixBlock(ns, nsp, Omega, kBloch, SNEQD->U[nb].get());
          if (!MatrixIsSymmetric)
           G->AssembleBEMMatrixBlock(nsp, ns, Omega, kBloch, SNEQD->ULower[nb].get());
        };
     Log("...SN done with ABMB");

     /*--------------------------------------------------------------*/
     /*- stamp all blocks into the BEM matrix and LU-factorize      -*/
     /*--------------------------------------------------------------*/
     M->Zero();
     for(int nb=0, ns=0; ns<NS; ns++)
      { 
        int RowOffset=G->BFIndexOffset[ns];
        M->InsertBlock(TExt[ns], RowOffset, RowOffset);
        if( !(G->Surfaces[ns]->IsPEC) )
         M->AddBlock(TInt[ns], RowOffset, RowOffset);

        for(int nsp=ns+1; nsp<NS; nsp++, nb++)
         { int ColOffset=G->BFIndexOffset[nsp];
           M->InsertBlock(SNEQD->U[nb].get(), RowOffset, ColOffset);
           if (MatrixIsSymmetric)
            M->InsertBlockTranspose(SNEQD->U[nb].get(), ColOffset, RowOffset);
           else
            M->InsertBlock(SNEQD->ULower[nb].get(), ColOffset, RowOffset);
         };
      };
     UndoSCUFFMatrixTransformation(G, M);
     Log("LU factorizing...");
     M->LUFactorize();

     /*--------------------------------------------------------------*/
     /*- compute the requested quantities for all objects           -*/
     /*- note: nss = 'num surface, source'                          -*/
     /*-       nsd = 'num surface, destination'                     -*/
     /*--------------------------------------------------------------*/
     size_t NumPFTMethods      = SNEQD->PFTMethods.size();
     HMatrix *PFTMatrix        = SNEQD->PFTMatrix.get();
     HMatrix *PFTByRegion      = SNEQD->PFTByRegion.get();
     auto *RegionRegionPFT = SNEQD->RegionRegionPFT.data();
     int NR = G->NumRegions;
     if (RegionRegionPFT != nullptr)
      for(size_t npm=0; npm<NumPFTMethods; npm++)
       RegionRegionPFT[npm]->Zero();
     for(int nss=0; nss<NS; nss++)
      {
        if (!IsActiveSource(SNEQD, nss))
         continue;

        // compute the "dressed Rytov" matrix for this source
        ComputeDRMatrix(SNEQD, nss, Omega);

        // compute spatially-integrated flux quantities for
        // all destination objects using all requested 
        // calculation methods
        for(size_t npm=0; npm<NumPFTMethods; npm++)
         {
           const SNEQPFTMethod &PFTEntry = SNEQD->PFTMethods[npm];
           int Status=GetSIFlux(SNEQD, nss, Omega, kBloch,
                                PFTEntry, PFTMatrix, CollectingBZ);
           if (Status==0)
            { if (CollectingBZ)
               { for (int i = 0; i < NS*NUMPFT; i++)
                  FluxVector[OutIdx++] = 0.0;
               }
              continue;
            }

           UniqueFile f = OpenAppendOrExit(PFTEntry.FileName + ByKSuffix);
           for(int nsd=0; nsd<NS; nsd++)
            {
              fprintf(f.get(),"%s %e ",Tag,real(Omega));
              if (kBloch != nullptr) fprintVec(f.get(),kBloch,G->LDim);
              fprintf(f.get(),"%i%i ",nss+1,nsd+1);
              for(int nq=0; nq<NUMPFT; nq++)
               { double Val = PFTMatrix->GetEntryD(nsd,nq);
                 fprintf(f.get(),"%+.8e ",Val);
                 if (CollectingBZ)
                  FluxVector[OutIdx++] = Val;
               }
              fprintf(f.get(),"\n");
            };

           if (PFTByRegion != nullptr)
            { GetPFTByRegion(G, PFTMatrix, *PFTByRegion);
              int nsr1 = G->Surfaces[nss]->RegionIndices[0]; // source region 1
              int nsr2 = G->Surfaces[nss]->RegionIndices[1]; // source region 2
              for(int ndr=0; ndr<NR; ndr++) // ndr = destination region
               for(int nq=0; nq<NUMPFT; nq++)
                { double PFT = PFTByRegion->GetEntryD(ndr, nq);
                  if (nsr1>0)
                   RegionRegionPFT[npm]->AddEntry( (nsr1+1)*(NR+1) + ndr+1, nq, PFT);
                  /* nsr2==-1 for one-region (sheet) source surfaces, which
                     border no interior region */
                  if (nsr2>0)
                   RegionRegionPFT[npm]->AddEntry( (nsr2+1)*(NR+1) + ndr+1, nq, PFT);
                };
            };
         };

        // compute spatially-resolved flux quantities for
        // all evaluation points
        if (SNEQD->SRXMatrix)
          { 
            HMatrix *SRXMatrix = SNEQD->SRXMatrix.get();
            HMatrix *SRFMatrix = SNEQD->SRFMatrix.get();
            HMatrix *DRMatrix  = SNEQD->DRMatrix.get();
            GetSRFluxTrace(G, SRXMatrix, Omega, DRMatrix, *SRFMatrix, kBloch);

            UniqueFile f = OpenAppendOrExit(FileBase + ".SRFlux" + ByKSuffix);
            for(int nx=0; nx<SRXMatrix->NR; nx++)
             {
               double X[3]{}, SRFlux[NUMSRFLUX]{};
               SRXMatrix->GetEntriesD(nx,":",X);
               SRFMatrix->GetEntriesD(nx,":",SRFlux);

               fprintf(f.get(),"%s %e ",Tag,real(Omega));
               if (kBloch != nullptr)
                fprintVec(f.get(), kBloch, G->LDim);
               fprintf(f.get(),"%e %e %e %i ",X[0],X[1],X[2],nss);
               for(int nfc=0; nfc<NUMSRFLUX; nfc++)
                { double Val = SRFMatrix->GetEntryD(nx,nfc);
                  fprintf(f.get(),"%e ",Val);
                  if (CollectingBZ)
                   FluxVector[OutIdx++] = Val;
                }
               fprintf(f.get(),"\n");
             };
          };

      }; // for(int nss=0; nss<NS; nss++)

     if (PFTByRegion != nullptr)
      for(size_t npm=0; npm<NumPFTMethods; npm++)
       {
         for(int nsr=0; nsr<NR; nsr++)
          for(int ndr=0; ndr<NR; ndr++)
           for(int nq=0; nq<NUMPFT; nq++)
            { double PFT=RegionRegionPFT[npm]->GetEntryD( (nsr+1)*(NR+1) + ndr+1, nq);
              RegionRegionPFT[npm]->AddEntry( 0*(NR+1) + ndr+1, nq, PFT );
              RegionRegionPFT[npm]->AddEntry( 0*(NR+1) +     0, nq, PFT );
            };

         UniqueFile f = OpenAppendOrExit(SNEQD->PFTMethods[npm].FileName + ".byRegion" + ByKSuffix);
         for(int nsr=0; nsr<=NR; nsr++) // ndr = number of destination region
          for(int ndr=0; ndr<=NR; ndr++) // ndr = number of destination region
           { fprintf(f.get(),"%s %e ",Tag,real(Omega));
             if (kBloch != nullptr) fprintVec(f.get(),kBloch,G->LDim);
             fprintf(f.get(),"%i%i ",nsr,ndr);
             for(int nq=0; nq<NUMPFT; nq++)
              { double Val = RegionRegionPFT[npm]->GetEntryD( nsr*(NR+1) + ndr, nq);
                fprintf(f.get(),"%+.8e ",Val);
                if (CollectingBZ)
                 FluxVector[OutIdx++] = Val;
              }
             fprintf(f.get(),"\n");
           };
       };
         

     /*--------------------------------------------------------------*/
     /* untransform the geometry                                     */
     /*--------------------------------------------------------------*/
     G->UnTransform();
     Log(" ...done!");

  }; // for (nt=0; nt<SNEQD->NumTransformations... )

  /*--------------------------------------------------------------*/
  /*- at the end of the first successful frequency calculation,  -*/
  /*- we dump out the cache to disk, and then tell ourselves not -*/
  /*- to dump the cache to disk again (explain me)               -*/
  /*--------------------------------------------------------------*/
  if ( SNEQD->WriteCache ) 
   { StoreCache( SNEQD->WriteCache );
     SNEQD->WriteCache=nullptr;
   };

}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void WriteFlux(SNEQData *SNEQD, cdouble Omega, double *kBloch)
{
  EvaluateFlux(SNEQD, Omega, kBloch, nullptr);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void GetFluxBZIntegrand(void *pSNEQD, cdouble Omega, double *kBloch,
                        double *FluxVector)
{
  auto *SNEQD = static_cast<SNEQData *>(pSNEQD);
  EvaluateFlux(SNEQD, Omega, kBloch, FluxVector);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void WriteBZIntegratedFlux(SNEQData *SNEQD, cdouble Omega,
                           const double *FluxVector)
{
  RWGGeometry *G          = SNEQD->G.get();
  int NS                  = G->NumSurfaces;
  int NR                  = G->NumRegions;
  size_t NumPFTMethods    = SNEQD->PFTMethods.size();
  const std::string &FileBase = SNEQD->FileBase;

  int Idx = 0;
  for (int nt = 0; nt < SNEQD->NumTransformations; nt++)
   { char *Tag = SNEQD->GTCs[nt]->Tag;

     for (int nss = 0; nss < NS; nss++)
      { if (!IsActiveSource(SNEQD, nss))
         continue;

        for (size_t npm = 0; npm < NumPFTMethods; npm++)
         { const SNEQPFTMethod &PFTEntry = SNEQD->PFTMethods[npm];
           if (PFTEntry.Method==SCUFF_PFT_DSI && !DoDSIAtThisFrequency(SNEQD, Omega))
            { Idx += NS * NUMPFT;
              continue;
            }
           UniqueFile f = OpenAppendOrExit(PFTEntry.FileName);
           for (int nsd = 0; nsd < NS; nsd++)
            { fprintf(f.get(), "%s %e %i%i ", Tag, real(Omega), nss+1, nsd+1);
              for (int nq = 0; nq < NUMPFT; nq++)
               fprintf(f.get(), "%+.8e ", FluxVector[Idx++]);
              fprintf(f.get(), "\n");
            }
         }

        if (SNEQD->SRXMatrix)
         { HMatrix *SRXMatrix = SNEQD->SRXMatrix.get();
           UniqueFile f = OpenAppendOrExit(FileBase + ".SRFlux");
           for (int nx = 0; nx < SRXMatrix->NR; nx++)
            { double X[3]{};
              SRXMatrix->GetEntriesD(nx, ":", X);
              fprintf(f.get(), "%s %e %e %e %e %i ", Tag, real(Omega), X[0], X[1], X[2], nss);
              for (int nfc = 0; nfc < NUMSRFLUX; nfc++)
               fprintf(f.get(), "%e ", FluxVector[Idx++]);
              fprintf(f.get(), "\n");
            }
         }
      }

     if (SNEQD->PFTByRegion)
      for (size_t npm = 0; npm < NumPFTMethods; npm++)
       { UniqueFile f = OpenAppendOrExit(SNEQD->PFTMethods[npm].FileName + ".byRegion");
         for (int nsr = 0; nsr <= NR; nsr++)
          for (int ndr = 0; ndr <= NR; ndr++)
           { fprintf(f.get(), "%s %e %i%i ", Tag, real(Omega), nsr, ndr);
             for (int nq = 0; nq < NUMPFT; nq++)
              fprintf(f.get(), "%+.8e ", FluxVector[Idx++]);
             fprintf(f.get(), "\n");
           }
       }
   }
}
