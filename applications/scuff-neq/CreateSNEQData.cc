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
 * CreateSNEQData.cc -- a utility function to initialize a 
 *                   -- scuff-neq data structure for a given
 *                   -- run of the code
 *
 * homer reid      -- 2/2012
 *
 */

#include <cerrno>
#include <cstring>
#include <libTriInt.h>
#include "scuff-neq.h"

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
/***************************************************************/
/***************************************************************/
const char *QuantityNames[NUMPFT]=
 { "PAbs", "PRad",
   "XForce",  "YForce",  "ZForce",
   "XTorque", "YTorque", "ZTorque"
 };

/***************************************************************/
/***************************************************************/
/***************************************************************/
void WriteSIFluxFilePreamble(const SNEQData *SNEQD, const std::string &FileName,
                             bool ByRegion=false, bool IncludeKBloch=true,
                             bool ByOmegakBloch=false)
{
  const char *Suffix = ByOmegakBloch ? (ByRegion ? ".byRegion.byOmegakBloch" : ".byOmegakBloch")
                                     : (ByRegion ? ".byRegion" : "");
  UniqueFile f = OpenAppendOrExit(FileName + Suffix);
  fprintf(f.get(),"\n");
  fprintf(f.get(),"# scuff-neq " VERSIONSTRING " run on ");
  fprintf(f.get(),"%s (%s)\n",GetHostName(),GetTimeString());
  fprintf(f.get(),"# data file columns: \n");
  fprintf(f.get(),"# 1 transform tag\n");
  fprintf(f.get(),"# 2 omega \n");
  int nq=3;
  int LDim = (IncludeKBloch && SNEQD->G->LBasis) ? SNEQD->G->LBasis->NC : 0;
  if (LDim>=1)
   fprintf(f.get(),"# %i kBloch_x \n",nq++);
  if (LDim>=2)
   fprintf(f.get(),"# %i kBloch_y \n",nq++);
  if (ByRegion)
   fprintf(f.get(),"# %i (sourceRegion,destRegion) \n",nq++);
  else
   fprintf(f.get(),"# %i (sourceSurface,destSurface) \n",nq++);
  for(int nPFT=0; nPFT<NUMPFT; nPFT++)
   fprintf(f.get(),"# %i %s flux spectral density\n",
  nq++,QuantityNames[nPFT]);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void WriteSRFluxFilePreamble(const SNEQData *SNEQD, const std::string &FileBase,
                             bool IncludeKBloch, bool ByOmegakBloch=false)
{
  const char *Suffix = ByOmegakBloch ? ".SRFlux.byOmegakBloch" : ".SRFlux";
  UniqueFile f = OpenAppendOrExit(FileBase + Suffix);
  fprintf(f.get(),"\n");
  fprintf(f.get(),"# scuff-neq " VERSIONSTRING " run on %s (%s)\n",GetHostName(),GetTimeString());
  fprintf(f.get(),"# data file columns: \n");
  fprintf(f.get(),"# 1 transform tag\n");
  fprintf(f.get(),"# 2 omega \n");
  int nq=3;
  int LDim = (IncludeKBloch && SNEQD->G->LBasis) ? SNEQD->G->LBasis->NC : 0;
  if (LDim>=1)
   fprintf(f.get(),"# %i kBloch_x \n",nq++);
  if (LDim==2)
   fprintf(f.get(),"# %i kBloch_y \n",nq++);
  fprintf(f.get(),"# %i, %i, %i x,y,z (coordinates of eval point)\n",nq,nq+1,nq+2);
  nq+=3;
  fprintf(f.get(),"# %i sourceObject \n",nq++);
  fprintf(f.get(),"# %2i %2i %2i Px,    Py,    Pz  \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f.get(),"# %2i %2i %2i Txx,   Txy,   Txz \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f.get(),"# %2i %2i %2i Tyx,   Tyy,   Tyz \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f.get(),"# %2i %2i %2i Tzx,   Tzy,   Tzz \n",nq,nq+1,nq+2); nq+=3;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
std::unique_ptr<SNEQData> CreateSNEQData(const char *GeoFile, const char *TransFile,
                                         const std::vector<SNEQPFTMethod> &PFTMethodsIn,
                                         const char *EPFile, const char *pFileBase,
                                         bool DoBZIntegration)
{

  auto SNEQD = std::make_unique<SNEQData>();
  SNEQD->WriteCache = nullptr;
  SNEQD->SourceOnly = -1;
  SNEQD->DestOnly   = -1;

  /*--------------------------------------------------------------*/
  /*-- try to create the RWGGeometry -----------------------------*/
  /*--------------------------------------------------------------*/
  SNEQD->G = std::make_unique<RWGGeometry>(GeoFile);
  RWGGeometry *G = SNEQD->G.get();
  SNEQD->DoBZIntegration = (G->LBasis != nullptr) && DoBZIntegration;
  bool IncludeKBlochMain = (G->LBasis != nullptr) && !SNEQD->DoBZIntegration;

  /*--------------------------------------------------------------*/
  /*- SURFACE_IMPEDANCE sheets are not yet supported by scuff-neq */
  /*- on periodic geometries: the impedance (overlap) term is a   */
  /*- cell-local contribution and is stamped into the periodic    */
  /*- home-cell self-block like any other local term (so          */
  /*- deterministic periodic sheet scattering works), but the     */
  /*- dressed-Rytov flux machinery for sheets at LDim>0 is        */
  /*- unvalidated, and the only sheet-validated method, --EMTPFT, */
  /*- does not support periodic geometries at all upstream.       */
  /*- Reject rather than mislead.                                 */
  /*--------------------------------------------------------------*/
  if (G->LDim > 0)
   for (int ns=0; ns<G->NumSurfaces; ns++)
    if (G->Surfaces[ns]->SurfaceZeta != nullptr)
     ErrExit("LATTICE geometries with SURFACE_IMPEDANCE surfaces are "
             "not supported by scuff-neq (sheet thermal fluxes are "
             "validated only for non-periodic geometries; the EMTPFT "
             "method does not support LDim>0)");

  if (pFileBase != nullptr)
   SNEQD->FileBase = pFileBase;
  else
   SNEQD->FileBase = GetFileBase(G->GeoFileName);

  /*--------------------------------------------------------------*/
  /*- default PFT method if none requested: EMTPFT for compact    */
  /*- geometries, OPFT for periodic geometries (EMTPFT uses the   */
  /*- free-space kernel and does not support LATTICE geometries). */
  /*--------------------------------------------------------------*/
  SNEQD->PFTMethods = PFTMethodsIn;
  if (SNEQD->PFTMethods.empty() && EPFile == nullptr)
   { SNEQPFTMethod DefaultMethod{};
     if (G->LDim > 0)
      { DefaultMethod.Method = SCUFF_PFT_OVERLAP;
        Log("Periodic geometry: defaulting to --OPFT (EMTPFT is not supported for LATTICE geometries).");
      }
     else
      DefaultMethod.Method = SCUFF_PFT_EMT;
     SNEQD->PFTMethods.push_back(DefaultMethod);
   }
  if (G->LDim > 0)
   for (const SNEQPFTMethod &Entry : SNEQD->PFTMethods)
    if (Entry.Method == SCUFF_PFT_EMT)
     ErrExit("--EMTPFT is not supported for periodic (LATTICE) geometries; use --OPFT or --DSIPFT");

  /*--------------------------------------------------------------*/
  /*- read the transformation file if one was specified and check */
  /*- that it plays well with the specified geometry file.        */
  /*- note if TransFile==0 then this code snippet still works; in */
  /*- this case the list of GTComplices is initialized to contain */
  /*- a single empty GTComplex and the check automatically passes.*/
  /*--------------------------------------------------------------*/
  SNEQD->GTCs=ReadTransFile(TransFile);
  SNEQD->NumTransformations = static_cast<int>(SNEQD->GTCs.size());
  char *ErrMsg=G->CheckGTCList(SNEQD->GTCs);
  if (ErrMsg != nullptr)
   ErrExit("file %s: %s",TransFile,ErrMsg);
  if (SNEQD->NumTransformations==1 && strcmp(SNEQD->GTCs[0]->Tag,"DEFAULT")==0)
   snprintf(SNEQD->GTCs[0]->Tag, 8, "0.0");

  /*--------------------------------------------------------------*/
  /*- figure out which PFT methods were requested and write       */
  /*- SIFlux file preambles                                       */
  /*--------------------------------------------------------------*/
  SNEQD->PFTMatrix = std::make_unique<HMatrix>(G->NumSurfaces, NUMPFT);
  InitPFTOptions( &(SNEQD->PFTOpts) );
  for(SNEQPFTMethod &Entry : SNEQD->PFTMethods)
   {
     std::string PFTName;
     if (Entry.Method == SCUFF_PFT_DSI)
      { if (Entry.UseDSIMesh)
         PFTName = "DSIMesh";
        else
         { if (Entry.DSIPoints <= 0)
            ErrExit("--DSIPoints must be a positive Lebedev rule order (got %i)",
                    Entry.DSIPoints);
           if (GetLebedevRule(Entry.DSIPoints) == nullptr)
            ErrExit("no Lebedev rule with %i points", Entry.DSIPoints);
           PFTName = "DSI" + std::to_string(Entry.DSIPoints);
         }
      }
     else if (Entry.Method == SCUFF_PFT_OVERLAP)
      PFTName = "OPFT";
     else if (Entry.Method == SCUFF_PFT_EMT_EXTERIOR)
      PFTName = "EMTPFT";
     else
      ErrExit("unsupported PFT method %i in scuff-neq", Entry.Method);

     Entry.FileName = SNEQD->FileBase + ".SIFlux." + PFTName;
     WriteSIFluxFilePreamble(SNEQD.get(), Entry.FileName,
                             false, IncludeKBlochMain, false);
     if (SNEQD->DoBZIntegration)
      WriteSIFluxFilePreamble(SNEQD.get(), Entry.FileName,
                              false, true, true);
   };
  
  int NT = SNEQD->NumTransformations;
  int NS = SNEQD->G->NumSurfaces;
  int NR = SNEQD->G->NumRegions;

  /*--------------------------------------------------------------*/
  /*- read the list of evaluation points for spatially-resolved  -*/
  /*- quantities                                                 -*/
  /*--------------------------------------------------------------*/
  SNEQD->NX        = 0; 
  SNEQD->NumSRQs   = 0;
  if (EPFile != nullptr)
   { 
     // if the EPFile has extension .msh, attempt to
     // read it in as a GMSH msh and take the vertices as
     // the eval-point coordinates
     if(strcasecmp(GetFileExtension(EPFile),"msh")==0)
      { auto S = std::make_unique<RWGSurface>(EPFile);
        if(S->ErrMsg != nullptr) ErrExit("%s", S->ErrMsg);
        SNEQD->SRXMatrix = std::make_unique<HMatrix>(S->NumVertices, 3);
        for(int nv=0; nv<S->NumVertices; nv++)
         SNEQD->SRXMatrix->SetEntriesD(nv,"0:2",S->Vertices + 3*nv);
        Log("Read %i SR eval points from mesh %s",S->NumVertices,EPFile);
      }
     else
      {
        SNEQD->SRXMatrix = std::make_unique<HMatrix>(EPFile);
        if (SNEQD->SRXMatrix->ErrMsg != nullptr)
         ErrExit("%s", SNEQD->SRXMatrix->ErrMsg);
      }
     int NX = SNEQD->NX = SNEQD->SRXMatrix->NR;
     SNEQD->NumSRQs = NT*NS*NX*NUMSRFLUX;
     SNEQD->SRFMatrix = std::make_unique<HMatrix>(NX, NUMSRFLUX);
   };

  /*--------------------------------------------------------------*/
  /*- allocate arrays of matrix subblocks that allow us to reuse -*/
  /*- chunks of the BEM matrices for multiple geometrical        -*/
  /*- transformations.                                           -*/
  /*--------------------------------------------------------------*/
  SNEQD->TExt.resize(NS);
  SNEQD->TInt.resize(NS);
  SNEQD->TExtStorage.clear();
  SNEQD->TIntStorage.clear();
  SNEQD->U.resize((NS*(NS-1))/2);
  if (G->LBasis)
   SNEQD->ULower.resize((NS*(NS-1))/2);
  Log("Before T, U blocks: mem=%3.1f GB",GetMemoryUsage()/1.0e9);
  for(int nb=0, ns=0; ns<NS; ns++)
   { 
     int NBF=G->Surfaces[ns]->NumBFs;

     if (G->Mate[ns]==-1)
      { SNEQD->TExtStorage.push_back(std::make_unique<HMatrix>(NBF, NBF, LHM_COMPLEX));
        SNEQD->TExt[ns]  = SNEQD->TExtStorage.back().get();
        SNEQD->TIntStorage.push_back(std::make_unique<HMatrix>(NBF, NBF, LHM_COMPLEX));
        SNEQD->TInt[ns]  = SNEQD->TIntStorage.back().get();
      }
     else
      { SNEQD->TExt[ns] = SNEQD->TExt[ G->Mate[ns] ];
        SNEQD->TInt[ns] = SNEQD->TInt[ G->Mate[ns] ];
      };

     for(int nsp=ns+1; nsp<G->NumSurfaces; nsp++, nb++)
      { int NBFp=G->Surfaces[nsp]->NumBFs;
        SNEQD->U[nb] = std::make_unique<HMatrix>(NBF, NBFp, LHM_COMPLEX);
        if (G->LBasis)
         SNEQD->ULower[nb] = std::make_unique<HMatrix>(NBFp, NBF, LHM_COMPLEX);
      };
   };
  Log("After T, U blocks: mem=%3.1f GB",GetMemoryUsage()/1.0e9);

  /*--------------------------------------------------------------*/
  /*- allocate BEM matrix and dressed Rytov matrix ---------------*/
  /*--------------------------------------------------------------*/
  SNEQD->M        = std::make_unique<HMatrix>(G->TotalBFs, G->TotalBFs, LHM_COMPLEX );
  SNEQD->DRMatrix = std::make_unique<HMatrix>(G->TotalBFs, G->TotalBFs, LHM_COMPLEX );
  Log("After W, Rytov: mem=%3.1f GB",GetMemoryUsage()/1.0e9);

  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
  if (SNEQD->NumSRQs>0)
   { WriteSRFluxFilePreamble(SNEQD.get(), SNEQD->FileBase, IncludeKBlochMain, false);
     if (SNEQD->DoBZIntegration)
      WriteSRFluxFilePreamble(SNEQD.get(), SNEQD->FileBase, true, true);
   };

  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
  if( NS > (NR-1) ) 
   { SNEQD->PFTByRegion = std::make_unique<HMatrix>(NR, NUMPFT);
     SNEQD->RegionRegionPFT.resize(SNEQD->PFTMethods.size());
     for(size_t npm=0; npm<SNEQD->PFTMethods.size(); npm++)
      { SNEQD->RegionRegionPFT[npm]=std::make_unique<HMatrix>( (NR+1)*(NR+1), NUMPFT);
        WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->PFTMethods[npm].FileName,
                                true, IncludeKBlochMain, false);
        if (SNEQD->DoBZIntegration)
         WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->PFTMethods[npm].FileName,
                                 true, true, true);
      };
   };

  Log("After CreateSNEQData: mem=%3.1f GB",GetMemoryUsage()/1.0e9);
  return SNEQD;

}
