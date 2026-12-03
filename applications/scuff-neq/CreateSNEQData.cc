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

#include "scuff-neq.h"

#define MAXSTR 1000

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
void WriteSIFluxFilePreamble(const SNEQData *SNEQD, const char *FileName,
                             bool ByRegion=false, bool IncludeKBloch=true,
                             bool ByOmegakBloch=false)
{
  const char *Suffix = ByOmegakBloch ? (ByRegion ? ".byRegion.byOmegakBloch" : ".byOmegakBloch")
                                     : (ByRegion ? ".byRegion" : "");
  FILE *f = vfopen("%s%s", "a", FileName, Suffix); // NOLINT(cppcoreguidelines-owning-memory)
  fprintf(f,"\n");
  fprintf(f,"# scuff-neq " VERSIONSTRING " run on ");
  fprintf(f,"%s (%s)\n",GetHostName(),GetTimeString());
  fprintf(f,"# data file columns: \n");
  fprintf(f,"# 1 transform tag\n");
  fprintf(f,"# 2 omega \n");
  int nq=3;
  int LDim = (IncludeKBloch && SNEQD->G->LBasis) ? SNEQD->G->LBasis->NC : 0;
  if (LDim>=1)
   fprintf(f,"# %i kBloch_x \n",nq++);
  if (LDim>=2)
   fprintf(f,"# %i kBloch_y \n",nq++);
  if (ByRegion)
   fprintf(f,"# %i (sourceRegion,destRegion) \n",nq++);
  else
   fprintf(f,"# %i (sourceSurface,destSurface) \n",nq++);
  for(int nPFT=0; nPFT<NUMPFT; nPFT++)
   fprintf(f,"# %i %s flux spectral density\n",
  nq++,QuantityNames[nPFT]);

  fclose(f); // NOLINT(cppcoreguidelines-owning-memory)
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void WriteSRFluxFilePreamble(const SNEQData *SNEQD, const char *FileBase,
                             bool IncludeKBloch, bool ByOmegakBloch=false)
{
  const char *Suffix = ByOmegakBloch ? ".SRFlux.byOmegakBloch" : ".SRFlux";
  FILE *f = vfopen("%s%s", "a", FileBase, Suffix); // NOLINT(cppcoreguidelines-owning-memory)
  fprintf(f,"\n");
  fprintf(f,"# scuff-neq " VERSIONSTRING " run on %s (%s)\n",GetHostName(),GetTimeString());
  fprintf(f,"# data file columns: \n");
  fprintf(f,"# 1 transform tag\n");
  fprintf(f,"# 2 omega \n");
  int nq=3;
  int LDim = (IncludeKBloch && SNEQD->G->LBasis) ? SNEQD->G->LBasis->NC : 0;
  if (LDim>=1)
   fprintf(f,"# %i kBloch_x \n",nq++);
  if (LDim==2)
   fprintf(f,"# %i kBloch_y \n",nq++);
  fprintf(f,"# %i, %i, %i x,y,z (coordinates of eval point)\n",nq,nq+1,nq+2);
  nq+=3;
  fprintf(f,"# %i sourceObject \n",nq++);
  fprintf(f,"# %2i %2i %2i Px,    Py,    Pz  \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f,"# %2i %2i %2i Txx,   Txy,   Txz \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f,"# %2i %2i %2i Tyx,   Tyy,   Tyz \n",nq,nq+1,nq+2); nq+=3;
  fprintf(f,"# %2i %2i %2i Tzx,   Tzy,   Tzz \n",nq,nq+1,nq+2); nq+=3;
  fclose(f); // NOLINT(cppcoreguidelines-owning-memory)
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
std::unique_ptr<SNEQData> CreateSNEQData(const char *GeoFile, const char *TransFile,
                                         const int *PFTMethodsIn, int NumPFTMethodsIn,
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
  RWGGeometry *G = new RWGGeometry(GeoFile); // NOLINT(cppcoreguidelines-owning-memory)
  SNEQD->G = G;
  SNEQD->DoBZIntegration = (G->LBasis != nullptr) && DoBZIntegration;
  bool IncludeKBlochMain = (G->LBasis != nullptr) && !SNEQD->DoBZIntegration;

  if (pFileBase)
   SNEQD->FileBase = strdup(pFileBase);
  else
   SNEQD->FileBase = strdup(GetFileBase(G->GeoFileName));

  /*--------------------------------------------------------------*/
  /*- default PFT method if none requested: EMTPFT for compact    */
  /*- geometries, OPFT for periodic geometries (EMTPFT uses the   */
  /*- free-space kernel and does not support LATTICE geometries). */
  /*--------------------------------------------------------------*/
  int LocalPFTMethods[MAXPFTMETHODS];
  int NumPFTMethods = NumPFTMethodsIn;
  for (int npm = 0; npm < NumPFTMethods; npm++)
   LocalPFTMethods[npm] = PFTMethodsIn[npm];
  if (NumPFTMethods == 0 && EPFile == nullptr)
   { if (G->LDim > 0)
      { LocalPFTMethods[NumPFTMethods++] = SCUFF_PFT_OVERLAP;
        Log("Periodic geometry: defaulting to --OPFT (EMTPFT is not supported for LATTICE geometries).");
      }
     else
      LocalPFTMethods[NumPFTMethods++] = SCUFF_PFT_EMT;
   }
  if (G->LDim > 0)
   for (int npm = 0; npm < NumPFTMethods; npm++)
    if (LocalPFTMethods[npm] == SCUFF_PFT_EMT)
     ErrExit("--EMTPFT is not supported for periodic (LATTICE) geometries; use --OPFT or --DSIPFT");
  const int *PFTMethods = LocalPFTMethods;

  /*--------------------------------------------------------------*/
  /*- read the transformation file if one was specified and check */
  /*- that it plays well with the specified geometry file.        */
  /*- note if TransFile==0 then this code snippet still works; in */
  /*- this case the list of GTComplices is initialized to contain */
  /*- a single empty GTComplex and the check automatically passes.*/
  /*--------------------------------------------------------------*/
  SNEQD->GTCs=ReadTransFile(TransFile);
  SNEQD->NumTransformations = SNEQD->GTCs.size();
  char *ErrMsg=G->CheckGTCList(SNEQD->GTCs);
  if (ErrMsg)
   ErrExit("file %s: %s",TransFile,ErrMsg);
  if (SNEQD->NumTransformations==1 && !strcmp(SNEQD->GTCs[0]->Tag,"DEFAULT"))
   sprintf(SNEQD->GTCs[0]->Tag,"0.0");

  /*--------------------------------------------------------------*/
  /*- figure out which PFT methods were requested and write       */
  /*- SIFlux file preambles                                       */
  /*--------------------------------------------------------------*/
  SNEQD->PFTMatrix = std::make_unique<HMatrix>(G->NumSurfaces, NUMPFT);
  InitPFTOptions( &(SNEQD->PFTOpts) );
  SNEQD->NumPFTMethods = NumPFTMethods;
  for(int npm=0; npm<NumPFTMethods; npm++)
   { 
     SNEQD->PFTMethods[npm] = PFTMethods[npm];

     char PFTName[20];
     if (PFTMethods[npm] == -SCUFF_PFT_DSI)
      { SNEQD->PFTMethods[npm] = SCUFF_PFT_DSI;
        snprintf(PFTName,20,"DSIMesh");
      }
     else if (PFTMethods[npm]>20)
      { SNEQD->PFTMethods[npm]=SCUFF_PFT_DSI;
        snprintf(PFTName,20,"DSI%i",PFTMethods[npm]);
      }
     else if (PFTMethods[npm]==SCUFF_PFT_OVERLAP)
      sprintf(PFTName,"OPFT");
     else if (PFTMethods[npm]==SCUFF_PFT_EMT_EXTERIOR)
      sprintf(PFTName,"EMTPFT");

     SNEQD->SIFluxFileNames[npm]
      = vstrdup("%s.SIFlux.%s",SNEQD->FileBase,PFTName);
     WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->SIFluxFileNames[npm],
                             false, IncludeKBlochMain, false);
     if (SNEQD->DoBZIntegration)
      WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->SIFluxFileNames[npm],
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
  if (EPFile)
   { 
     // if the EPFile has extension .msh, attempt to
     // read it in as a GMSH msh and take the vertices as
     // the eval-point coordinates
     if(!strcasecmp(GetFileExtension(EPFile),"msh"))
      { RWGSurface *S=new RWGSurface(EPFile);
        if(S->ErrMsg) ErrExit(S->ErrMsg);
        SNEQD->SRXMatrix = std::make_unique<HMatrix>(S->NumVertices, 3);
        for(int nv=0; nv<S->NumVertices; nv++)
         SNEQD->SRXMatrix->SetEntriesD(nv,"0:2",S->Vertices + 3*nv);
        Log("Read %i SR eval points from mesh %s",S->NumVertices,EPFile);
        delete S;
      }
     else
      {
        SNEQD->SRXMatrix = std::make_unique<HMatrix>(EPFile);
        if (SNEQD->SRXMatrix->ErrMsg)
         ErrExit(SNEQD->SRXMatrix->ErrMsg); 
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
     SNEQD->RegionRegionPFT.resize(NumPFTMethods);
     for(int npm=0; npm<NumPFTMethods; npm++)
      { SNEQD->RegionRegionPFT[npm]=std::make_unique<HMatrix>( (NR+1)*(NR+1), NUMPFT);
        WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->SIFluxFileNames[npm],
                                true, IncludeKBlochMain, false);
        if (SNEQD->DoBZIntegration)
         WriteSIFluxFilePreamble(SNEQD.get(), SNEQD->SIFluxFileNames[npm],
                                 true, true, true);
      };
   };

  Log("After CreateSNEQData: mem=%3.1f GB",GetMemoryUsage()/1.0e9);
  return SNEQD;

}
