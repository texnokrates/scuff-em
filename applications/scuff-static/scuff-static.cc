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
 * scuff-static.cc   -- a standalone code within the scuff-EM suite for 
 *                   -- solving electrostatics problems 
 *
 * homer reid        -- 10/2006 -- 5/2013
 *
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdarg.h>
#include <string.h>

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <ScuffCLI.h>
#include "scuff-static.h"

using namespace scuff;

/***************************************************************/
/***************************************************************/
/***************************************************************/
#define MAXEPF   10    // max number of evaluation-point files
#define MAXFVM   10    // max number of field-visualization meshes
#define MAXCACHE 10    // max number of cache files for preload

#define MAX_MONOPOLES 10
#define MAX_DIPOLES 10

/***************************************************************/
/* Attempt to read or write the solution vector for a BEM      */
/* electrostatics problem to/from an HDF5 binary data file.    */
/***************************************************************/
#define FILEOP_READ  0
#define FILEOP_WRITE 1
bool FileOp(int Op, HVector *Sigma, const char *SolutionFile, const char *SolutionName, const char *TransformLabel)
{  
  Log("Attempting to %s solution: file %s ",
       Op==FILEOP_READ ? "read" : "write", SolutionFile);

  char DataSetName[1000];
  if(TransformLabel)
   snprintf(DataSetName,1000,"%s_%s",SolutionName,TransformLabel);
  else
   snprintf(DataSetName,1000,"%s",SolutionName);
  
  switch(Op)
   { 
     case FILEOP_READ:
      Sigma->ImportFromHDF5(SolutionFile,DataSetName);
      break;

     case FILEOP_WRITE:
      Sigma->ExportToHDF5(SolutionFile,DataSetName);
      break;
   };

  if (Sigma->ErrMsg)
   { Log("failed! %s",Sigma->ErrMsg);
     free(Sigma->ErrMsg);
     return false;
   }
  Log("success!");
  return true;
}

/***************************************************************/
/* FNV-1a content hashing for BEM-matrix cache fingerprints.   */
/* The fingerprint captures everything the electrostatics BEM  */
/* matrix depends on: the geometry file (mesh references,      */
/* material definitions, labels), the contents of the mesh     */
/* files themselves, the surrounding regions' eps at Omega=0   */
/* (the only material data entering the static assembly), and  */
/* the substrate file when one is in play (its contributions   */
/* are added directly to the BEM matrix).                      */
/***************************************************************/
constexpr uint64_t FNV1a_Offset = 14695981039346656037ULL;
constexpr uint64_t FNV1a_Prime  = 1099511628211ULL;

uint64_t FingerprintFNV1a(uint64_t Hash, const void *Data, size_t Len)
{
  const auto *Bytes = static_cast<const unsigned char *>(Data);
  for(size_t n=0; n<Len; ++n)
   { Hash ^= Bytes[n];
     Hash *= FNV1a_Prime;
   };
  return Hash;
}

bool FingerprintHashFile(uint64_t &Hash, const char *FileName)
{
  std::ifstream File(FileName, std::ios::binary);
  if (!File)
   return false;
  std::string Contents{std::istreambuf_iterator<char>(File),
                       std::istreambuf_iterator<char>()};
  Hash = FingerprintFNV1a(Hash, Contents.data(), Contents.size());
  return true;
}

uint64_t FingerprintHashFileOrExit(const char *FileName, const char *What)
{
  uint64_t Hash = FNV1a_Offset;
  if (!FingerprintHashFile(Hash, FileName))
   ErrExit("could not open file %s (%s)", FileName, What);
  return Hash;
}

// full path of a surface's mesh file, replicating ParseMeshFile()'s
// resolution (cwd first, then the MESH_PATH directory it was found in)
std::string FingerprintMeshFullPath(RWGSurface *S)
{
  std::error_code FsEc;
  if (std::filesystem::exists(S->MeshFileName, FsEc) || S->MeshFileDir==nullptr
      || S->MeshFileDir[0]=='\0')
   return std::string(S->MeshFileName);
  return std::string(S->MeshFileDir) + "/" + S->MeshFileName;
}

std::string ComputeMatrixFingerprint(StaticSolver *SS, const char *GeoFile,
                                     const char *SubstrateFile)
{
  RWGGeometry *G=SS->G;

  std::string Fingerprint{"scuff-static BEM-matrix cache v1"};
  auto AddItem = [&Fingerprint](const std::string &Label, uint64_t Hash)
   { char Entry[700];
     snprintf(Entry, sizeof(Entry), " | %s=%016llx", Label.c_str(),
              static_cast<unsigned long long>(Hash));
     Fingerprint += Entry;
   };

  AddItem(std::string("geofile ") + GeoFile,
          FingerprintHashFileOrExit(GeoFile, "geometry file"));
  for(int ns=0; ns<G->NumSurfaces; ns++)
   { RWGSurface *S=G->Surfaces[ns];
     std::string MeshPath=FingerprintMeshFullPath(S);
     AddItem(std::string("mesh[") + (S->Label ? S->Label : "(unnamed)") + "] " + MeshPath,
             FingerprintHashFileOrExit(MeshPath.c_str(), "mesh file"));
   };
  for(int nr=0; nr<G->NumRegions; nr++)
   { cdouble Eps = G->RegionMPs[nr]->GetEps(0.0);
     AddItem(std::string("eps[")
             + (G->RegionLabels[nr] ? G->RegionLabels[nr] : "(unnamed)") + "]",
             FingerprintFNV1a(FNV1a_Offset, &Eps, sizeof(Eps)));
   };
  if (SubstrateFile && SubstrateFile[0])
   AddItem(std::string("substrate ") + SubstrateFile,
           FingerprintHashFileOrExit(SubstrateFile, "substrate file"));
  AddItem("nbf", static_cast<uint64_t>(G->TotalPanels));

  return Fingerprint;
}

/***************************************************************/
/* dataset names within the BEM-matrix cache file: the matrix  */
/* dataset (with its _ipiv partner, written by                 */
/* HMatrix::ExportToHDF5) and the _Fingerprint metadata        */
/* dataset. Per-transform datasets carry the transformation    */
/* tag as a suffix, mirroring the --solutionfile convention.   */
/***************************************************************/
void GetMatrixDataSetName(const char *TransformLabel, char *DataSetName, size_t Size)
{
  if (TransformLabel)
   snprintf(DataSetName, Size, "BEMMatrix_%s", TransformLabel);
  else
   snprintf(DataSetName, Size, "BEMMatrix");
}

bool LoadBEMMatrixFromCache(StaticSolver *SS, HMatrix **pM, const char *CacheFile,
                            const char *Fingerprint, const char *TransformLabel)
{
  char DataSetName[1000], FingerprintName[1020];
  GetMatrixDataSetName(TransformLabel, DataSetName, sizeof(DataSetName));

  if (!*pM)
   *pM=SS->AllocateBEMMatrix().release();

  HMatrix *M = *pM;
  M->ImportFromHDF5(CacheFile, DataSetName);
  if (M->ErrMsg)
   ErrExit("--LoadMatrix: file %s, dataset %s: %s", CacheFile, DataSetName, M->ErrMsg);

  snprintf(FingerprintName, sizeof(FingerprintName), "%s_Fingerprint", DataSetName);
  char *SavedFingerprint=nullptr;
  if (!HMatrix::ReadHDF5StringDataset(CacheFile, FingerprintName, &SavedFingerprint))
   ErrExit("--LoadMatrix: file %s: dataset %s missing or unreadable "
           "(matrix cache files are produced by --SaveMatrix)", CacheFile, FingerprintName);
  if (strcmp(SavedFingerprint, Fingerprint)!=0)
   ErrExit("--LoadMatrix: geometry/material mismatch for dataset %s in file %s:\n"
           "  saved:   %s\n"
           "  current: %s\n"
           "  (the cached matrix was computed for a different geometry, mesh file, "
           "material, or substrate; re-run with --SaveMatrix to regenerate it)",
           DataSetName, CacheFile, SavedFingerprint, Fingerprint);
  free(SavedFingerprint); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory) -- ReadHDF5StringDataset returns a mallocEC-allocated string

  Log("Loaded BEM matrix (dataset %s) from file %s", DataSetName, CacheFile);
  return true;
}

void SaveBEMMatrixToCache(HMatrix *M, void *HDC, const char *CacheFile,
                          const char *Fingerprint, const char *TransformLabel)
{
  char DataSetName[1000], FingerprintName[1020];
  GetMatrixDataSetName(TransformLabel, DataSetName, sizeof(DataSetName));

  M->ExportToHDF5(HDC, DataSetName);
  snprintf(FingerprintName, sizeof(FingerprintName), "%s_Fingerprint", DataSetName);
  if (!HMatrix::WriteHDF5StringDataset(HDC, FingerprintName, Fingerprint))
   ErrExit("error writing dataset %s to file %s", FingerprintName, CacheFile);
  Log("Saved factorized BEM matrix to file %s (dataset %s)", CacheFile, DataSetName);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
int main(int argc, char *argv[])
{
  InstallHRSignalHandler();
  InitializeLog(argv[0]);

  /***************************************************************/
  /* process options *********************************************/
  /***************************************************************/
  std::string GeoFile;
  std::string SubstrateFile;
  std::string TransFile;
  std::string PotFile;
  std::string ConstField;
  std::vector<double> Monopoles;   // 4 values per occurrence
  std::vector<double> Dipoles;     // 6 values per occurrence
  std::string PhiExt;
  std::string ExcitationFile;
  std::vector<std::string> EPFiles;
  std::string FileBase;
  std::string PolFile;
  std::string CapFile;
  std::string PlotFile;
  std::string CMatrixFile;
  std::string CMatrixHDF5File;
  int lMax          = 2;
  std::vector<std::string> FVMeshes, FVMeshTransFiles;
  bool SeparateOutputFiles = false;
  std::string SolutionFile;
  std::string SolutionName;
  std::string SaveMatrix;
  std::string LoadMatrix;
  bool DisableEquivalentPairs = false;

  CLI::App App{"solve electrostatics problems"};
  App.option_defaults()->ignore_case();

  App.add_option("--geometry", GeoFile, "geometry file")
     ->required()
     ->take_last();
  App.add_option("--substrate", SubstrateFile, "substrate file")->take_last();
  App.add_option("--transfile", TransFile, "list of geometry transformations")->take_last();

  App.add_option("--potentialfile", PotFile, "list of conductor potentials")->take_last();
  App.add_option("--constfield", ConstField,
                 "direction of constant unit-strength E field (x,y,z)")->take_last();
  App.add_option("--monopole", Monopoles,
                 "(x0,y0,z0,Q) for point-source excitation")
     ->type_size(4)
     ->expected(1, MAX_MONOPOLES);
  App.add_option("--dipole", Dipoles,
                 "(x0,y0,z0,px,py,pz) for point-dipole excitation")
     ->type_size(6)
     ->expected(1, MAX_DIPOLES);
  App.add_option("--phiext", PhiExt, "user-specified external potential")->take_last();
  App.add_option("--excitationfile", ExcitationFile, "list of excitations")->take_last();

  App.add_option("--EPFile", EPFiles, "list of evaluation points")
     ->expected(1, MAXEPF);
  App.add_option("--FileBase", FileBase, "base name for field output files")->take_last();
  App.add_option("--polfile", PolFile, "polarizability output file")->take_last();
  App.add_option("--capfile", CapFile, "capacitance-matrix output file")->take_last();
  App.add_option("--plotfile", PlotFile,
                 "surface-charge visualization output file")->take_last();
  App.add_option("--cmatrixfile", CMatrixFile, "C-matrix text output file")->take_last();
  App.add_option("--cmatrixhdf5file", CMatrixHDF5File, "C-matrix HDF5 output file")->take_last();
  App.add_option("--lMax", lMax,
                 "maximum l-value of spherical harmonic in C-matrix")->take_last();
  App.add_option("--FVMesh", FVMeshes, "field visualization mesh")
     ->expected(1, MAXFVM);
  App.add_option("--FVMeshTransFile", FVMeshTransFiles,
                 "list of geometrical transformations for FVMesh")
     ->expected(1, MAXFVM);
  App.add_flag("--SeparateOutputFiles", SeparateOutputFiles,
               "write separate output files for each transformation and excitation");

  App.add_option("--solutionfile", SolutionFile,
                 "name of HDF5 file for solution input/output")->take_last();
  App.add_option("--solutionname", SolutionName,
                 "name of dataset within HDF5 file")->take_last();
  App.add_option("--SaveMatrix", SaveMatrix,
                 "save the factorized BEM matrix to an HDF5 file "
                 "(regenerable via --LoadMatrix)")->take_last();
  App.add_option("--LoadMatrix", LoadMatrix,
                 "preload the factorized BEM matrix from an HDF5 file "
                 "written by a previous --SaveMatrix run")->take_last();
  App.add_flag("--DisableEquivalentPairs", DisableEquivalentPairs,
               "do not identify equivalent surface pairs");

  if (auto Status=scuff::cli::Parse(App,argc,argv))
   return *Status;

  bool lMaxWasSpecified = App.get_option("--lMax")->count() > 0;

  /*******************************************************************/
  /*******************************************************************/
  /*******************************************************************/
  if (lMaxWasSpecified && (CMatrixFile.empty() && CMatrixHDF5File.empty()) )
   ErrExit("--lMax option can only be used with --CMatrixFile or --CMatrixHDF5File");

  if (!SaveMatrix.empty() && !LoadMatrix.empty())
   ErrExit("--SaveMatrix and --LoadMatrix may not both be specified");

  /*******************************************************************/
  /* sanity checks on input arguments.                               */
  /* Type-1 calculations (polarizability, capacitance, C-matrix) do  */
  /*  not accept excitation specifications.                          */
  /* Type-2 calculations (fields, field visualization, surface-charge*/
  /*  visualization) require excitation specifications.              */
  /*******************************************************************/
  bool HaveType1Outputs = ( !PolFile.empty() || !CapFile.empty()
                            || !CMatrixFile.empty() || !CMatrixHDF5File.empty() );
  bool HaveType2Outputs = ( EPFiles.size()>0 || FVMeshes.size()>0 || !PlotFile.empty() );
  bool HaveType2Inputs  = (    !ExcitationFile.empty() || !PotFile.empty()
                            || !ConstField.empty()
                            || Monopoles.size()>0    || Dipoles.size()>0
                            || !PhiExt.empty()
                          );

  if ( !HaveType1Outputs && !HaveType2Outputs )
   { CLI::ValidationError Error("scuff-static",
        "you have not selected any type of calculation");
     App.exit(Error);
     return 1;
   };
  if (HaveType1Outputs && HaveType2Outputs)
   ErrExit("{--EPFile,--FVMesh{ may not be used with {--polfilebase, --capfilebase}");
  if (HaveType1Outputs && HaveType2Inputs)
   ErrExit("potential/field specifications may not be used with {--polfilebase, --capfilebase}");
  if (HaveType2Outputs && !HaveType2Inputs)
   ErrExit("you have not specified any external potential or field");
  if (HaveType1Outputs && !SolutionFile.empty())
   ErrExit("--SolutionFile may not be used with {--polfilebase, --capfilebase}");

  if ( !SolutionFile.empty() && SolutionName.empty() )
   SolutionName = "DEFAULT";

  if (FileBase.empty())
   FileBase=GetFileBase(GeoFile.c_str());

  std::vector<const char *> EPFilePtrs;
  EPFilePtrs.reserve(EPFiles.size());
  for(const std::string &EPFile : EPFiles)
   EPFilePtrs.push_back(EPFile.c_str());

  /*******************************************************************/
  /* create the ScuffStaticGeometry **********************************/
  /*******************************************************************/
  std::unique_ptr<StaticSolver> SS(
    new StaticSolver(GeoFile.c_str(), SubstrateFile.empty() ? nullptr : SubstrateFile.c_str()));
  SS->SeparateOutputFiles = SeparateOutputFiles;

  HMatrix *M      = nullptr;   // owned by ReassembleBEMMatrix's realloc-in-place contract
  std::unique_ptr<HVector> Sigma(SS->AllocateRHSVector());
  RWGGeometry *G  = SS->G;

  /*******************************************************************/
  /* BEM-matrix cache: fingerprint the geometry/material/substrate   */
  /* configuration and open the cache file for saving                */
  /*******************************************************************/
  std::string MatrixFingerprint;
  void *MatrixHDC = nullptr;
  if (!SaveMatrix.empty() || !LoadMatrix.empty())
   MatrixFingerprint=ComputeMatrixFingerprint(SS.get(), GeoFile.c_str(),
                                              SubstrateFile.empty() ? nullptr : SubstrateFile.c_str());
  if (!SaveMatrix.empty())
   { MatrixHDC=HMatrix::OpenHDF5Context(SaveMatrix.c_str());
     if (!MatrixHDC)
      ErrExit("could not create file %s", SaveMatrix.c_str());
   }

  /*******************************************************************/
  /* read in information about excitations ***************************/
  /*******************************************************************/
  StaticExcitation **SEList=nullptr;
  int NumExcitations=0;
  if (!ExcitationFile.empty())
   {
     SEList = ReadExcitationFile(SS.get(), ExcitationFile.c_str(), &NumExcitations);
   };
  if ( !PotFile.empty() || !ConstField.empty()
       || Monopoles.size()>0 || Dipoles.size()>0 || !PhiExt.empty() )
   {
     if (!ExcitationFile.empty())
      ErrExit("--ExcitationFile is incompatible with [--PotFile | --ConstField | --Monopole | --Dipole | --PhiExt]");
     SEList = CreateSimpleSEList(G, PotFile.empty() ? nullptr : PotFile.c_str(),
                                 ConstField.empty() ? nullptr : ConstField.c_str(),
                                 static_cast<int>(Monopoles.size())/4, Monopoles.data(),
                                 static_cast<int>(Dipoles.size())/6, Dipoles.data(),
                                 PhiExt.empty() ? nullptr : PhiExt.c_str());
     NumExcitations=1;
   };

  /****************************************************************/
  /*- read the transformation file if one was specified and check */
  /*- that it plays well with the specified geometry file.        */
  /*- note if TransFile==0 then this code snippet still works; in */
  /*- this case the list of GTComplices is initialized to contain */
  /*- a single empty GTComplex and the check automatically passes.*/
  /****************************************************************/
  GTCList GTCs=ReadTransFile(TransFile.empty() ? nullptr : TransFile.c_str());
  int NT = GTCs.size();
  char *ErrMsg=G->CheckGTCList(GTCs);
  if (ErrMsg)
   ErrExit("file %s: %s",TransFile.c_str(),ErrMsg);

  /*******************************************************************/
  /* if we have more than one geometrical transformation,            */
  /* allocate storage for BEM matrix blocks                          */
  /* 20170619 just do this by default now that we have equivalent-   */
  /*  pair detection                                                 */
  /*******************************************************************/
  //BMAccelerator *BMA = (NT==1) ? 0 : CreateBMAccelerator(SS);
  // TODO figure out interaction between transfiles and equivalent pairs
  if (NT>1) DisableEquivalentPairs=true;
  auto BMA = CreateBMAccelerator(SS.get(), GTCs, !DisableEquivalentPairs);

  /*******************************************************************/
  /* loop over transformations.                                      */
  /* if no --TransFile was specified, this loop iterates just once,  */
  /* for the 'default' (identity) transformation.                    */
  /*******************************************************************/
  for(int nt=0; nt<NT; nt++)
  {
     if (!TransFile.empty())
      { G->Transform(GTCs[nt].get());
        free(SS->TransformLabel); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
        SS->TransformLabel=strdup(GTCs[nt]->Tag);
        Log("Working at transformation %s...",GTCs[nt]->Tag);
      }

     /*******************************************************************/
     /*******************************************************************/
     /*******************************************************************/
     bool HaveSolution=false;
     if (!SolutionFile.empty())
      HaveSolution=FileOp(FILEOP_READ, Sigma.get(), SolutionFile.c_str(),
                          SolutionName.c_str(), SS->TransformLabel);

     /*******************************************************************/
     /* load or assemble+save the factorized BEM matrix                 */
     /*******************************************************************/
     bool HaveCachedMatrix=false;
     if (!HaveSolution && !LoadMatrix.empty())
      HaveCachedMatrix=LoadBEMMatrixFromCache(SS.get(), &M, LoadMatrix.c_str(),
                                              MatrixFingerprint.c_str(),
                                              SS->TransformLabel);

     if (!HaveSolution && !HaveCachedMatrix)
      { ReassembleBEMMatrix(SS.get(), &M, BMA.get(), nt);
        if (MatrixHDC)
         SaveBEMMatrixToCache(M, MatrixHDC, SaveMatrix.c_str(),
                              MatrixFingerprint.c_str(), SS->TransformLabel);
      }

     /*******************************************************************/
     /* now switch off depending on the type of calculation the user    */
     /* requested. The first three options below do not require         */
     /* user-specified external fields.                                 */
     /*******************************************************************/
     if (!PolFile.empty())
      WritePolarizabilities(SS.get(), M, Sigma.get(), PolFile.c_str());
     if (!CapFile.empty())
      WriteCapacitanceMatrix(SS.get(), M, Sigma.get(), CapFile.c_str());
     if (!CMatrixFile.empty() || !CMatrixHDF5File.empty())
      WriteCMatrix(SS.get(), M, Sigma.get(), lMax, CMatrixFile.c_str(),
                   CMatrixHDF5File.empty() ? nullptr : CMatrixHDF5File.c_str());

     /******************************************************************/
     /* The remaining options do require user-specified external       */
     /* fields unless the user supplied a precomputed solution vector. */
     /******************************************************************/
     for(int n=0; n<NumExcitations; n++)
      {
        StaticExcitation *SE = SEList[n];
        SS->ExcitationLabel = SE->Label;
        Log("Handling excitation %s",SE->Label ? SE->Label : "(default)");
        if (!HaveSolution)
         {
           SS->AssembleRHSVector(SE, *Sigma);
           M->LUSolve(Sigma.get());
           if (!SolutionFile.empty())
            FileOp(FILEOP_WRITE, Sigma.get(), SolutionFile.c_str(),
                   SolutionName.c_str(), SS->TransformLabel);
         };

        if (!PlotFile.empty())
         SS->PlotChargeDensity(Sigma.get(), PlotFile.c_str());

        if (EPFilePtrs.size()>0 || !PlotFile.empty() )
         WriteFields(SS.get(), Sigma.get(), SE, EPFilePtrs.data(),
                     static_cast<int>(EPFilePtrs.size()), FileBase.c_str());

        for(size_t nfm=0; nfm<FVMeshes.size(); nfm++)
         SS->VisualizeFields(Sigma.get(), FVMeshes[nfm].c_str(), FileBase.c_str(), SE,
                             FVMeshTransFiles.size() ? FVMeshTransFiles[nfm].c_str() : nullptr);
      };

     /*******************************************************************/
     /*******************************************************************/
     /*******************************************************************/
     G->UnTransform();

   }; // for(int nt=0; nt<NT; nt++)

  /*******************************************************************/
  /*******************************************************************/
  /*******************************************************************/
  if (MatrixHDC)
   HMatrix::CloseHDF5Context(MatrixHDC);
  delete M; // NOLINT(cppcoreguidelines-owning-memory) -- M's realloc-in-place ownership is documented at its declaration
  printf("Thank you for your support.\n");

}
