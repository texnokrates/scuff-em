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
 * scuff-rf.cc   -- scuff-EM module for modeling of RF and microwave
 *               -- structures
 * 
 * homer reid    -- 9/2011
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <cerrno>
#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>
#include <libIncField.h>

#include <memory>
#include <string>
#include <vector>

#include <ScuffCLI.h>
#include "RWGPorts.h"
#include "SubstrateMode.h"

#define FREQ2OMEGA (2.0*M_PI/300.0)
#define II cdouble(0.0,1.0)

/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/
extern int WriteLogFile;
/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/

using namespace scuff;

namespace {
using UniqueFile = std::unique_ptr<FILE, int (*)(FILE *)>;
} // namespace

#define MAXFREQ  10    // max number of frequencies
#define MAXCACHE 10    // max number of cache files for preload
#define MAXSTR   1000
#define MAXEPF   10    // max number of field visualization files
#define MAXFVM   10    // max number of field visualization meshes

/***************************************************************/
/***************************************************************/
/***************************************************************/
void ProcessEPFile(RWGGeometry *G, HVector *KN, cdouble Omega,
                   const std::vector<RWGPort> &Ports,
                   const std::vector<cdouble> &PortCurrents,
                   const char *EPFile, const char *FileBase);

void ProcessFVMesh(RWGGeometry *G, HVector *KN, cdouble Omega,
                   const std::vector<RWGPort> &Ports,
                   const std::vector<cdouble> &PortCurrents,
                   const char *FVMesh, const char *FileBase);

/***************************************************************/
/***************************************************************/
/***************************************************************/
void HVConcat(HVector *V1, HVector *V2)
{
  if ( V1==nullptr || V2==nullptr || V2->N==0 ) return;

  int NewN=V1->N + V2->N;
  void *NewDV=realloc(V1->DV, static_cast<size_t>(NewN)*sizeof(double)); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  if (NewDV==nullptr)
   ErrExit("%s:%i: realloc failed", __FILE__, __LINE__);
  V1->DV=static_cast<double *>(NewDV);
  memcpy(V1->DV + V1->N, V2->DV, static_cast<size_t>(V2->N)*sizeof(double));
  V1->N=NewN;

}

/***************************************************************/
/* main function   *********************************************/
/***************************************************************/  
int main(int argc, char *argv[])
{
  /***************************************************************/
  /** process command-line arguments *****************************/
  /***************************************************************/
  std::string GeoFile;
  std::string PortFile;
  std::string SubstrateFile;
  std::string PCFile;
  std::vector<std::string> EPFiles;
  std::vector<std::string> FVMeshes;
  bool PlotPorts=false;
  bool ZParameters=false;
  bool SParameters=false;
  bool Moments=false;
  std::vector<double> FrequencyValues;
  double MinFreq=0.0;
  double MaxFreq=0.0;
  int NumFreqsOpt=0;
  bool LogFreq=false;
  std::string FreqFile;
  std::string Cache, WriteCache;
  std::vector<std::string> ReadCache;
  std::string FileBase;
  bool WriteLogFileOpt=false;

  CLI::App App{"RF port analysis for scuff-EM geometries"};
  App.option_defaults()->ignore_case();

  App.add_option("--geometry", GeoFile, "geometry file")
     ->required()
     ->take_last();
  App.add_option("--portfile", PortFile, "port file")->required()->take_last();
  App.add_option("--substratefile", SubstrateFile,
                 "layered-medium substrate definition file")->take_last();
  App.add_flag("--PlotPorts", PlotPorts, "generate port visualization file");
  App.add_option("--frequency", FrequencyValues, "frequency (GHz)")
     ->expected(1, MAXFREQ);
  App.add_option("--minfreq", MinFreq, "starting frequency")->take_last();
  App.add_option("--maxfreq", MaxFreq, "ending frequency")->take_last();
  App.add_option("--numfreqs", NumFreqsOpt, "number of frequencies")->take_last();
  App.add_flag("--logfreq", LogFreq, "use logarithmic frequency steps");
  App.add_option("--freqfile", FreqFile, "list of frequencies")->take_last();
  App.add_flag("--ZParameters", ZParameters, "output z parameters");
  App.add_flag("--SParameters", SParameters, "output s parameters");
  App.add_flag("--Moments", Moments, "output dipole moments");
  App.add_option("--portcurrentfile", PCFile, "port current file")->take_last();
  App.add_option("--EPFile", EPFiles, "list of evaluation points")
     ->expected(1, MAXEPF);
  App.add_option("--FVMesh", FVMeshes, "field visualization mesh")
     ->expected(1, MAXFVM);
  App.add_option("--FileBase", FileBase, "base name for output files")->take_last();
  App.add_option("--cache", Cache, "read/write cache")->take_last();
  App.add_option("--readcache", ReadCache, "read cache")->expected(1, MAXCACHE);
  App.add_option("--writecache", WriteCache, "write cache")->take_last();
  App.add_flag("--WriteLogFile", WriteLogFileOpt, "write new log file");

  if (auto Status=scuff::cli::Parse(App,argc,argv))
   return *Status;
  int nEPFiles  = static_cast<int>(EPFiles.size());
  int nFVMeshes = static_cast<int>(FVMeshes.size());

  /* legacy: the --WriteLogFile flag poked libhrutil's log-file switch */
  extern int WriteLogFile;
  if (WriteLogFileOpt)
   WriteLogFile=1;

  if (FileBase.empty())
   FileBase=GetFileBase(GeoFile.c_str());

  /***************************************************************/
  /* create the log file *****************************************/
  /***************************************************************/
  SetLogFileName("scuff-rf.log");
  Log("%s " VERSIONSTRING " running on %s with arguments ",argv[0],GetHostName());
  Log("%s ",argv[0]);
  for(int narg=1; narg<argc; narg++)
   LogC("%s ",argv[narg]);

  /***************************************************************/
  /* create the geometry                                         */
  /***************************************************************/
  RWGGeometry::UseHRWGFunctions=false;
  std::unique_ptr<RWGGeometry> G(new RWGGeometry(GeoFile.c_str()));

  std::vector<RWGPort> Ports=ParsePortFile(G.get(), PortFile.c_str());
  int NumPorts=static_cast<int>(Ports.size());

  if (PlotPorts)
   {
     fprintf(stderr,"--PlotPorts option was specified; plotting ports ONLY.\n");
     for(size_t np=0; np<Ports.size(); np++)
      { fprintf(stderr," Port %2zu, positive edge: %zu edges (perimeter %e)\n", np+1,
                         Ports[np].P.Edges.size(), Ports[np].P.Perimeter);
        fprintf(stderr," Port %2zu, negative edge: %zu edges (perimeter %e)\n", np+1,
                         Ports[np].M.Edges.size(), Ports[np].M.Perimeter);
      };

     PlotPortsInGMSH(Ports, "%s.ports.pp", FileBase.c_str());
     fprintf(stderr,"RF ports plotted to file %s.ports.pp.\n",FileBase.c_str());
     fprintf(stderr,"Thank you for your support.\n");
     return 0;   /* legacy exited with status 1 on this success path */
   };

  /***************************************************************/ 
  /* parse the port-current list if that was specified           */ 
  /***************************************************************/
  std::unique_ptr<HMatrix> PCList;
  std::unique_ptr<HVector> FreqList;
  int nf;
  if (!PCFile.empty())
   {
     PCList    = std::make_unique<HMatrix>(PCFile.c_str(),LHM_TEXT);
     if (PCList->ErrMsg)
      ErrExit("%s: %s",PCFile.c_str(),PCList->ErrMsg);
     if (PCList->NC != 2*NumPorts+1)
      ErrExit("%s: expected %i columns (2*%i ports + 1)\n",PCFile.c_str(),2*NumPorts+1,NumPorts);
     FreqList  = std::make_unique<HVector>(PCList->NR);
     for(nf=0; nf<FreqList->N; nf++)
      FreqList->SetEntry(nf,PCList->GetEntryD(nf,0));
   };

  /***************************************************************/
  /* parse frequency specifications to create the FreqList vector*/
  /***************************************************************/
  bool MinFreqSpecified = App.get_option("--minfreq")->count() > 0;
  bool MaxFreqSpecified = App.get_option("--maxfreq")->count() > 0;
  bool NumFreqsSpecified= App.get_option("--numfreqs")->count() > 0;
  std::unique_ptr<HVector> FV1, FV2, FV3;
  if (!FreqFile.empty())
   { FV1      = std::make_unique<HVector>(FreqFile.c_str());
     if (FV1->ErrMsg)
      ErrExit("%s",FV1->ErrMsg);
   };
  if (FrequencyValues.size()>0)
   { FV2      = std::make_unique<HVector>(static_cast<int>(FrequencyValues.size()));
     memcpy(FV2->DV, FrequencyValues.data(), FrequencyValues.size()*sizeof(double));
   };
  if (MinFreqSpecified || MaxFreqSpecified || NumFreqsSpecified)
   { if ( !MinFreqSpecified || !MaxFreqSpecified || !NumFreqsSpecified )
      ErrExit("--MinFreq, --MaxFreq, --NumFreqs must be all present or all absent");
     FV3 = ( LogFreq ? LogSpace(MinFreq, MaxFreq, NumFreqsOpt)
                     : LinSpace(MinFreq, MaxFreq, NumFreqsOpt) );
   };
  int NumFreqs=0;
  if ( FV1.get() || FV2.get() || FV3.get() )
   { if (!PCFile.empty() )
      ErrExit("--portcurrentfile may not be combined with a frequency specification");
     FreqList = std::make_unique<HVector>(0);
     HVConcat(FreqList.get(), FV1.get());
     HVConcat(FreqList.get(), FV2.get());
     HVConcat(FreqList.get(), FV3.get());
     NumFreqs=FreqList->N;
   };

  /***************************************************************/
  /* sanity check input arguments ********************************/
  /***************************************************************/
  if ( PCFile.empty() && NumFreqs!=0 && (!ZParameters && !SParameters) )
   ErrExit("--zparameters and/or --sparameters must be specified if a frequency specification is present");
  if (!PCFile.empty() && (ZParameters || SParameters) )
   ErrExit("--zparameters and --sparameters may not be used with --portcurrentfile");
  if (PCList.get()!=nullptr && nEPFiles==0 && nFVMeshes==0)
   ErrExit("--EPFile or --FVMesh must be specified if --portcurrentfile is specified");
  if (Moments && (!SubstrateFile.empty() || G->Substrate!=nullptr) )
   ErrExit("--Moments is not yet supported for geometries with a substrate");

  /***************************************************************/
  /* create output files *****************************************/
  /***************************************************************/
  char TimeString[200]{};
  time_t MyTime=time(nullptr);
  struct tm *MyTm=localtime(&MyTime);
  strftime(TimeString,30,"%D::%T",MyTm);

  UniqueFile ZParFile(nullptr, &fclose);
  char ZParFileName[MAXSTR]{};
  std::unique_ptr<HMatrix> ZMatrix;
  if (ZParameters)
   {
     std::string ZParBase = FileBase + ".zparms";
     ZParFile = UniqueFile(CreateUniqueFile(ZParBase.c_str(),1,ZParFileName), &fclose);
     if (!ZParFile)
      ErrExit("could not open file %s for writing (%s)",
              ZParFileName[0] != '\0' ? ZParFileName : ZParBase.c_str(),
              strerror(errno));
     setvbuf(ZParFile.get(),nullptr,_IONBF,0);
     fprintf(ZParFile.get(),"# %s ran on %s (%s)\n",argv[0],GetHostName(),TimeString);
     fprintf(ZParFile.get(),"# command-line arguments: \n#");
     for(int narg=0; narg<argc; narg++)
      fprintf(ZParFile.get(),"%s ",argv[narg]);
     fprintf(ZParFile.get(),"\n#\n");
     fprintf(ZParFile.get(),"# columns:\n");
     fprintf(ZParFile.get(),"# 1 frequency (GHz)\n");
     fprintf(ZParFile.get(),"# 2,3 real,imag Z_{11} \n");
     if (NumPorts>1)
      { fprintf(ZParFile.get(),"# 4,5 real,imag Z_{12} \n");
        fprintf(ZParFile.get(),"# ...\n");
        fprintf(ZParFile.get(),"# %i, %i real, imag Z_{%i%i}\n",
                   2*NumPorts*NumPorts, 2*NumPorts*NumPorts+1,
                   NumPorts, NumPorts);
      };

     ZMatrix  = std::make_unique<HMatrix>(NumPorts, NumPorts, LHM_COMPLEX);
   };

  UniqueFile SParFile(nullptr, &fclose);
  char SParFileName[MAXSTR]{};
  std::unique_ptr<HMatrix> SMatrix;
  if (SParameters)
   {
     std::string SParBase = FileBase + ".sparms";
     SParFile = UniqueFile(CreateUniqueFile(SParBase.c_str(),1,SParFileName), &fclose);
     if (!SParFile)
      ErrExit("could not open file %s for writing (%s)",
              SParFileName[0] != '\0' ? SParFileName : SParBase.c_str(),
              strerror(errno));
     setvbuf(SParFile.get(),nullptr,_IONBF,0);
     fprintf(SParFile.get(),"# %s ran on %s (%s)\n",argv[0],GetHostName(),TimeString);
     fprintf(SParFile.get(),"# command-line arguments: \n#");
     for(int narg=0; narg<argc; narg++)
      fprintf(SParFile.get(),"%s ",argv[narg]);
     fprintf(SParFile.get(),"\n#\n"); 
     fprintf(SParFile.get(),"# columns:\n");
     fprintf(SParFile.get(),"# 1 frequency (GHz)\n");
     fprintf(SParFile.get(),"# 2,3 real,imag S_{11} \n");
     if (NumPorts>1)
      { fprintf(SParFile.get(),"# 4,5 real,imag S_{12} \n");
        fprintf(SParFile.get(),"# ...\n");
        fprintf(SParFile.get(),"# %i, %i real, imag S_{%i%i}\n",
                   2*NumPorts*NumPorts,2*NumPorts*NumPorts+1,
                   NumPorts, NumPorts);
      };

     SMatrix  = std::make_unique<HMatrix>(NumPorts, NumPorts, LHM_COMPLEX);
     if (ZMatrix==nullptr) //ZMatrix is needed if s-parameters are computed
      ZMatrix  = std::make_unique<HMatrix>(NumPorts, NumPorts, LHM_COMPLEX); 
   };

  /*******************************************************************/
  /*******************************************************************/
  /*******************************************************************/
  UniqueFile MomentFile(nullptr, &fclose);
  std::unique_ptr<HMatrix> PM, PSD;
  if (Moments)
   { PM      = std::make_unique<HMatrix>(G->NumSurfaces, 6, LHM_COMPLEX);
     std::string MomentFileName = FileBase + ".moments";
     MomentFile = UniqueFile(fopen(MomentFileName.c_str(),"w"), &fclose);
     if (!MomentFile)
      ErrExit("could not open file %s for writing (%s)",
              MomentFileName.c_str(), strerror(errno));
     PSD      = std::make_unique<HMatrix>(G->TotalPanels, 13, LHM_COMPLEX);
   }

  /*******************************************************************/
  /* preload the scuff cache with any cache preload files the user   */
  /* may have specified                                              */
  /*******************************************************************/
  if ( !Cache.empty() && !WriteCache.empty() )
   ErrExit("--cache and --writecache options are mutually exclusive");
  if (!Cache.empty())
   WriteCache=Cache;
  for (size_t nrc=0; nrc<ReadCache.size(); nrc++)
   PreloadCache( ReadCache[nrc].c_str() );
  if (!Cache.empty())
   PreloadCache( Cache.c_str() );

  /*******************************************************************/
  /* substrate mode: if the user requested an implicit layered-      */
  /* medium substrate (via --substratefile or a SUBSTRATE section of */
  /* the geometry file), hand the whole calculation off to the       */
  /* substrate-aware solver in libscuffSolver.                       */
  /*******************************************************************/
  if (!SubstrateFile.empty() || G->Substrate!=nullptr)
   {
     if (!SubstrateFile.empty() && G->Substrate!=nullptr)
      ErrExit("--substratefile may not be combined with a SUBSTRATE section "
              "in the geometry file");

     SubstrateModeOptions Opts;
     Opts.GeoFile        = GeoFile;
     Opts.PortFile       = PortFile;
     Opts.SubstrateFile  = SubstrateFile;
     Opts.NumPorts       = NumPorts;
     Opts.FreqList       = FreqList.get();
     Opts.PCList         = PCList.get();
     Opts.EPFiles        = EPFiles;
     Opts.FVMeshes       = FVMeshes;
     Opts.ZParameters    = ZParameters;
     Opts.SParameters    = SParameters;
     Opts.FileBase       = FileBase;
     Opts.ZParFile       = ZParFile.get();
     Opts.ZMatrix        = ZMatrix.get();
     Opts.SParFile       = SParFile.get();
     Opts.SMatrix        = SMatrix.get();
     Opts.WriteCache     = WriteCache;
     RunSubstrateMode(Opts);

     ZParFile.reset();
     SParFile.reset();
     if (ZParameters)
      printf("Z-parameters vs. frequency written to file %s\n",ZParFileName);
     if (SParameters)
      printf("S-parameters vs. frequency written to file %s\n",SParFileName);
     printf("Thank you for your support.\n");
     return 0;
   };

  std::unique_ptr<HMatrix> M(G->AllocateBEMMatrix());
  std::unique_ptr<HVector> KN(G->AllocateRHSVector());

  /***************************************************************/  
  /* sweep over frequencies                                      */
  /* note: Freq is measured in GHz, while Omega is measured in   */
  /* our natural unit for angular frequency, which is            */
  /* c / (1 mm) = 3e11 rad/sec                                   */
  /***************************************************************/
  int np, npp;
  double Freq = 0.0;
  cdouble Omega;
  std::vector<cdouble> PortCurrents(NumPorts, cdouble(0.0,0.0));
  std::vector<cdouble> PortVoltages(NumPorts, cdouble(0.0,0.0));
  for (nf=0; FreqList && nf<FreqList->N; nf++)
   {
     Freq = FreqList->GetEntryD(nf);
      /*--------------------------------------------------------------*/
      /* assemble and factorize the BEM matrix at this frequency      */
      /*--------------------------------------------------------------*/
      Omega=FREQ2OMEGA * Freq;
      Log("Assembling BEM matrix at f=%g GHz...",Freq);
      G->AssembleBEMMatrix(Omega, *M);
      Log("Factorizing...");
      M->LUFactorize();

      /*--------------------------------------------------------------*/
      /*--------------------------------------------------------------*/
      /*--------------------------------------------------------------*/
      if (!WriteCache.empty())
       { StoreCache( WriteCache.c_str() );
         WriteCache.clear();
       };

      /*--------------------------------------------------------------*/
      /* if the user asked us to compute Z- or S- parameters, compute */
      /* the rows of the Z-matrix at this frequency                   */
      /*--------------------------------------------------------------*/
      if (ZParameters || SParameters)
       { for(np=0; np<NumPorts; np++)
          { 
            Log(" Computing row %i of the impedance matrix:",np+1);

            Log("  assembling RHS vector");
            std::fill(PortCurrents.begin(), PortCurrents.end(), cdouble(0.0,0.0));
            PortCurrents[np]=1.0;
            KN->Zero();
            AddPortContributionsToRHS(G.get(), Ports, PortCurrents, Omega, KN.get());

            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            if (Moments)
             { G->GetDipoleMoments(Omega, KN.get(), *PM);
               SetDefaultCD2SFormat("%+.6e %+.6e");
               for(int ns=0; ns<G->NumSurfaces; ns++)
                fprintf(MomentFile.get(),"%e %i BEFORE %s %s %s %s %s %s %s \n",
                                    real(Omega),G->TotalPanels,G->Surfaces[ns]->Label,
                                    CD2S(PM->GetEntry(ns,0)), CD2S(PM->GetEntry(ns,1)), CD2S(PM->GetEntry(ns,2)),
                                    CD2S(PM->GetEntry(ns,3)), CD2S(PM->GetEntry(ns,4)), CD2S(PM->GetEntry(ns,5)));

               G->GetPanelSourceDensities(Omega, KN.get(), *PSD);
               G->PlotSurfaceCurrents(PSD.get(), Omega, "%s_Before(WO).pp",FileBase.c_str());

               SetDefaultCD2SFormat("{%+.2e,%+.2e}");
               cdouble Charge=0.0, DPM[3]={0.0, 0.0, 0.0};
               for(int npPanel=0; npPanel<PSD->NR; npPanel++)
                { cdouble Q = PSD->GetEntry(npPanel,3) * PSD->GetEntry(npPanel,4);
                  Charge += Q;
                  DPM[0] += PSD->GetEntry(npPanel,0) * Q;
                  DPM[1] += PSD->GetEntry(npPanel,1) * Q;
                  DPM[2] += PSD->GetEntry(npPanel,2) * Q;
                }
               printf("{Q,P} before (WO) = %s %s %s %s\n",CD2S(Charge),CD2S(DPM[0]),CD2S(DPM[1]),CD2S(DPM[2]));

               AddPortContributionsToPSD(G.get(), Ports, PortCurrents, Omega, PSD.get());
               G->PlotSurfaceCurrents(PSD.get(), Omega, "%s_Before(W).pp",FileBase.c_str());

               Charge=0.0; DPM[0]=DPM[1]=DPM[2]=0.0;
               for(int npPanel=0; npPanel<PSD->NR; npPanel++)
                { cdouble Q = PSD->GetEntry(npPanel,3) * PSD->GetEntry(npPanel,4);
                  Charge += Q;
                  DPM[0] += PSD->GetEntry(npPanel,0) * Q;
                  DPM[1] += PSD->GetEntry(npPanel,1) * Q;
                  DPM[2] += PSD->GetEntry(npPanel,2) * Q;
                }
               printf("{Q,P} before (W) = %s %s %s %s\n",CD2S(Charge),CD2S(DPM[0]),CD2S(DPM[1]),CD2S(DPM[2]));
             };
                
            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            Log("  solving the BEM system");
            M->LUSolve(KN.get());

            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            /*--------------------------------------------------------------*/
            if (Moments)
             { G->GetDipoleMoments(Omega, KN.get(), *PM);
               SetDefaultCD2SFormat("%+.6e %+.6e");
               for(int ns=0; ns<G->NumSurfaces; ns++)
                fprintf(MomentFile.get(),"%e %i AFTER %s %s %s %s %s %s %s \n",
                                    real(Omega),G->TotalPanels,G->Surfaces[ns]->Label,
                                    CD2S(PM->GetEntry(ns,0)), CD2S(PM->GetEntry(ns,1)), CD2S(PM->GetEntry(ns,2)),
                                    CD2S(PM->GetEntry(ns,3)), CD2S(PM->GetEntry(ns,4)), CD2S(PM->GetEntry(ns,5)));

               G->GetPanelSourceDensities(Omega, KN.get(), *PSD);
               G->PlotSurfaceCurrents(PSD.get(), Omega, "%s_AfterWO.pp",FileBase.c_str());

               SetDefaultCD2SFormat("{%+.2e,%+.2e}");
               cdouble Charge=0.0, DPM[3]={0.0, 0.0, 0.0};
               for(int npPanel=0; npPanel<PSD->NR; npPanel++)
                { cdouble Q = PSD->GetEntry(npPanel,3) * PSD->GetEntry(npPanel,4);
                  Charge += Q;
                  DPM[0] += PSD->GetEntry(npPanel,0) * Q;
                  DPM[1] += PSD->GetEntry(npPanel,1) * Q;
                  DPM[2] += PSD->GetEntry(npPanel,2) * Q;
                }
               printf("{Q,P} after (WO) = %s %s %s %s\n",CD2S(Charge),CD2S(DPM[0]),CD2S(DPM[1]),CD2S(DPM[2]));

               AddPortContributionsToPSD(G.get(), Ports, PortCurrents, Omega, PSD.get());
               G->PlotSurfaceCurrents(PSD.get(), Omega, "%s_AfterW.pp",FileBase.c_str());

               Charge=DPM[0]=DPM[1]=DPM[2]=0.0;
               for(int npPanel=0; npPanel<PSD->NR; npPanel++)
                { cdouble Q = PSD->GetEntry(npPanel,3) * PSD->GetEntry(npPanel,4);
                  Charge += Q;
                  DPM[0] += PSD->GetEntry(npPanel,0) * Q;
                  DPM[1] += PSD->GetEntry(npPanel,1) * Q;
                  DPM[2] += PSD->GetEntry(npPanel,2) * Q;
                }
               printf("{Q,P} after (W) = %s %s %s %s\n",CD2S(Charge),CD2S(DPM[0]),CD2S(DPM[1]),CD2S(DPM[2]));
             };

            Log("  computing port voltages");
            GetPortVoltages(G.get(), KN.get(), Ports, PortCurrents, Omega, PortVoltages.data());

            /* note: the entry in the Z-matrix is the complex conjugate */
            /* of the measured port voltage, because the Z-matrix is    */
            /* defined using the usual circuit theory convention in     */
            /* which all quantities have time dependence exp(+iwt),     */
            /* whereas scuff-EM uses the opposite sign convention.      */
            for(npp=0; npp<NumPorts; npp++)
             ZMatrix->SetEntry(np, npp, conj(PortVoltages[npp]));
          };

         /*--------------------------------------------------------------*/
         /*- write Z parameters to output file if that was requested    -*/
         /*--------------------------------------------------------------*/
         if (ZParameters)
          { fprintf(ZParFile.get(),"%e ",Freq);
            for(np=0; np<NumPorts; np++)
             for(npp=0; npp<NumPorts; npp++)
              fprintf(ZParFile.get(),"%e %e ",real(ZMatrix->GetEntry(np,npp)), 
                                        imag(ZMatrix->GetEntry(np,npp)));
            fprintf(ZParFile.get(),"\n");
          };

         /*--------------------------------------------------------------*/
         /*- write S parameters to output file if that was requested    -*/
         /*--------------------------------------------------------------*/
         if (SParameters)
          { ZToS(ZMatrix.get(), SMatrix.get());
            fprintf(SParFile.get(),"%e ",Freq);
            for(np=0; np<NumPorts; np++)
             for(npp=0; npp<NumPorts; npp++)
              fprintf(SParFile.get(),"%e %e ",real(SMatrix->GetEntry(np,npp)), imag(SMatrix->GetEntry(np,npp)));
            fprintf(SParFile.get(),"\n");
          };
       }; // if (ZParameters || SParameters) 

      /*--------------------------------------------------------------*/
      /*- if the user gave us driving port currents and asked for the */
      /*- radiated fields at a list of points/and or on a user-       */
      /*- specified flux-mesh surface, handle that                    */
      /*--------------------------------------------------------------*/
      if (nEPFiles!=0 || nFVMeshes!=0)
       { 
         Log(" Computing radiated fields..."); 

         /*--------------------------------------------------------------*/
         /* get the RHS vector corresponding to the user-specified port  */
         /* currents at this frequency                                   */
         /*--------------------------------------------------------------*/
         Log("  assembling RHS vector");
         for(np=0; np<NumPorts; np++)
          PortCurrents[np]=cdouble( PCList->GetEntryD(nf, 2*np+1),
                                    PCList->GetEntryD(nf, 2*np+2));
         KN->Zero();
         AddPortContributionsToRHS(G.get(), Ports, PortCurrents, Omega, KN.get());

         /*--------------------------------------------------------------*/
         /*- solve the system and evaluate the radiated fields   --------*/
         /*--------------------------------------------------------------*/
         Log("  solving the BEM system");
         M->LUSolve(KN.get());
         
         for(int n=0; n<nEPFiles; n++)
          ProcessEPFile(G.get(), KN.get(), Omega, Ports,
                        PortCurrents, EPFiles[n].c_str(), FileBase.c_str());

         for(int n=0; n<nFVMeshes; n++)
          ProcessFVMesh(G.get(), KN.get(), Omega, Ports,
                        PortCurrents, FVMeshes[n].c_str(), FileBase.c_str());

       };

   }; // for (nf=0; FreqList && nf<FreqList->N; nf++)

  /***************************************************************/
  /***************************************************************/
  /***************************************************************/
  if (ZParameters)
   { ZParFile.reset();
     printf("Z-parameters vs. frequency written to file %s\n",ZParFileName);
   }
  if (SParameters)
   { SParFile.reset();
     printf("S-parameters vs. frequency written to file %s\n",SParFileName);
   }
  if (Moments)
   MomentFile.reset();
  printf("Thank you for your support.\n");
}
