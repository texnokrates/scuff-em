/*
 * SubstrateMode.cc -- scuff-rf substrate mode: calculation driver for
 *                   -- geometries with an implicit layered-medium substrate
 *
 * The substrate is handled implicitly through the full-wave layered-medium
 * Green's functions of libSubstrate, using the MOI ("metal-on-insulator")
 * machinery of libscuffSolver: all meshed surfaces must be PEC traces lying
 * in the z=0 plane, sitting directly on top of the substrate.  This module
 * configures a scuffSolver from the scuff-rf command-line options and hands
 * the whole calculation to it; see SubstrateMode.h for the interface.
 */

#include <stdio.h>

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include <libhrutil.h>
#include <libscuff.h>

/* RWGPorts.h must precede scuffSolver.h: it declares global RWGPort /
 * RWGPortEdge types and pulls in 'using namespace scuff', which would
 * make those type names ambiguous if the scuff::RWGPort family from
 * scuffSolver.h were visible first. */
#include "RWGPorts.h"
#include "SubstrateMode.h"
#include <scuffSolver.h>

using namespace scuff;

/***************************************************************/
/***************************************************************/
/***************************************************************/
static void ValidateMOIGeometry(RWGGeometry *G, cdouble Omega)
{
  if (G->LDim>0)
   ErrExit("substrate mode does not support periodic geometries");

  if (G->NumRegions!=1)
   ErrExit("substrate mode requires a single background region");

  cdouble Eps, Mu;
  G->RegionMPs[0]->GetEpsMu(Omega, &Eps, &Mu);
  if ( real(Eps)!=1.0 || imag(Eps)!=0.0 || real(Mu)!=1.0 || imag(Mu)!=0.0 )
   ErrExit("substrate mode requires the background medium to be vacuum");

  for(int ns=0; ns<G->NumSurfaces; ns++)
   {
     RWGSurface *S=G->Surfaces[ns];
     if ( !S->IsPEC )
      ErrExit("substrate mode: surface %s is not PEC (implicit-substrate "
              "calculations support PEC metal traces only)",S->Label);
     for(int np=0; np<S->NumPanels; np++)
      for(int iv=0; iv<3; iv++)
       { double *V=S->Vertices + static_cast<ptrdiff_t>(3)*S->Panels[np]->VI[iv];
         if ( fabs(V[2])>1.0e-6 )
          ErrExit("substrate mode: surface %s has a mesh vertex at z=%g; "
                  "all metal traces must lie in the z=0 plane, directly "
                  "atop the substrate",S->Label,V[2]);
       }
   }
}

/***************************************************************/
/* write one row of a .zparms or .sparms file (same format as  */
/* free-space scuff-rf runs)                                   */
/***************************************************************/
static void WriteParmRow(FILE *f, HMatrix *Matrix, double Freq)
{
  fprintf(f,"%e ",Freq);
  for(int nr=0; nr<Matrix->NR; nr++)
   for(int nc=0; nc<Matrix->NC; nc++)
    fprintf(f,"%e %e ",real(Matrix->GetEntry(nr,nc)),imag(Matrix->GetEntry(nr,nc)));
  fprintf(f,"\n");
  fflush(f);
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
int RunSubstrateMode(const SubstrateModeOptions &Opts)
{
  /***************************************************************/
  /* configure the substrate-aware solver and initialize the     */
  /* geometry, ports, and substrate                              */
  /***************************************************************/
  scuffSolver Solver;
  Solver.SetGeometryFile(Opts.GeoFile.c_str());
  if ( !Opts.SubstrateFile.empty() )
   Solver.SetSubstrateFile(Opts.SubstrateFile.c_str());
  Solver.SetPortFile(Opts.PortFile.c_str());
  Solver.InitGeometry();

  int NumPorts=Solver.NumPorts;
  if (NumPorts!=Opts.NumPorts)
   ErrExit("%s: substrate mode parsed %i ports (expected %i); port files "
           "used with --substratefile must use the documented "
           "POSITIVE/NEGATIVE syntax",Opts.PortFile.c_str(),NumPorts,Opts.NumPorts);

  RWGGeometry *G=Solver.G.get();
  ValidateMOIGeometry(G, G->StoredOmega);

  Log("Substrate definition:");
  G->Substrate->Describe();

  /***************************************************************/
  /* sweep over frequencies                                      */
  /***************************************************************/
  std::vector<cdouble> PortCurrents(NumPorts, cdouble(0.0,0.0));
  std::string WriteCache=Opts.WriteCache;
  int NumFreqs = Opts.PCList ? Opts.PCList->NR : (Opts.FreqList ? Opts.FreqList->N : 0);
  for(int nf=0; nf<NumFreqs; nf++)
   {
     double Freq = Opts.PCList ? Opts.PCList->GetEntryD(nf,0) : Opts.FreqList->GetEntryD(nf);
     cdouble Omega=FREQ2OMEGA * Freq;

     /*--------------------------------------------------------------*/
     /* assemble and factorize the substrate-aware BEM matrix        */
     /*--------------------------------------------------------------*/
     Log("Assembling BEM matrix at f=%g GHz...",Freq);
     Solver.AssembleSystemMatrix(real(Omega));
     if (!WriteCache.empty())
      { StoreCache( WriteCache.c_str() );
        WriteCache.clear();
      }

     /*--------------------------------------------------------------*/
     /* Z and S parameters                                           */
     /*--------------------------------------------------------------*/
     if (Opts.ZParameters || Opts.SParameters)
      { Log(" Computing impedance matrix...");
        Solver.GetZMatrix(Opts.ZMatrix);
        /* scuffSolver's Z-matrix holds the delta-gap port voltages in
           scuff-EM's exp(-i*omega*t) convention, negated: Z=-V.  scuff-rf
           reports Z-matrix entries in the usual circuit-theory convention
           (time dependence exp(+i*omega*t), i.e. Z=conj(V)), exactly like
           the free-space path does; see scuff-rf.cc. */
        for(int nr=0; nr<Opts.ZMatrix->NR; nr++)
         for(int nc=0; nc<Opts.ZMatrix->NC; nc++)
          Opts.ZMatrix->SetEntry(nr, nc, -1.0*conj(Opts.ZMatrix->GetEntry(nr,nc)));
        if (Opts.ZParameters && Opts.ZParFile)
         WriteParmRow(Opts.ZParFile, Opts.ZMatrix, Freq);
        if (Opts.SParameters && Opts.SParFile)
         { ZToS(Opts.ZMatrix, Opts.SMatrix);
           WriteParmRow(Opts.SParFile, Opts.SMatrix, Freq);
         }
      }

     /*--------------------------------------------------------------*/
     /* radiated fields for user-specified port currents             */
     /*--------------------------------------------------------------*/
     if ( !Opts.EPFiles.empty() || !Opts.FVMeshes.empty() )
      { Log(" Computing radiated fields...");
        if (Opts.PCList==nullptr)
         ErrExit("--EPFile or --FVMesh requires --portcurrentfile");
        for(int np=0; np<NumPorts; np++)
         PortCurrents[np]=cdouble( Opts.PCList->GetEntryD(nf, 2*np+1),
                                   Opts.PCList->GetEntryD(nf, 2*np+2));
        Solver.Solve(PortCurrents.data());

        for(size_t n=0; n<Opts.EPFiles.size(); n++)
         { /* writable copies: the libscuffSolver post-processing API
              predates const-correctness and takes char* arguments */
           std::string EPFile=Opts.EPFiles[n];
           std::string OutFileName=Opts.FileBase + "."
                                   + std::filesystem::path(EPFile).stem().string()
                                   + ".fields";
           Solver.ProcessEPFile(EPFile.data(), OutFileName.data());
         }
        for(size_t n=0; n<Opts.FVMeshes.size(); n++)
         { std::string FVMesh=Opts.FVMeshes[n];
           std::string FileBase=Opts.FileBase;
           Solver.ProcessFVMesh(FVMesh.data(), nullptr, FileBase.data());
         }
      }
   }

  return 0;
}
