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
 * scuff-neq   -- a standalone code within the scuff-em suite
 *             -- for implementing the fluctuating-surface-current
 *             -- approach to nonequilibrium phenomena (more 
 *             -- specifically, for computing heat radiation, 
 *             -- heat transfer, and nonequilibrium casimir forces) 
 *
 * homer reid  -- 5/2012
 */
#ifndef SCUFFNEQ_H
#define SCUFFNEQ_H

#include <memory>
#include <string>
#include <vector>

#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>

using namespace scuff;

// these are 'quantity flags' and 'quantity indices' used to 
// differentiate the various quantities that may be computed
// (power flux and i-directed momentum flux for i=x,y,z)

#define QFLAG_PABS      1
#define QFLAG_PRAD      2
#define QFLAG_XFORCE    4
#define QFLAG_YFORCE    8
#define QFLAG_ZFORCE   16
#define QFLAG_XTORQUE  32
#define QFLAG_YTORQUE  64
#define QFLAG_ZTORQUE 128
#define QFLAG_ALL     255

#define QINDEX_PABS    0
#define QINDEX_PRAD    1
#define QINDEX_XFORCE  2
#define QINDEX_YFORCE  3
#define QINDEX_ZFORCE  4
#define QINDEX_XTORQUE 5
#define QINDEX_YTORQUE 6
#define QINDEX_ZTORQUE 7

#define NUMSRFLUX      12

// quadrature methods 
#define QMETHOD_ADAPTIVE 0
#define QMETHOD_CLIFF    1
#define QMETHOD_TRAPSIMP 2

/****************************************************************/
/* One requested spatially-integrated PFT calculation method.   */
/****************************************************************/
struct SNEQPFTMethod
 {
   int Method = SCUFF_PFT_EMT;     // SCUFF_PFT_EMT, SCUFF_PFT_OVERLAP, or SCUFF_PFT_DSI
   int DSIPoints = 0;              // >0 for Lebedev-sphere DSI, 0 for DSIMesh/non-DSI
   bool UseDSIMesh = false;        // true when this entry uses --DSIMesh
   std::string FileName;
 };

/****************************************************************/
/* SNEQData ('scuff-neq data') is a structure that contains all */
/* information needed to run computations a given frequency.    */
/****************************************************************/
struct SNEQData
 {
   SNEQData() = default;
   ~SNEQData() = default;
   SNEQData(const SNEQData &) = delete;
   SNEQData &operator=(const SNEQData &) = delete;

   /*--------------------------------------------------------------*/
   /*- information on the geometry and geometrical transforms     -*/
   /*--------------------------------------------------------------*/
   std::unique_ptr<RWGGeometry> G;
   GTCList GTCs;
   int NumTransformations = 0;
   const char *WriteCache = nullptr;
   bool DoBZIntegration = false;

   /*--------------------------------------------------------------*/
   /*- information on the calculations requested by the user       */
   /*--------------------------------------------------------------*/
   std::unique_ptr<HMatrix> SRXMatrix; // eval points for spatially-resolved fluxes
   std::unique_ptr<HMatrix> SRFMatrix; // storage for spatially-resolved fluxes
   int NX = 0;             // number of spatially-resolved points
   int NumSRQs = 0;        // number of spatially-resolved quantities

   /*--------------------------------------------------------------*/
   /*- options for computing power, force, torque -----------------*/
   /*--------------------------------------------------------------*/
   PFTOptions PFTOpts{};
   std::unique_ptr<HMatrix> PFTMatrix;
   std::unique_ptr<HMatrix> PFTByRegion;
   std::vector<std::unique_ptr<HMatrix>> RegionRegionPFT;
   std::vector<SNEQPFTMethod> PFTMethods;
   std::string DSIMesh;

   /*--------------------------------------------------------------*/
   /* storage for the BEM matrix and its subblocks.                */
   // Note: Buffer[0..N] are pointers into an internally-allocated */
   // chunk of memory used as a workspace in the GetFlux() routine */
   /*--------------------------------------------------------------*/
   std::unique_ptr<HMatrix> M;        // BEM matrix
   std::unique_ptr<HMatrix> DRMatrix; // dressed Rytov matrix for a given source body
   /* TInt[ns], TExt[ns] = interior and exterior contributions to the
      BEM block for surface #ns.  Mated surfaces share blocks: only
      the Mate[ns]==-1 slots are owned (TIntStorage/TExtStorage).
      U[nb] = upper off-diagonal (ns, nsp) block #nb.
      ULower[nb] = lower off-diagonal (nsp, ns) block #nb (allocated
      for periodic geometries where kBloch != 0 breaks symmetry).   */
   std::vector<HMatrix *> TInt, TExt;
   std::vector<std::unique_ptr<HMatrix>> TIntStorage, TExtStorage;
   std::vector<std::unique_ptr<HMatrix>> U;
   std::vector<std::unique_ptr<HMatrix>> ULower;

   /*--------------------------------------------------------------*/
   /*- miscellaneous other options                                -*/
   /*--------------------------------------------------------------*/
   std::string FileBase;
   std::unique_ptr<HVector> DSIOmegaPoints;
   bool PlotFlux = false;       // generate flux plots
   bool OmitSelfTerms = false;
   int SourceOnly = -1, DestOnly = -1;

 };

/*--------------------------------------------------------------*/
/*- in CreateSNEQData.cc ---------------------------------------*/
/*--------------------------------------------------------------*/
std::unique_ptr<SNEQData> CreateSNEQData(const char *GeoFile, const char *TransFile,
                                         const std::vector<SNEQPFTMethod> &PFTMethods,
                                         const char *EPFile, const char *pFileBase,
                                         bool DoBZIntegration=false);

/*--------------------------------------------------------------*/
/*- in WriteFlux.cc --------------------------------------------*/
/*--------------------------------------------------------------*/
void WriteFlux(SNEQData *SNEQD, cdouble Omega, double *kBloch=nullptr);
int GetBZIFDim(const SNEQData *SNEQD);
void GetFluxBZIntegrand(void *pSNEQD, cdouble Omega, double *kBloch, double *FluxVector);
void WriteBZIntegratedFlux(SNEQData *SNEQD, cdouble Omega, const double *FluxVector);

#endif
