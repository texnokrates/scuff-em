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
 * GetPortVoltages -- a scuff-EM module to compute the 'voltage' gaps between
 *                 -- the positive and negative terminals of a port
 * 
 * homer reid      -- 9/2011                                        
 *                                         
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <libhrutil.h>
#include <libhmat.h>
#include <libscuff.h>
#include <libSGJC.h>

#include "RWGPorts.h"

#define ABSTOL 1.0e-8
#define RELTOL 1.0e-4
#define FREQ2OMEGA (2.0*M_PI/300.0)
#define II cdouble(0.0,1.0)

using namespace scuff;
int AICheck(const char *FileName, int LineNum, 
            double *I, double *E, double AbsTol, double RelTol, int Length);
int WriteLogFile=0;
FILE *LogFile=nullptr;

/***************************************************************/
/***************************************************************/
/***************************************************************/
#define INTERIORPOTENTIAL 1
#define PORTPOTENTIAL     2
#define IWAINTEGRAL       3
static int ContribOnly=0;
void SetContribOnly(const char *ContribOnlyStr)
{
  if ( !strcasecmp(ContribOnlyStr,"interiorPotential") )
   { Log("Retaining only interior potential contributions to port voltages.");
     ContribOnly=INTERIORPOTENTIAL;
   }
  else if ( !strcasecmp(ContribOnlyStr,"portPotential") )
   { Log("Retaining only port potential contributions to port voltages.");
     ContribOnly=PORTPOTENTIAL;
   }
  else if ( !strcasecmp(ContribOnlyStr,"iwaIntegral") )
   { Log("Retaining only iwaIntegral contributions to port voltages.");
     ContribOnly=IWAINTEGRAL;
   };
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void GetPanelPotentials(RWGSurface *S, int np, int iQ, cdouble IK,
                        double *X, cdouble *PhiA);

cdouble GetPanelPotential(RWGSurface *S, int np, cdouble IK, double *X);
namespace scuff{

cdouble GetEdgePanelInteraction(double **PV, double **EV, cdouble K);

}
void GetEdgeiwA_Multipole(RWGSurface *S, int ne, cdouble IK, double X[3], cdouble iwA[3]);

/***************************************************************/
/* integrand function used to evaluate the line integral       */
/* iwA \cdot dl from X1 to X2                                  */
/* x[0] = Tau where X = X_1 + Tau(X_2-X_1)                     */
/***************************************************************/
using iwAIData = struct iwAIData
 {
   RWGGeometry *G=nullptr;
   HVector *KN=nullptr;
   const std::vector<RWGPort> *Ports=nullptr;
   const std::vector<cdouble> *PortCurrents=nullptr;
   cdouble IK=0.0;
   const double *X1=nullptr, *X2=nullptr;
 };

void iwaIntegrand(unsigned ndim, const double *x, void *params,
                  unsigned fdim, double *fval)
{
  (void) ndim;
  (void) fdim;

  iwAIData *iwAID = (iwAIData *)params;

  RWGGeometry *G        = iwAID->G;
  HVector *KN           = iwAID->KN;
  const std::vector<RWGPort> *Ports         = iwAID->Ports;
  const std::vector<cdouble> *PortCurrents  = iwAID->PortCurrents;
  cdouble IK            = iwAID->IK;
  const double *X1      = iwAID->X1;
  const double *X2      = iwAID->X2;

  double Tau=x[0];
  double X[3], X2mX1[3];
  VecSub(X2, X1, X2mX1);
  X[0] = X1[0] + Tau*X2mX1[0];
  X[1] = X1[1] + Tau*X2mX1[1];
  X[2] = X1[2] + Tau*X2mX1[2];

  /*--------------------------------------------------------------*/
  /*- contributions of interior edges ----------------------------*/
  /*--------------------------------------------------------------*/
  int BFIndex, ns, ne;
  cdouble PhiAP[4], PhiAM[4], iwA[3], iwAI;
  RWGSurface *S;
  RWGEdge *E;
  iwAI=0.0;
  for(BFIndex=0, ns=0; ns<G->NumSurfaces; ns++)
   for(S=G->Surfaces[ns], ne=0; ne<S->NumEdges; ne++, BFIndex++)
    {
      E=S->Edges[ne];

      if ( VecDistance(X, E->Centroid) > 3.0*E->Radius )
       GetEdgeiwA_Multipole(S, ne, IK, X, iwA);
      else
       { GetPanelPotentials(S, E->iPPanel, E->PIndex, IK, X, PhiAP);
         GetPanelPotentials(S, E->iMPanel, E->MIndex, IK, X, PhiAM);
         iwA[0] = PhiAP[1] - PhiAM[1];
         iwA[1] = PhiAP[2] - PhiAM[2];
         iwA[2] = PhiAP[3] - PhiAM[3];
       };

      iwAI += KN->GetEntry(BFIndex) * (  iwA[0]*X2mX1[0]
                                        +iwA[1]*X2mX1[1]
                                        +iwA[2]*X2mX1[2]
                                      );
    };

  /*--------------------------------------------------------------*/
  /*- contributions of driven ports ------------------------------*/
  /*--------------------------------------------------------------*/
  cdouble PortCurrent, Weight, PhiA[4];
  for(size_t nPort=0; nPort<Ports->size(); nPort++)
   {
     PortCurrent=(*PortCurrents)[nPort];
     if (PortCurrent==0.0)
      continue;
     const RWGPort *Port=&((*Ports)[nPort]);

     /*--------------------------------------------------------------*/
     /*- contribution of panels on positive edge of port ------------*/
     /*--------------------------------------------------------------*/
     if ( !Port->P.IsEmpty() )
      {
        Weight = PortCurrent / Port->P.Perimeter;
        for(const RWGPortEdge &Edge : Port->P.Edges)
         {
           GetPanelPotentials(Edge.Surface, Edge.PanelIndex, Edge.PaneliQ, IK, X, PhiA);
           iwAI -= Weight * ( PhiA[1]*X2mX1[0] + PhiA[2]*X2mX1[1] + PhiA[3]*X2mX1[2] );
         };
      };

     /*--------------------------------------------------------------*/
     /*- contribution of panels on negative edge of port ------------*/
     /*--------------------------------------------------------------*/
     if ( !Port->M.IsEmpty() )
      {
        Weight = PortCurrent / Port->M.Perimeter;
        for(const RWGPortEdge &Edge : Port->M.Edges)
         {
           GetPanelPotentials(Edge.Surface, Edge.PanelIndex, Edge.PaneliQ, IK, X, PhiA);
           iwAI += Weight * ( PhiA[1]*X2mX1[0] + PhiA[2]*X2mX1[1] + PhiA[3]*X2mX1[2] );
         };
      };

   };

  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
  /*--------------------------------------------------------------*/
if (LogFile)
 fprintf(LogFile,"%e %e %e %e %e \n",X[0],X[1],X[2],real(iwAI),imag(iwAI));
  *(cdouble *)fval=iwAI;

}

/***************************************************************/
/* compute the line integral \int iwA dl over the straight     */
/* line connecting X1 to X2                                    */
/***************************************************************/
cdouble iwAIntegral(RWGGeometry *G, HVector *KN,
                    const std::vector<RWGPort> &Ports,
                    const std::vector<cdouble> &PortCurrents,
                    cdouble IK, const double *X1, const double *X2, double RefVal)
{
  iwAIData MyiwAIData, *iwAID=&MyiwAIData;

  iwAID->G=G;
  iwAID->KN=KN;
  iwAID->Ports=&Ports;
  iwAID->PortCurrents=&PortCurrents;
  iwAID->IK=IK;
  iwAID->X1=X1;
  iwAID->X2=X2;

  cdouble iwAI, Error;

  double Lower=0.0;
  double Upper=1.0;
  adapt_integrate(2, iwaIntegrand, (void *)iwAID, 1, 
                  &Lower, &Upper,
		  1000, RELTOL*fabs(RefVal), RELTOL,
		  (double *)&iwAI, (double *)&Error);
/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/
  AICheck(__FILE__,__LINE__, (double *)&iwAI, (double *)&Error, 
          RELTOL*fabs(RefVal), RELTOL, 2);
/*!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*/

  return iwAI;
}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void ComputePanelCharges(RWGGeometry *G, HVector *KN,
                         const std::vector<RWGPort> &Ports,
                         const std::vector<cdouble> &PortCurrents,
                         cdouble Omega, cdouble *PanelCharges)
{
  int NumPanels = G->TotalPanels;
  memset(PanelCharges, 0, NumPanels*sizeof(cdouble));

  cdouble IW = II*Omega;

  /*--------------------------------------------------------------*/
  /*- contributions of interior edges  ---------------------------*/
  /*--------------------------------------------------------------*/
  int BFIndex=0, ns=0, ne=0;
  RWGSurface *S=nullptr;
  RWGEdge *E=nullptr;
  int PIOffset=0;
  if ( ContribOnly==0 || ContribOnly==INTERIORPOTENTIAL )
   for(BFIndex=0, ns=0; ns<G->NumSurfaces; ns++)
    {
      S=G->Surfaces[ns];
      PIOffset=G->PanelIndexOffset[ns];

      for(ne=0; ne<S->NumEdges; ne++, BFIndex++)
       {
         E=S->Edges[ne];
         PanelCharges[PIOffset + E->iPPanel] += KN->GetEntry(BFIndex) * E->Length  / IW;
         PanelCharges[PIOffset + E->iMPanel] -= KN->GetEntry(BFIndex) * E->Length  / IW;
       };
    };

  /*--------------------------------------------------------------*/
  /*- contributions of driven ports ------------------------------*/
  /*--------------------------------------------------------------*/
  cdouble PortCurrent;
  if ( ContribOnly==0 || ContribOnly==PORTPOTENTIAL )
   for(size_t nPort=0; nPort<Ports.size(); nPort++)
    {
      PortCurrent=PortCurrents[nPort];
      if (PortCurrent==0.0) continue;
      const RWGPort *Port=&Ports[nPort];

      if ( !Port->P.IsEmpty() )
       for(const RWGPortEdge &Edge : Port->P.Edges)
        {
          PIOffset=G->PanelIndexOffset[Edge.Surface->Index];
          PanelCharges[PIOffset + Edge.PanelIndex]
           -= Edge.Length*PortCurrent/(IW*Port->P.Perimeter);
        };

      if ( !Port->M.IsEmpty() )
       for(const RWGPortEdge &Edge : Port->M.Edges)
        {
          PIOffset=G->PanelIndexOffset[Edge.Surface->Index];
          PanelCharges[PIOffset + Edge.PanelIndex]
           += Edge.Length*PortCurrent/(IW*Port->M.Perimeter);
        };
    };

}

/***************************************************************/
/***************************************************************/
/***************************************************************/
void GetPortVoltages(RWGGeometry *G, HVector *KN,
                     const std::vector<RWGPort> &Ports,
                     const std::vector<cdouble> &PortCurrents,
                     cdouble Omega, cdouble *PortVoltages)
{
  size_t NumPorts=Ports.size();
  cdouble IK = II*Omega;

  memset(PortVoltages,0,NumPorts*sizeof(cdouble));

  /***************************************************************/
  /* PanelCharges is a statically-maintained vector that stores  */
  /* the total charge on each panel in the geometry.             */
  /***************************************************************/
  static int NumPanels=0;
  static cdouble *PanelCharges=nullptr;

  if (NumPanels!=G->TotalPanels)
   { NumPanels=G->TotalPanels;
     /* PanelCharges is a function-static growable cache; converting it
        to a container is tracked in the ownership-sweep backlog */
     if (PanelCharges) free(PanelCharges); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
     PanelCharges=static_cast<cdouble *>(mallocEC(NumPanels * sizeof(cdouble))); // NOLINT(cppcoreguidelines-no-malloc)
   };

  /***************************************************************/
  /* do a first pass through all interior edges and all driven   */
  /* ports to compute the total charge on each panel.            */
  /***************************************************************/
  ComputePanelCharges(G, KN, Ports, PortCurrents, Omega, PanelCharges);

  /***************************************************************/
  /* ok, now that we know the charge on all panels, go through   */
  /* and compute the contribution of each panel to the potential */
  /* difference between the positive and negative sides of each  */
  /* port.                                                       */
  /***************************************************************/
  bool UseAveragePotentials=true;
  if( UseAveragePotentials )
   {
     cdouble VP, VM;
     Log("   scalar potential contribution");
     const RWGPort *Port=nullptr;
     RWGSurface *SourceSurface=nullptr;
     RWGPanel *SourcePanel=nullptr;
     int iSourcePanel=0, PIOffset=0;
     double *EV[2];  // edge vertices
     double *PV[3];  // panel vertices
     for(size_t nPort=0; nPort<NumPorts; nPort++)
      {
        Port=&Ports[nPort];

        /*--------------------------------------------------------------*/
        /*- average the scalar potential over all positive port edges   */
        /*--------------------------------------------------------------*/
        VP=0.0;
        for(const RWGPortEdge &DestEdge : Port->P.Edges)
         {
           RWGSurface *DestSurface=DestEdge.Surface;
           RWGPanel *DestPanel    = DestSurface->Panels[DestEdge.PanelIndex];
           int iQDest             = DestEdge.PaneliQ;
           EV[0]                  = DestSurface->Vertices + static_cast<ptrdiff_t>(3)*(DestPanel->VI[ (iQDest+1)%3 ]);
           EV[1]                  = DestSurface->Vertices + static_cast<ptrdiff_t>(3)*(DestPanel->VI[ (iQDest+2)%3 ]);
           for(int ns=0; ns<G->NumSurfaces; ns++)
            for(SourceSurface=G->Surfaces[ns], PIOffset=G->PanelIndexOffset[ns],
                iSourcePanel=0; iSourcePanel<SourceSurface->NumPanels; iSourcePanel++)
             {
               SourcePanel = SourceSurface->Panels[iSourcePanel];
               PV[0] = SourceSurface->Vertices + 3*(SourcePanel->VI[0]);
               PV[1] = SourceSurface->Vertices + 3*(SourcePanel->VI[1]);
               PV[2] = SourceSurface->Vertices + 3*(SourcePanel->VI[2]);
               VP += 2.0*ZVAC*PanelCharges[ iSourcePanel + PIOffset ]
                      * GetEdgePanelInteraction(PV, EV, Omega);
             };
         };
        if ( !Port->P.IsEmpty() )
         VP /= static_cast<double>(Port->P.Edges.size());

        /*--------------------------------------------------------------*/
        /*- average the scalar potential over all negative port edges   */
        /*-(the negative terminal contributes nothing if it is empty,  -*/
        /*- i.e. if it has been placed at spatial infinity)            -*/
        /*--------------------------------------------------------------*/
        VM=0.0;
        for(const RWGPortEdge &DestEdge : Port->M.Edges)
         {
           RWGSurface *DestSurface=DestEdge.Surface;
           RWGPanel *DestPanel    = DestSurface->Panels[DestEdge.PanelIndex];
           int iQDest             = DestEdge.PaneliQ;
           EV[0]                  = DestSurface->Vertices + static_cast<ptrdiff_t>(3)*(DestPanel->VI[ (iQDest+1)%3 ]);
           EV[1]                  = DestSurface->Vertices + static_cast<ptrdiff_t>(3)*(DestPanel->VI[ (iQDest+2)%3 ]);
           for(int ns=0; ns<G->NumSurfaces; ns++)
            for(SourceSurface=G->Surfaces[ns], PIOffset=G->PanelIndexOffset[ns],
                iSourcePanel=0; iSourcePanel<SourceSurface->NumPanels; iSourcePanel++)
             {
               SourcePanel = SourceSurface->Panels[iSourcePanel];
               PV[0] = SourceSurface->Vertices + 3*(SourcePanel->VI[0]);
               PV[1] = SourceSurface->Vertices + 3*(SourcePanel->VI[1]);
               PV[2] = SourceSurface->Vertices + 3*(SourcePanel->VI[2]);
               VM += 2.0*ZVAC*PanelCharges[ iSourcePanel + PIOffset ]
                      * GetEdgePanelInteraction(PV, EV, Omega);
             };
         };
        if ( !Port->M.IsEmpty() )
         VM /= static_cast<double>(Port->M.Edges.size());

        PortVoltages[nPort] = VP - VM;

      }; // for(size_t nPort=0; nPort<NumPorts; nPort++)

   }; //if( UseAveragePotentials==false )

  /***************************************************************/
  /* next get the contribution to the port voltage from the line */
  /* integral of iwA                                             */
  /***************************************************************/
  cdouble iwAI;
  Log("   vector potential contribution");
  if ( ContribOnly==0 || ContribOnly==IWAINTEGRAL )
   for(size_t nPort=0; nPort<NumPorts; nPort++)
    {
      const RWGPort *Port=&Ports[nPort];
      if ( Port->M.IsEmpty() )
       { /* the negative terminal is at spatial infinity; the line
            integral of iwA from the positive to the negative terminal
            is not defined and is skipped */
         Log("Port %zu: negative terminal at infinity; "
             "skipping vector-potential contribution to port voltage",nPort+1);
         continue;
       };
      iwAI=iwAIntegral(G, KN, Ports, PortCurrents, IK,
                       Port->P.RefPoint, Port->M.RefPoint,
                       abs(PortVoltages[nPort]));
      PortVoltages[nPort] += iwAI;
    };

}
