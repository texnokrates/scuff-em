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
 * RWGPorts.h   -- header file for libRWG handling of ports in
 *              -- RF/microwave structures
 *
 * homer reid  -- 3/2011 -- 9/2011
 */

#ifndef RWGPORTS_H
#define RWGPORTS_H

#include <vector>

#include "libscuff.h"
#include <libhmat.h>
#include <libMatProp.h>

#include <libhrutil.h>

using namespace scuff;

/***************************************************************/
/***************************************************************/
/***************************************************************/

/* One term in the surface-current expansion of a port terminal: the
 * half-RWG subdomain function carried by panel 'PanelIndex' of 'Surface'
 * with apex vertex 'PaneliQ'. 'Length' is the reference length of the
 * subdomain function (for exterior-edge terminals, the length of the port
 * edge itself; for point terminals, the length of the opposite edge within
 * the panel). 'RefPoint' is a suggested terminal reference point (the
 * midpoint of the port edge, or the port vertex for point terminals). */
struct RWGPortEdge
{
  RWGSurface *Surface=nullptr; // non-owning; surface hosting the panel
  int PanelIndex=-1;
  int PaneliQ=-1;
  double Length=0.0;
  double RefPoint[3]={0.0, 0.0, 0.0};
};

/* One terminal (the positive or negative side) of a port. The terminal
 * current is carried by the RWG subdomain functions in 'Edges', uniformly
 * weighted such that the total terminal current is 'PortCurrent'.
 * 'Perimeter' is the sum of the reference lengths in 'Edges' (0 for an
 * empty terminal). */
struct RWGPortTerminal
{
  std::vector<RWGPortEdge> Edges={};
  double Perimeter=0.0;
  double RefPoint[3]={0.0, 0.0, 0.0};

  bool IsEmpty() const { return Edges.empty(); }
};

/* A two-terminal RF port. The positive terminal ('P') is always non-empty;
 * the negative terminal ('M') may be empty, which is equivalent to placing
 * the negative terminal at spatial infinity (or on a substrate ground
 * plane). In the field/RHS expressions below, positive-terminal terms enter
 * with a minus sign and negative-terminal terms with a plus sign. */
struct RWGPort
{
  RWGPortTerminal P;
  RWGPortTerminal M;
};

/***************************************************************/
/* this is a somewhat hacky feature implemented to allow a     */
/* calling program to request that only certain contributions  */
/* to the port voltages be included.                           */
/***************************************************************/
void SetContribOnly(const char *ContribOnly);

/***************************************************************/
/***************************************************************/
/***************************************************************/

/* Parse a port file. Port terminals may be defined either with the
 * documented POSITIVE/NEGATIVE keywords (1 vertex = point terminal,
 * 2 vertices = line-segment terminal, 3+ vertices = polygon terminal;
 * terminals may span multiple surfaces; repeated keywords accumulate) or
 * with the legacy POBJECT/PSURFACE/MOBJECT/MSURFACE, PEDGES/MEDGES,
 * PPOLYGON/MPOLYGON, PLINE/MLINE, PREFPOINT/MREFPOINT keywords.
 * Aborts via ErrExit() on any parse error. */
std::vector<RWGPort> ParsePortFile(RWGGeometry *G, const char *PortFileName);

void AddPortContributionsToRHS(RWGGeometry *G,
                               const std::vector<RWGPort> &Ports,
                               const std::vector<cdouble> &PortCurrents,
                               cdouble Omega, HVector *KN);

void AddPortContributionsToPSD(RWGGeometry *G,
                               const std::vector<RWGPort> &Ports,
                               const std::vector<cdouble> &PortCurrents,
                               cdouble Omega, HMatrix *PSD);

void GetPortVoltages(RWGGeometry *G, HVector *KN,
                     const std::vector<RWGPort> &Ports,
                     const std::vector<cdouble> &PortCurrents,
                     cdouble Omega, cdouble *PortVoltages);

void PlotPortsInGMSH(const std::vector<RWGPort> &Ports,
                     const char *format, ...);

void ZToS(HMatrix *ZMatrix, HMatrix *SMatrix, double ZCharacteristic);
void ZToS(HMatrix *ZMatrix, HMatrix *SMatrix);
void SToZ(HMatrix *SMatrix, HMatrix *ZMatrix, double ZCharacteristic);
void SToZ(HMatrix *SMatrix, HMatrix *ZMatrix);

#endif
