/*
 * SubstrateMode.h -- scuff-rf substrate mode: calculation driver for
 *                  -- geometries with an implicit layered-medium substrate
 *                  -- (metal traces in the z=0 plane; no meshed substrate).
 *
 * The substrate-aware numerics (MOI matrix assembly, port/BF interaction
 * matrix, impedance-matrix and radiated-field evaluation) live in
 * libscuffSolver; this module delegates the whole calculation to a
 * scuffSolver instance configured from the scuff-rf command line.
 */

#ifndef SUBSTRATEMODE_H
#define SUBSTRATEMODE_H

#include <stdio.h>

#include <string>
#include <vector>

#include <libhmat.h>

/***************************************************************/
/* Options for one substrate-mode run.  Output-file handles and */
/* matrices are created by the caller (scuff-rf.cc) so that the */
/* file formats match free-space runs; they stay owned by the   */
/* caller and are only used here.                               */
/***************************************************************/
struct SubstrateModeOptions
{
  std::string GeoFile;         // .scuffgeo file (with metal traces)
  std::string PortFile;        // port definition file
  std::string SubstrateFile;   // .substrate file; empty if the substrate
                               // was defined by a SUBSTRATE section of the
                               // geometry file
  int NumPorts=0;              // port count from the scuff-rf port parser;
                               // cross-checked against the solver's count
  HVector *FreqList=nullptr;   // frequencies in GHz (may be null)
  HMatrix *PCList=nullptr;     // --portcurrentfile contents (may be null)
  std::vector<std::string> EPFiles;  // evaluation-point files
  std::vector<std::string> FVMeshes; // field-visualization meshes
  bool ZParameters=false;
  bool SParameters=false;
  std::string FileBase;        // base name for scuff-rf output files
  FILE *ZParFile=nullptr;      // open .zparms output file (or null)
  HMatrix *ZMatrix=nullptr;    // NumPorts x NumPorts, filled per frequency
  FILE *SParFile=nullptr;      // open .sparms output file (or null)
  HMatrix *SMatrix=nullptr;    // NumPorts x NumPorts, filled per frequency
  std::string WriteCache;      // --writecache setting (cleared after first use)
};

/***************************************************************/
/* Run the full substrate-mode frequency sweep described by    */
/* Options.  Aborts via ErrExit() on any error.  Returns the   */
/* process exit status (always 0 on return).                   */
/***************************************************************/
int RunSubstrateMode(const SubstrateModeOptions &Options);

#endif
