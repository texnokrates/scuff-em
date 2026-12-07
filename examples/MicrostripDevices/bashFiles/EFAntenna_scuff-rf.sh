#!/bin/bash

# Edge-fed patch antenna with implicit grounded-dielectric substrate,
# analyzed with scuff-rf.  This is the command-line counterpart of
# pythonFiles/EFAntenna.py: the substrate (relative permittivity 2.2,
# thickness 0.794 mm, terminated below by a ground plane) is described
# in substrateFiles/EFAntenna.substrate and handled implicitly through
# the full-wave layered-medium Green's function -- the substrate is not
# meshed, and the metal traces (which must all lie in the z=0 plane)
# sit directly atop it.
#
# Outputs: EFAntenna_L<L>_<N>.zparms and EFAntenna_L<L>_<N>.sparms
# (impedance and scattering parameters vs. frequency).

. `dirname $0`/setupSCUFF.sh

SUBDIR=${BASE}/substrateFiles

#################################################################
#################################################################
#################################################################
L=8
for N in Coarse Fine
do
  ARGS=""
  ARGS="${ARGS} --geometry ${GEODIR}/EFAntenna_L${L}_${N}.scuffgeo"
  ARGS="${ARGS} --portfile ${PORTDIR}/EFAntenna.ports"
  ARGS="${ARGS} --substratefile ${SUBDIR}/EFAntenna.substrate"
  ARGS="${ARGS} --minfreq 2.5"
  ARGS="${ARGS} --maxfreq 20"
  ARGS="${ARGS} --numfreqs 36"
  ARGS="${ARGS} --zparameters"
  ARGS="${ARGS} --sparameters"

  echo "scuff-rf ${ARGS}"
  ${SCUFF_BIN}scuff-rf ${ARGS}
done
