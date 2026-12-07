#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for texnokrates/scuff-em#1 (equivalently HomerReid
# scuff-em#236/#211/#145): the scuff-rf manual documents implicit
# layered-medium substrates -- defined through a --substratefile
# command-line option or a SUBSTRATE...ENDSUBSTRATE section of the
# .scuffgeo file -- but scuff-rf accepted neither and always ran the
# free-space calculation.
#
# Verifies, on the MicrostripDevices edge-fed patch antenna (metal trace
# at z=0 on a grounded eps=2.2 slab):
#
#  1. --substratefile produces finite, nonzero, passive Z/S parameters
#     whose S11 is consistent with the Z11 written to the same run
#     (S = (Z-Z0)(Z+Z0)^{-1} with Z0=50 ohm, as documented).
#  2. A SUBSTRATE...ENDSUBSTRATE section embedded in the .scuffgeo file
#     yields the same Z11 as the equivalent --substratefile run.
#  3. Combining --substratefile with a SUBSTRATE geo section is rejected
#     with a clear diagnostic.

import cmath
import math
import os
import subprocess
import sys
import tempfile


SUBSTRATE = "0.0    CONST_EPS_2.2\n-0.794 GROUNDPLANE\n"


def run_cmd(cmd, cwd, mesh_path):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
    env["SCUFF_MESH_PATH"] = mesh_path
    proc = subprocess.run(
        cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n{proc.stdout}"
        )
    return proc.stdout


def run_cmd_expect_fail(cmd, cwd, mesh_path, expect_in_output):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
    env["SCUFF_MESH_PATH"] = mesh_path
    proc = subprocess.run(
        cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True,
    )
    if proc.returncode == 0:
        raise RuntimeError(f"Command unexpectedly succeeded: {' '.join(cmd)}")
    if expect_in_output not in proc.stdout:
        raise RuntimeError(
            f"Expected '{expect_in_output}' in output of {' '.join(cmd)}\n{proc.stdout}"
        )


def read_parm_rows(path):
    """Return {frequency: [re, im, re, im, ...]} from a .zparms/.sparms file."""
    rows = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = [float(x) for x in line.split()]
            freq = fields[0]
            pairs = [(fields[1 + 2 * n], fields[2 + 2 * n])
                     for n in range((len(fields) - 1) // 2)]
            rows[freq] = pairs
    return rows


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(
            f"Usage: {sys.argv[0]} <scuff-rf> <MicrostripDevices-example-dir>\n"
        )
        return 1
    scuff_rf = os.path.abspath(sys.argv[1])
    example_dir = os.path.abspath(sys.argv[2])

    geo_dir = os.path.join(example_dir, "scuffgeoFiles")
    port_dir = os.path.join(example_dir, "portFiles")
    mesh_path = os.path.join(example_dir, "mshFiles")
    geo_file = os.path.join(geo_dir, "EFAntenna_L8_Coarse.scuffgeo")
    port_file = os.path.join(port_dir, "EFAntenna.ports")
    for path in (geo_file, port_file):
        if not os.path.isfile(path):
            raise AssertionError(f"Missing example input file: {path}")

    freq = 5.0
    with tempfile.TemporaryDirectory(prefix="scuff-rf-substrate-test.") as tmp:
        substrate_file = os.path.join(tmp, "EFAntenna.substrate")
        with open(substrate_file, "w", encoding="utf-8") as f:
            f.write(SUBSTRATE)

        #--------------------------------------------------------------
        # Part 1: --substratefile run with Z and S parameters.
        #--------------------------------------------------------------
        run_cmd(
            [scuff_rf, "--geometry", geo_file, "--portfile", port_file,
             "--substratefile", substrate_file, "--frequency", f"{freq}",
             "--ZParameters", "--SParameters"],
            cwd=tmp, mesh_path=mesh_path,
        )
        z_rows = read_parm_rows(os.path.join(tmp, "EFAntenna_L8_Coarse.zparms"))
        s_rows = read_parm_rows(os.path.join(tmp, "EFAntenna_L8_Coarse.sparms"))
        if list(z_rows) != [freq] or list(s_rows) != [freq]:
            raise AssertionError(f"Expected exactly one row at f={freq}: {list(z_rows)}")
        z11 = complex(*z_rows[freq][0])
        s11 = complex(*s_rows[freq][0])
        if z11 == 0:
            raise AssertionError("Z11 is identically zero")
        for label, value in (("Z11", z11), ("S11", s11)):
            if not math.isfinite(abs(value)):
                raise AssertionError(f"{label} is not finite: {value}")
        # passive structure: |S11| may exceed unity only by the numerical
        # accuracy of the MOI cubature/interpolation machinery
        if abs(s11) > 1.05:
            raise AssertionError(f"|S11| = {abs(s11):.4f} exceeds 1.05")
        # S11 must equal (Z11-Z0)/(Z11+Z0) with the documented Z0=50 ohm
        # (tolerance matches the %e precision of the output files)
        s11_ref = (z11 - 50.0) / (z11 + 50.0)
        if abs(s11 - s11_ref) > 1e-6 * abs(s11_ref):
            raise AssertionError(
                f"S11 ({s11}) inconsistent with Z11 ({z11}): expected {s11_ref}"
            )

        #--------------------------------------------------------------
        # Part 2: SUBSTRATE...ENDSUBSTRATE section inside the .scuffgeo
        # file must give the same Z11 as the --substratefile run.
        #--------------------------------------------------------------
        geo_with_substrate = os.path.join(tmp, "EFAntenna_L8_SUB.scuffgeo")
        with open(geo_file, encoding="utf-8") as f:
            geo_text = f.read()
        with open(geo_with_substrate, "w", encoding="utf-8") as f:
            f.write(geo_text)
            f.write("\nSUBSTRATE\n")
            for line in SUBSTRATE.strip().splitlines():
                f.write(f"  {line.strip()}\n")
            f.write("ENDSUBSTRATE\n")
        run_cmd(
            [scuff_rf, "--geometry", geo_with_substrate, "--portfile", port_file,
             "--frequency", f"{freq}", "--ZParameters", "--FileBase", "GeoSub"],
            cwd=tmp, mesh_path=mesh_path,
        )
        z_rows_geo = read_parm_rows(os.path.join(tmp, "GeoSub.zparms"))
        z11_geo = complex(*z_rows_geo[freq][0])
        if not math.isclose(abs(z11_geo), abs(z11), rel_tol=1e-9, abs_tol=1e-9):
            raise AssertionError(
                f"Z11 with SUBSTRATE geo section ({z11_geo}) disagrees with "
                f"--substratefile run ({z11})"
            )

        #--------------------------------------------------------------
        # Part 3: --substratefile together with a SUBSTRATE geo section
        # must be rejected with a clear diagnostic.
        #--------------------------------------------------------------
        run_cmd_expect_fail(
            [scuff_rf, "--geometry", geo_with_substrate, "--portfile", port_file,
             "--substratefile", substrate_file, "--frequency", f"{freq}",
             "--ZParameters"],
            cwd=tmp, mesh_path=mesh_path,
            expect_in_output="may not be combined with a SUBSTRATE section",
        )

    print("TestScuffRFSubstrate: all checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
