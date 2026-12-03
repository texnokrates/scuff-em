#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #231 (scuff-rf FieldPatterns / --FVMesh):
#
#  1. scuff-rf --FVMesh crashed at startup with
#       "error: could not open file View.Light = 0; View.Visible = 0;"
#     because ProcessFVMesh() passed the GMSH option string PPOptions in the
#     TransFile argument slot of MakeMeshPlot().  After fixing that call, the
#     run still failed with "Mesh data function returned wrong-size
#     DataMatrix" (the RFFluxMDF mesh-data function counted evaluation points
#     as XMatrix rows instead of columns) followed by a NULL dereference in
#     MakeMeshPlot() on the failed per-transform result.
#
#  Verifies that --FVMesh now runs to completion on the YagiUdaAntennas
#  DipoleAntenna example, writes <FileBase>.Hemisphere.pp containing the
#  PPOptions header and all six data views with finite values, and that the
#  --ZParameters frequency sweep (whose loop previously read one entry past
#  the end of the frequency list) completes with the correct number of rows.

import math
import os
import re
import subprocess
import sys
import tempfile


def run_cmd(cmd, cwd, mesh_path=None):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
    if mesh_path:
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


def assert_finite(label, values):
    for v in values:
        if not math.isfinite(v):
            raise AssertionError(f"{label}: non-finite value {v}")


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-rf> <YagiUdaAntennas-example-dir>\n")
        return 1
    scuff_rf = os.path.abspath(sys.argv[1])
    example_dir = os.path.abspath(sys.argv[2])

    geo_file = os.path.join(example_dir, "scuffgeoFiles", "DipoleAntenna_Medium.scuffgeo")
    port_file = os.path.join(example_dir, "portFiles", "Dipole.ports")
    pc_file = os.path.join(example_dir, "portcurrentFiles", "Dipole.portcurrents")
    fv_mesh = os.path.join(example_dir, "mshFiles", "Hemisphere.msh")
    for path in (geo_file, port_file, pc_file, fv_mesh):
        if not os.path.isfile(path):
            raise AssertionError(f"Missing example input file: {path}")

    with tempfile.TemporaryDirectory(prefix="scuff-rf-test.") as tmp:
        # SCUFF_MESH_PATH must contain the antenna mesh referenced by the
        # .scuffgeo file; outputs (including the scuff-rf log) go to tmp.
        mesh_path = os.path.join(example_dir, "mshFiles")

        #--------------------------------------------------------------
        # Part 1: --FVMesh field-pattern run (the issue #231 scenario).
        #--------------------------------------------------------------
        file_base = os.path.join(tmp, "RF231")
        run_cmd(
            [
                scuff_rf,
                "--geometry", geo_file,
                "--portfile", port_file,
                "--portcurrentFile", pc_file,
                "--FVMesh", fv_mesh,
                "--FileBase", file_base,
            ],
            cwd=tmp, mesh_path=mesh_path,
        )

        # Output file must be <FileBase>.<FVMeshBase>.pp.  Historically this
        # run aborted at startup trying to open the PPOptions string as a
        # transformation file, and once unblocked produced no output because
        # RFFluxMDF returned a wrong-size DataMatrix.
        pp_file = file_base + ".Hemisphere.pp"
        if not os.path.isfile(pp_file):
            raise AssertionError(f"FVMesh visualization file not created: {pp_file}")
        with open(pp_file, encoding="utf-8") as f:
            pp_content = f.read()

        # The GMSH post-processing options must be written into the file.
        if "View.Light" not in pp_content or "View.Visible" not in pp_content:
            raise AssertionError("PPOptions missing from FVMesh .pp file")
        for view in ('"Ex"', '"Ey"', '"Ez"', '"|E|"', '"|H|"', '"Radial Poynting flux"'):
            if f'View {view}' not in pp_content:
                raise AssertionError(f"Data view {view} missing from FVMesh .pp file")

        # All plotted triangle values must be finite, and the field data must
        # not be identically zero (the port is driven with unit current).
        values = [
            float(item)
            for group in re.findall(r"\{([^}\n]*)\}", pp_content)
            for item in group.split(",")
        ]
        if not values:
            raise AssertionError("No plotted data values found in FVMesh .pp file")
        assert_finite("FVMesh plotted data", values)
        if all(v == 0.0 for v in values):
            raise AssertionError("All FVMesh plotted data values are zero")

        #--------------------------------------------------------------
        # Part 2: --ZParameters frequency sweep.  The sweep loop previously
        # read one entry past the end of the frequency vector on the final
        # iteration (heap-buffer-overflow, ASan-detectable).
        #--------------------------------------------------------------
        freqs = ["3.2", "4.0"]
        run_cmd(
            [
                scuff_rf,
                "--geometry", geo_file,
                "--portfile", port_file,
                "--ZParameters",
                "--frequency", freqs[0],
                "--frequency", freqs[1],
            ],
            cwd=tmp, mesh_path=mesh_path,
        )

        # Note: without --FileBase, scuff-rf derives the .zparms filename from
        # the geometry file basename and writes it to the working directory.
        z_file = os.path.join(
            tmp, os.path.basename(geo_file).replace(".scuffgeo", "") + ".zparms"
        )
        if not os.path.isfile(z_file):
            raise AssertionError(f"Z-parameters file not created: {z_file}")
        rows = []
        with open(z_file, encoding="utf-8") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                fields = [float(x) for x in line.split()]
                assert_finite("Z-parameters", fields)
                rows.append(fields)
        if len(rows) != len(freqs):
            raise AssertionError(f"Expected {len(freqs)} Z-parameter rows, got {len(rows)}")
        for freq, row in zip(freqs, rows):
            if not math.isclose(row[0], float(freq), rel_tol=1e-6):
                raise AssertionError(f"Z-parameter row frequency {row[0]} != {freq}")
            if row[1] == 0.0 and row[2] == 0.0:
                raise AssertionError(f"Z11 at f={freq} is identically zero")

        #--------------------------------------------------------------
        # Part 3: upstream issue #234 — running --ZParameters/--SParameters in
        # a read-only directory previously segfaulted in setvbuf(NULL, ...)
        # because CreateUniqueFile() returned NULL unchecked.  It must now exit
        # cleanly with an explicit file-open diagnostic, and passing --FileBase
        # pointing to a writable directory must succeed from the same read-only
        # working directory.
        #--------------------------------------------------------------
        ro_dir = os.path.join(tmp, "readonly")
        out_dir = os.path.join(tmp, "writable_out")
        os.makedirs(ro_dir)
        os.makedirs(out_dir)
        os.chmod(ro_dir, 0o555)
        try:
            env = dict(os.environ)
            env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "2")
            env["SCUFF_MESH_PATH"] = mesh_path
            proc = subprocess.run(
                [
                    scuff_rf,
                    "--geometry", geo_file,
                    "--portfile", port_file,
                    "--ZParameters", "--SParameters",
                    "--frequency", "3.2",
                ],
                cwd=ro_dir, env=env,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            if proc.returncode <= 0:
                raise AssertionError(
                    f"Expected clean nonzero exit in read-only dir, got {proc.returncode}:\n{proc.stdout}"
                )
            if "could not open file" not in proc.stdout:
                raise AssertionError(
                    f"Expected 'could not open file' diagnostic in read-only dir, got:\n{proc.stdout}"
                )

            ro_base = os.path.join(out_dir, "FromRO")
            run_cmd(
                [
                    scuff_rf,
                    "--geometry", geo_file,
                    "--portfile", port_file,
                    "--ZParameters", "--SParameters",
                    "--frequency", "3.2",
                    "--FileBase", ro_base,
                ],
                cwd=ro_dir, mesh_path=mesh_path,
            )
            for ext in (".zparms", ".sparms"):
                path = ro_base + ext
                if not os.path.isfile(path):
                    raise AssertionError(f"Output file not created with --FileBase: {path}")
                with open(path, encoding="utf-8") as f:
                    data_rows = [
                        [float(x) for x in ln.split()]
                        for ln in f if ln.strip() and not ln.startswith("#")
                    ]
                if len(data_rows) != 1:
                    raise AssertionError(f"Expected 1 row in {path}, got {len(data_rows)}")
                assert_finite(path, data_rows[0])
        finally:
            os.chmod(ro_dir, 0o755)

    print("TestScuffRF: all checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
