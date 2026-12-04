#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #115: scuff-neq --PlotFlux produced
# no visualization files when the PFT method was --EMTPFT (the EMT branch
# of GetSIFlux never set the flux-file name, and GetEMTPFTMatrix had no
# per-edge output at all); scuff-scatter --PFTFile --PlotPFTFlux had the
# same gap (WritePFTFile goes through GetPFTMatrix).
#
# Verifies, on a two-body geometry:
#  1. scuff-neq --EMTPFT --PlotFlux writes one .PFTFlux.pp file per
#     (source, destination) surface pair, containing all 8 PFT views.
#  2. The .SIFlux totals computed with --PlotFlux match the totals of a
#     run without --PlotFlux (up to OpenMP reduction-order noise).
#  3. The pre-existing --OPFT --PlotFlux path still produces its files.
#  4. scuff-scatter --PFTFile --PlotPFTFlux writes the EMT flux plot
#     file with all 8 PFT views, and the .pft totals match the run
#     without --PlotPFTFlux.

import math
import os
import re
import subprocess
import sys
import tempfile


# Closed unit-radius regular octahedron with consistent outward-pointing normals
# (6 vertices, 8 triangular panels, 12 edges -> 24 RWG BFs per dielectric body).
OCTAHEDRON_MSH = """\
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
6
1  1.0  0.0  0.0
2 -1.0  0.0  0.0
3  0.0  1.0  0.0
4  0.0 -1.0  0.0
5  0.0  0.0  1.0
6  0.0  0.0 -1.0
$EndNodes
$Elements
8
1 2 2 1 1 1 3 5
2 2 2 1 1 3 2 5
3 2 2 1 1 2 4 5
4 2 2 1 1 4 1 5
5 2 2 1 1 3 1 6
6 2 2 1 1 2 3 6
7 2 2 1 1 4 2 6
8 2 2 1 1 1 4 6
$EndElements
"""

GEO = """\
OBJECT SphereA
	MESHFILE Oct.msh
	MATERIAL CONST_EPS_4+1i
ENDOBJECT

OBJECT SphereB
	MESHFILE Oct.msh
	MATERIAL CONST_EPS_4+1i
	DISPLACED 3 0 0
ENDOBJECT
"""

VIEWS = ("PAbs", "PScat", "FX", "FY", "FZ", "TX", "TY", "TZ")


def run_cmd(cmd, cwd):
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def count_views(path):
    """Return set of view names 'Xyz(omega)' in a GMSH .pp file."""
    names = set()
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            match = re.match(r'View "([A-Za-z]+\([0-9.e+-]+\))"', line)
            if match:
                names.add(match.group(1))
    return names


def parse_siflux(path):
    """Return dict keyed by (source, dest) -> list[float] (8 PFT columns)."""
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            ss = parts[2]
            rows[(int(ss[0]), int(ss[1]))] = [float(x) for x in parts[3:]]
    return rows


def assert_close(label, got, expected, rtol, atol):
    for i, (g, e) in enumerate(zip(got, expected)):
        if not math.isfinite(g) or not math.isfinite(e):
            raise AssertionError(f"{label}[{i}]: non-finite value got={g}, expected={e}")
        if abs(g - e) > atol + rtol * max(abs(g), abs(e)):
            raise AssertionError(
                f"{label}[{i}]: got {g:.10e}, expected {e:.10e}"
            )


def parse_pft_rows(path):
    """Return list of 8-float PFT rows from a scuff-scatter .pft file."""
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([float(x) for x in line.split()[3:]])
    return rows


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-neq> <scuff-scatter>\n")
        return 2

    scuff_neq = os.path.abspath(sys.argv[1])
    scuff_scatter = os.path.abspath(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="scuff-neq-plotflux-test-") as tmp:
        with open(os.path.join(tmp, "Oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)
        geo = os.path.join(tmp, "TwoOcta.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(GEO)

        common = [scuff_neq, "--geometry", geo, "--Omega", "0.1"]

        # 1. EMT with --PlotFlux must write the flux plot files (#115)
        run_cmd(common + ["--EMTPFT", "--PlotFlux", "--FileBase", "plot"], tmp)
        for src in (1, 2):
            for dst in (1, 2):
                path = os.path.join(tmp, f"TwoOcta.Sphere{chr(64+src)}ToSphere{chr(64+dst)}.PFTFlux.pp")
                if not os.path.exists(path):
                    raise AssertionError(f"missing flux plot file {path}")
                views = count_views(path)
                for name in VIEWS:
                    if not any(v.startswith(name + "(") for v in views):
                        raise AssertionError(f"{path}: missing view {name}")

        # 2. plotted totals match the unplotted totals
        run_cmd(common + ["--EMTPFT", "--FileBase", "noplot"], tmp)
        plotted = parse_siflux(os.path.join(tmp, "plot.SIFlux.EMTPFT"))
        unplotted = parse_siflux(os.path.join(tmp, "noplot.SIFlux.EMTPFT"))
        if set(plotted) != set(unplotted):
            raise AssertionError("SIFlux (source,dest) rows differ between runs")
        for key, vals in plotted.items():
            assert_close(f"SIFlux row {key}", vals, unplotted[key], rtol=1e-6, atol=1e-12)
            if abs(vals[0]) < 1e-30:
                raise AssertionError(f"SIFlux row {key}: vanishing absorbed power")

        # 3. the pre-existing OPFT plot path still works
        run_cmd(common + ["--OPFT", "--PlotFlux", "--FileBase", "opft"], tmp)
        path = os.path.join(tmp, "TwoOcta.SphereAToSphereB.PFTFlux.pp")
        views = count_views(path)
        for name in VIEWS:
            if not any(v.startswith(name + "(") for v in views):
                raise AssertionError(f"OPFT run: {path}: missing view {name}")

        # 4. scuff-scatter --PFTFile --PlotPFTFlux writes the EMT flux
        #    plots (via GetPFTMatrix's per-surface GetPFT path), and the
        #    plotted totals match the unplotted run
        sc_common = [scuff_scatter, "--geometry", geo, "--Omega", "0.1",
                     "--pwDirection", "0", "0", "1",
                     "--pwPolarization", "1", "0", "0"]
        run_cmd(sc_common + ["--PFTFile", "scatter.pft", "--PlotPFTFlux"], tmp)
        run_cmd(sc_common + ["--PFTFile", "scatter_noplot.pft"], tmp)
        path = os.path.join(tmp, "scatter.pft.pp")
        if not os.path.exists(path):
            raise AssertionError(f"missing scuff-scatter EMT flux plot file {path}")
        views = count_views(path)
        for name in VIEWS:
            if not any(v.startswith(name + "(") for v in views):
                raise AssertionError(f"scuff-scatter EMT run: {path}: missing view {name}")
        plotted = parse_pft_rows(os.path.join(tmp, "scatter.pft"))
        unplotted = parse_pft_rows(os.path.join(tmp, "scatter_noplot.pft"))
        if len(plotted) != len(unplotted) or not plotted:
            raise AssertionError("scuff-scatter .pft row count differs between runs")
        for n, (prow, urow) in enumerate(zip(plotted, unplotted)):
            assert_close(f"scatter .pft row {n}", prow, urow, rtol=1e-6, atol=1e-12)
        if abs(plotted[0][0]) < 1e-30:
            raise AssertionError("scuff-scatter .pft: vanishing absorbed power")

    print("PASSED: ScuffNEQPlotFlux regression tests (upstream issue #115)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
