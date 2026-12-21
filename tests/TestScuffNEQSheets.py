#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #117: scuff-neq support for
# SURFACE_IMPEDANCE sheets as thermal sources.  One-region surfaces with a
# finite SURFACE_IMPEDANCE were previously skipped as thermal sources
# together with true PECs (IsActiveSource); they are now active sources
# whose fluctuation-dissipation correlation is the symmetrized impedance
# term of their BEM self-block (the sheet counterpart of the interior-medium
# Sym(TInt) volume-body rule; Rodriguez, Reid & Johnson, PRB 88, 054305).
#
# The dressed-Rytov trace formulas for one-region surfaces are validated
# here for the EMT method only (the OPFT and DSI/SRFlux trace machinery
# does not yet support sheet thermal sources; the last check verifies that
# scuff-neq rejects those combinations instead of returning wrong numbers).
#
# Checks:
#  1. Sheet + lossy dielectric octahedron (--EMTPFT): reciprocity of the
#     (1,2)/(2,1) absorbed-power rows, PRad = -PAbs on every row, negative
#     self rows and positive cross rows.
#  2. Two identical parallel sheets: reciprocity, antisymmetry of the
#     z-force rows (FZ(1,2) = -FZ(2,1)), positive transfer.
#  3. Lossless sheet (Zeta = 3i, Re(Zeta)=0): all thermal PFT rows are
#     exactly zero (no dissipation -> no fluctuation-dissipation emission),
#     while the same sheet still scatters deterministically in scuff-scatter
#     and does so differently from a true PEC plate.
#  4. PEC-limit sheet (Zeta = 1e-6): thermal emission vanishes relative to
#     the resistive case, and its deterministic scattering matches a true
#     PEC plate.
#  5. Unsupported method/option rejection for sheet geometries, while
#     sheet-free geometries still accept all methods.

import math
import os
import subprocess
import sys
import tempfile


# 1x1 square sheet in the z=0 plane, normal +z (open surface, n=3 panels
# per side -> 18 panels).  Structured triangulation with alternating
# diagonals.
def plate_mesh(n=3):
    nodes = {}
    elems = []

    def node(x, y):
        key = (round(x, 12), round(y, 12))
        if key not in nodes:
            nodes[key] = len(nodes) + 1
        return nodes[key]

    for i in range(n):
        for j in range(n):
            p00 = node(i / n, j / n)
            p10 = node((i + 1) / n, j / n)
            p01 = node(i / n, (j + 1) / n)
            p11 = node((i + 1) / n, (j + 1) / n)
            if (i + j) % 2 == 0:
                elems += [(p00, p10, p11), (p00, p11, p01)]
            else:
                elems += [(p00, p10, p01), (p10, p11, p01)]

    out = ["$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n", f"{len(nodes)}\n"]
    for key, idx in sorted(nodes.items(), key=lambda kv: kv[1]):
        out.append(f"{idx}  {key[0]:.12g}  {key[1]:.12g}  0\n")
    out.append("$EndNodes\n$Elements\n")
    out.append(f"{len(elems)}\n")
    for ne, e in enumerate(elems, start=1):
        out.append(f"{ne} 2 2 1 1 {e[0]} {e[1]} {e[2]}\n")
    out.append("$EndElements\n")
    return "".join(out)


# Closed unit-radius regular octahedron with consistent outward-pointing
# normals (6 vertices, 8 triangular panels, 12 edges), as in the other
# scuff-neq tests.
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


def sheet_surface(zeta):
    zline = f"  SURFACE_IMPEDANCE {zeta}\n" if zeta is not None else ""
    return f"SURFACE Sheet\n  MESHFILE plate.msh\n  REGIONS EXTERIOR\n{zline}ENDSURFACE\n"


def sheet_oct_geo(zeta):
    return (
        sheet_surface(zeta)
        + "\nOBJECT Octa\n  MESHFILE oct.msh\n  MATERIAL CONST_EPS_2+0.5i\n"
          "  DISPLACED 0 0 1.5\nENDOBJECT\n"
    )


TWO_SHEET_GEO = (
    sheet_surface("1+1i")
    + "\nSURFACE Sheet2\n  MESHFILE plate.msh\n  REGIONS EXTERIOR\n"
      "  SURFACE_IMPEDANCE 1+1i\n  DISPLACED 0 0 1.0\nENDSURFACE\n"
)


def run_cmd(cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def run_expect_fail(cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True)
    if proc.returncode == 0:
        raise AssertionError(f"Expected nonzero exit for: {' '.join(cmd)}")
    return proc.stdout + proc.stderr


def parse_siflux(path):
    """dict keyed by (source, dest) -> list[float] (8 PFT columns)."""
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


def parse_pft(path):
    """single-row .pft -> list[float] (8 PFT columns; .pft rows are
    'omega label PAbs PScat FX FY FZ TX TY TZ')."""
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            return [float(x) for x in line.split()[2:]]
    raise AssertionError(f"no data row in {path}")


def assert_close(label, got, expected, rtol, atol=0.0):
    tol = atol + rtol * max(abs(got), abs(expected))
    if not math.isfinite(got) or not math.isfinite(expected):
        raise AssertionError(f"{label}: non-finite got={got}, expected={expected}")
    if abs(got - expected) > tol:
        raise AssertionError(f"{label}: got {got:.10e}, expected {expected:.10e}")


def main():
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-neq> <scuff-scatter>\n")
        return 2

    scuff_neq = os.path.abspath(sys.argv[1])
    scuff_scatter = os.path.abspath(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="scuff-neq-sheets-test-") as tmp:
        with open(os.path.join(tmp, "plate.msh"), "w", encoding="utf-8") as f:
            f.write(plate_mesh(3))
        with open(os.path.join(tmp, "oct.msh"), "w", encoding="utf-8") as f:
            f.write(OCTAHEDRON_MSH)

        # ------------------------------------------------------------------
        # 1. sheet source + lossy dielectric body: reciprocity and PFT signs
        # ------------------------------------------------------------------
        geo = os.path.join(tmp, "SheetOct.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(sheet_oct_geo("1+1i"))
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--EMTPFT", "--FileBase", "shoct"], tmp)
        rows = parse_siflux(os.path.join(tmp, "shoct.SIFlux.EMTPFT"))
        if set(rows) != {(1, 1), (1, 2), (2, 1), (2, 2)}:
            raise AssertionError(f"missing SIFlux rows: {sorted(rows)}")
        assert_close("reciprocity PAbs(1,2) vs (2,1)",
                     rows[(1, 2)][0], rows[(2, 1)][0], rtol=1e-6)
        for key, vals in rows.items():
            assert_close(f"row {key}: PRad vs -PAbs", vals[1], -vals[0], rtol=1e-9)
            if key[0] == key[1]:
                if vals[0] >= 0.0:
                    raise AssertionError(f"row {key}: self PAbs should be negative")
            else:
                if vals[0] <= 0.0:
                    raise AssertionError(f"row {key}: cross PAbs should be positive")
        pabs_resistive = abs(rows[(1, 1)][0])

        # ------------------------------------------------------------------
        # 2. two identical parallel sheets: reciprocity and force antisymmetry
        # ------------------------------------------------------------------
        geo = os.path.join(tmp, "TwoSheets.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(TWO_SHEET_GEO)
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--EMTPFT", "--FileBase", "two"], tmp)
        rows = parse_siflux(os.path.join(tmp, "two.SIFlux.EMTPFT"))
        assert_close("two sheets: reciprocity PAbs(1,2) vs (2,1)",
                     rows[(1, 2)][0], rows[(2, 1)][0], rtol=1e-6)
        assert rows[(1, 2)][0] > 0.0, "two sheets: PAbs(1,2) should be positive"
        assert_close("two sheets: FZ(1,2) vs -FZ(2,1)",
                     rows[(1, 2)][4], -rows[(2, 1)][4], rtol=1e-6)
        if rows[(1, 2)][4] == 0.0:
            raise AssertionError("two sheets: vanishing z-force")

        # ------------------------------------------------------------------
        # 3. lossless sheet: exactly zero thermal emission, nonzero
        #    deterministic scattering (different from a PEC plate)
        # ------------------------------------------------------------------
        geo = os.path.join(tmp, "SheetLossless.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(sheet_oct_geo("3i"))
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--EMTPFT", "--FileBase", "ll"], tmp)
        rows = parse_siflux(os.path.join(tmp, "ll.SIFlux.EMTPFT"))
        # rows sourced by the lossless sheet vanish identically (its
        # fluctuation correlation is proportional to Re(Zeta) = 0)
        for key in ((1, 1), (1, 2)):
            for nq, val in enumerate(rows[key]):
                if abs(val) > 1e-30:
                    raise AssertionError(
                        f"lossless sheet source row {key} column {nq}: "
                        f"{val:.6e} != 0"
                    )
        # the lossless sheet also absorbs nothing from the lossy body;
        # the trace-mode residue here is the finite-basis extinction
        # artifact (~1e-12 for this geometry)
        if abs(rows[(2, 1)][0]) > 1e-9:
            raise AssertionError(
                f"lossless sheet absorbs from lossy body: "
                f"PAbs(2,1) = {rows[(2, 1)][0]:.6e}"
            )

        sc_common = [scuff_scatter, "--geometry", geo, "--Omega", "0.3",
                     "--pwDirection", "0", "0", "1",
                     "--pwPolarization", "1", "0", "0"]
        run_cmd(sc_common + ["--PFTFile", "ll.pft", "--FileBase", "ll"], tmp)
        pscat_ll = parse_pft(os.path.join(tmp, "ll.pft"))[1]
        if abs(pscat_ll) < 1e-30:
            raise AssertionError("lossless sheet: vanishing deterministic PScat")

        geo = os.path.join(tmp, "SheetPEC.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(sheet_oct_geo(None))
        sc_common = [scuff_scatter, "--geometry", geo, "--Omega", "0.3",
                     "--pwDirection", "0", "0", "1",
                     "--pwPolarization", "1", "0", "0"]
        run_cmd(sc_common + ["--PFTFile", "pec.pft", "--FileBase", "pec"], tmp)
        pft_pec = parse_pft(os.path.join(tmp, "pec.pft"))
        if abs(pscat_ll - pft_pec[1]) < 0.05 * abs(pft_pec[1]):
            raise AssertionError(
                f"lossless sheet PScat {pscat_ll:.6e} too close to the PEC "
                f"plate's {pft_pec[1]:.6e}: SURFACE_IMPEDANCE appears inert"
            )

        # ------------------------------------------------------------------
        # 4. PEC-limit sheet: vanishing thermal emission, PEC-like scattering
        # ------------------------------------------------------------------
        geo = os.path.join(tmp, "SheetZtiny.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write(sheet_oct_geo("1e-6"))
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--EMTPFT", "--FileBase", "zt"], tmp)
        rows = parse_siflux(os.path.join(tmp, "zt.SIFlux.EMTPFT"))
        pabs_ztiny = abs(rows[(1, 1)][0])
        if pabs_ztiny > 1e-4 * pabs_resistive:
            raise AssertionError(
                f"PEC-limit sheet emission {pabs_ztiny:.6e} not vanishing "
                f"(resistive reference {pabs_resistive:.6e})"
            )
        sc_common = [scuff_scatter, "--geometry", geo, "--Omega", "0.3",
                     "--pwDirection", "0", "0", "1",
                     "--pwPolarization", "1", "0", "0"]
        run_cmd(sc_common + ["--PFTFile", "zt.pft", "--FileBase", "zt"], tmp)
        pft_zt = parse_pft(os.path.join(tmp, "zt.pft"))
        for nq in (1, 2, 3, 4, 5, 6, 7):  # PScat and forces match true PEC
            assert_close(f"PEC-limit sheet column {nq} vs PEC plate",
                         pft_zt[nq], pft_pec[nq], rtol=1e-2)

        # ------------------------------------------------------------------
        # 5. unsupported method / option rejection for sheet geometries,
        #    while sheet-free geometries still accept all methods
        # ------------------------------------------------------------------
        geo = os.path.join(tmp, "SheetOct.scuffgeo")
        for args in (
            ["--OPFT"],
            ["--DSIPoints", "50"],
            ["--DSIMesh", "plate.msh"],
            ["--EMTPFT", "--EPFile", "ep.dat"],
        ):
            with open(os.path.join(tmp, "ep.dat"), "w", encoding="utf-8") as f:
                f.write("0.25 0.25 0.5\n")
            out = run_expect_fail(
                [scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--FileBase", "guard"] + args, tmp)
            if "SURFACE_IMPEDANCE" not in out:
                raise AssertionError(
                    f"guard rejection for {' '.join(args)} lacks explanation:\n{out}"
                )

        geo = os.path.join(tmp, "OctaOnly.scuffgeo")
        with open(geo, "w", encoding="utf-8") as f:
            f.write("OBJECT Octa\n  MESHFILE oct.msh\n  MATERIAL CONST_EPS_2+0.5i\n"
                    "ENDOBJECT\n")
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--OPFT", "--FileBase", "noSheetOPFT"], tmp)
        run_cmd([scuff_neq, "--geometry", geo, "--Omega", "0.3",
                 "--DSIPoints", "50", "--FileBase", "noSheetDSI"], tmp)

    print("PASSED: ScuffNEQSheets regression tests (upstream issue #117)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
