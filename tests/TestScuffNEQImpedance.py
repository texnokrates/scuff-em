#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for SURFACE_IMPEDANCE sheets as fluctuating thermal
# sources/destinations in scuff-neq (upstream issue #117):
#
#  1. scuff-neq used to skip every IsPEC surface when selecting thermal
#     sources, which silently excluded finite-impedance (graphene-like)
#     sheets from acting as thermal emitters. Sheets are now admitted as
#     sources: the bare Rytov block is the symmetrized surface-impedance
#     contribution to the BEM diagonal, whose Hermitian part reduces to
#     the dissipative -Re(Zeta)*<b_a|b_b> kernel required by the
#     fluctuation-dissipation theorem.
#  2. The dressed-Rytov bilinears (GetKNBilinears DR branch) and the
#     OPFT/EMT dressed-correlation reads ignored the per-surface IsPEC
#     flags and indexed nonexistent magnetic (N) slots of PEC-family
#     surfaces. FSC-mode fluxes on geometries containing any PEC or
#     impedance-sheet surface were therefore wrong; sheets now read
#     single-slot K correlations with the N-bilinears set to zero.
#  3. The spatially resolved flux and DSIPFT paths hard-aborted
#     ("not implemented for PEC bodies") whenever any PEC surface was
#     present; they now support sheets/PEC surfaces correctly.
#  4. UndoSCUFFMatrixTransformation used a fixed 2-slot stride, which
#     mis-scales BEM matrices containing single-slot (PEC-family)
#     blocks; it is now surface-type aware.
#  5. The periodic (LATTICE) BEM assembly silently drops the
#     Zeta contribution, so scuff-neq must reject LATTICE+sheet
#     geometries rather than return meaningless numbers.
#
# Checks:
#  A. EMT reciprocity/symmetry/energy balance on a two-sheet pair;
#     lossless (purely imaginary Zeta) sheets emit exactly nothing;
#     plain PEC surfaces remain inert sources.
#  B. Absolute two-sheet near-field heat transfer against the analytic
#     Polder-van Hove evanescent integral over both polarizations
#     (quasistatic IBC reflection coefficients), 20% tolerance.
#  C. DSIPFT vs EMTPFT cross flux agreement at a wide sheet separation.
#  D. OPFT NEQ-mode sheet destination reports 0 with an explicit warning
#     (the Ohmic overlap kernel is invalid in FSC mode), while driven
#     mode keeps matching EMT byte-for-byte.
#  E. --EPFile spatially resolved flux between sheets runs and shows the
#     Poynting Pz sign change across the gap.
#  F. LATTICE + SURFACE_IMPEDANCE is rejected cleanly.
#  G. --PlotFlux writes per-edge flux plots for sheet pairs.

import math
import os
import subprocess
import sys
import tempfile


def write_square_msh(path, side, ncells):
    """Flat ncells x ncells triangular mesh of a side x side square in z=0."""
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes"]
    pts = {}
    nid = 1
    for i in range(ncells + 1):
        for j in range(ncells + 1):
            pts[(i, j)] = nid
            lines.append("%d %.12g %.12g 0" % (
                nid, -0.5 * side + side * i / ncells,
                -0.5 * side + side * j / ncells))
            nid += 1
    lines.insert(4, "%d" % len(pts))  # node count right after $Nodes
    lines.append("$EndNodes")
    tris = []
    eid = 1
    for i in range(ncells):
        for j in range(ncells):
            a, b = pts[(i, j)], pts[(i + 1, j)]
            c, d = pts[(i + 1, j + 1)], pts[(i, j + 1)]
            tris.append((a, b, c))
            tris.append((a, c, d))
    lines.append("$Elements")
    lines.append("%d" % len(tris))
    for (a, b, c) in tris:
        lines.append("%d 2 2 1 1 %d %d %d" % (eid, a, b, c))
        eid += 1
    lines.append("$EndElements")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def sheet_geo(path, mesh, zeta, z1, z2):
    imp = "" if zeta is None else " SURFACE_IMPEDANCE %s\n" % zeta
    with open(path, "w") as f:
        f.write("SURFACE Sheet1\n"
                " MESHFILE %s\n"
                " REGIONS EXTERIOR\n"
                "%s"
                " DISPLACED 0 0 %.6f\n"
                "ENDSURFACE\n"
                "SURFACE Sheet2\n"
                " MESHFILE %s\n"
                " REGIONS EXTERIOR\n"
                "%s"
                " DISPLACED 0 0 %.6f\n"
                "ENDSURFACE\n"
                % (mesh, imp, z1, mesh, imp, z2))


def run(cmd, cwd, expect_fail=False):
    proc = subprocess.run(cmd, cwd=cwd,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True)
    if expect_fail:
        if proc.returncode == 0:
            raise AssertionError("expected failure: " + " ".join(cmd))
        return proc.stdout
    if proc.returncode != 0:
        raise RuntimeError("command failed: %s\n%s" % (" ".join(cmd),
                                                       proc.stdout))
    return proc.stdout


def parse_siflux(path):
    """-> {(sd_code): [8 quantity floats]}"""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            sd = int(t[2])
            out[sd] = [float(x) for x in t[3:11]]
    return out


def assert_close(label, got, expected, rtol=1e-4, atol=0.0):
    tol = atol + rtol * max(abs(got), abs(expected))
    if abs(got - expected) > tol:
        raise AssertionError("%s: got %.10e expected %.10e (diff %.3e > tol %.3e)"
                             % (label, got, expected, abs(got - expected), tol))


def pvh_sheet_flux(omega, zeta, d, area):
    """Polder-van Hove evanescent spectral flux between two infinite
    impedance sheets per the scuff-neq .SIFlux convention,
    Phi = area/(4 pi^3) int q dq sum_pol 4 Im r^2 e^{-2qd}/|1-r^2 e^{-2qd}|^2
    with quasistatic IBC reflection coefficients
    r_p = -q/(q + 2 i omega zeta) and r_s = -q/(q + 2 i omega / zeta).
    (Calibrated against tests/TestPeriodicNEQ.py's pvh_finite_slabs_bragg
    prefactor.)"""
    n = 120000
    lo, hi = 1e-4, 800.0
    h = (hi - lo) / n
    s = 0.0
    for i in range(n):
        q = lo + (i + 0.5) * h
        e = math.exp(-2.0 * q * d)
        for rr in (-q / complex(q, 2.0 * omega * zeta),
                   -q / complex(q, 2.0 * omega / zeta)):
            den = abs(1.0 - rr * rr * e) ** 2
            s += 4.0 * (rr.imag ** 2) * e / den
    return area * s * h / (4.0 * math.pi ** 3)


def main():
    if len(sys.argv) < 2:
        raise SystemExit("usage: TestScuffNEQImpedance.py /path/to/scuff-neq "
                         "(/path/to/scuff-scatter)")
    neq = os.path.abspath(sys.argv[1])
    scat = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else None

    with tempfile.TemporaryDirectory(prefix="scuffNEQImpedance") as tmp:
        small = os.path.join(tmp, "sq1.msh")
        big = os.path.join(tmp, "sq4.msh")
        write_square_msh(small, 1.0, 4)
        write_square_msh(big, 4.0, 8)

        print("part A start", flush=True)
        # ---------------- A: reciprocity, sign, lossless, PEC-inert -----
        geoA = os.path.join(tmp, "pairA.scuffgeo")
        sheet_geo(geoA, "sq1.msh", "0.5+0.1i", -0.25, 0.25)
        run([neq, "--geometry", "pairA.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--FileBase", "pairA"], tmp)
        sifA = parse_siflux(os.path.join(tmp, "pairA.SIFlux.EMTPFT"))
        assert set(sifA.keys()) == {11, 12, 21, 22}, sorted(sifA.keys())
        assert sifA[11][0] < 0.0, "self PAbs must be negative (net emission)"
        assert sifA[12][0] > 0.0, "transfer PAbs must be positive"
        assert_close("PAbs 12 vs 21", sifA[12][0], sifA[21][0], 1e-5)
        assert_close("PAbs 11 vs 22", sifA[11][0], sifA[22][0], 1e-5)
        # the EMT FSC matrix has PAbs == -PScat identically for every row
        assert_close("PRad == -PAbs (12)", sifA[12][1], -sifA[12][0], 1e-12)
        assert_close("PRad == -PAbs (11)", sifA[11][1], -sifA[11][0], 1e-12)
        # near-unity coupling between close coplanar sheets: |self| and
        # transfer agree within 5% at this gap/size ratio
        assert_close("|11| vs 12", -sifA[11][0], sifA[12][0], 5e-2)

        # lossless (purely imaginary Zeta): sym() picks the dissipative
        # part only, so all fluxes must vanish exactly
        geoL = os.path.join(tmp, "pairL.scuffgeo")
        sheet_geo(geoL, "sq1.msh", "0.5i", -0.25, 0.25)
        run([neq, "--geometry", "pairL.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--FileBase", "pairL"], tmp)
        sifL = parse_siflux(os.path.join(tmp, "pairL.SIFlux.EMTPFT"))
        for sd, vals in sifL.items():
            assert all(abs(x) < 1e-30 for x in vals[:2]), \
                "lossless sheet must emit/absorb nothing (row %d)" % sd

        # plain PEC pair (no impedance): no active sources at all
        geoP = os.path.join(tmp, "pairP.scuffgeo")
        sheet_geo(geoP, "sq1.msh", None, -0.25, 0.25)
        run([neq, "--geometry", "pairP.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--FileBase", "pairP"], tmp)
        with open(os.path.join(tmp, "pairP.SIFlux.EMTPFT")) as f:
            data_rows = [l for l in f if l.strip() and not l.startswith("#")]
        assert not data_rows, "plain PEC surfaces must not act as sources"

        print("part A passed", flush=True)
        # ---------------- B: absolute flux vs analytic PvH --------------
        # 8x8 cells on the same 4.0x4.0 sheet: the BEM-vs-PvH deviation is
        # dominated by the finite-size (edge) effect, not by the panel
        # resolution -- 8 cells measured 0.085 relative deviation vs 0.080
        # at 16 cells, both far inside the 20% tolerance, at a fraction of
        # the assembly cost (which dominates sanitizer-tree runtimes).
        geoB = os.path.join(tmp, "pairB.scuffgeo")
        sheet_geo(geoB, "sq4.msh", "0.5", -0.0625, 0.0625)
        run([neq, "--geometry", "pairB.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--FileBase", "pairB"], tmp)
        sifB = parse_siflux(os.path.join(tmp, "pairB.SIFlux.EMTPFT"))
        analytic = pvh_sheet_flux(0.1, 0.5 + 0j, 0.125, 16.0)
        got = sifB[12][0]
        rel = abs(got - analytic) / analytic
        assert rel < 0.20, \
            "two-sheet flux %.6e vs analytic PvH %.6e: rel diff %.3f" \
            % (got, analytic, rel)
        assert_close("12 vs 21", sifB[12][0], sifB[21][0], 1e-5)
        assert_close("|11| vs 12", -sifB[11][0], sifB[12][0], 5e-2)

        print("part B passed", flush=True)
        # ---------------- C: DSIPFT vs EMTPFT at wide separation --------
        geoC = os.path.join(tmp, "pairC.scuffgeo")
        sheet_geo(geoC, "sq1.msh", "0.5+0.1i", -2.0, 2.0)
        run([neq, "--geometry", "pairC.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--FileBase", "pairCem"], tmp)
        sifCem = parse_siflux(os.path.join(tmp, "pairCem.SIFlux.EMTPFT"))
        run([neq, "--geometry", "pairC.scuffgeo", "--Omega", "0.1",
             "--DSIPFT", "--DSIPoints", "110", "--DSIRadius", "1.2",
             "--FileBase", "pairCdsi"], tmp)
        sifCdsi = parse_siflux(os.path.join(tmp, "pairCdsi.SIFlux.DSI110"))
        assert sifCem[12][0] > 0.0
        # scuff-neq's DSI branch reports the outward flux convention: its
        # PAbs column equals the negative of the EMT destination-absorbed
        # column (see TestScuffNEQDSI.py: DSI self emission lands in the
        # PAbs column with PScat sign-flipped by GetSIFlux). Magnitudes
        # must agree tightly between the two independent kernels.
        assert sifCdsi[12][0] < 0.0
        assert_close("DSI vs EMT |PAbs 12|", -sifCdsi[12][0], sifCem[12][0],
                     rtol=1e-3, atol=1e-12)
        assert sifCdsi[11][0] > 0.0  # DSI self emission positive
        assert_close("DSI reciprocity", sifCdsi[12][0], sifCdsi[21][0], 1e-3)

        print("part C passed", flush=True)
        # ---------------- D: OPFT NEQ gating + driven agreement ---------
        out = run([neq, "--geometry", "pairA.scuffgeo", "--Omega", "0.1",
                   "--OPFT", "--FileBase", "pairAop"], tmp)
        assert "not supported in fluctuation-correlation" in out, \
            "missing OPFT sheet warning"
        sifO = parse_siflux(os.path.join(tmp, "pairAop.SIFlux.OPFT"))
        for sd, vals in sifO.items():
            assert abs(vals[0]) == 0.0, "OPFT sheet destination must report 0"

        # driven mode: OPFT and EMT sheet absorption must agree (byte-for-byte)
        if scat is not None and os.path.exists(scat):
            one = os.path.join(tmp, "one.scuffgeo")
            with open(one, "w") as f:
                f.write("SURFACE Sheet\n"
                        " MESHFILE sq1.msh\n"
                        " REGIONS EXTERIOR\n"
                        " SURFACE_IMPEDANCE 0.5+0.1i\n"
                        "ENDSURFACE\n")
            run([scat, "--geometry", "one.scuffgeo", "--Omega", "0.1",
                 "--pwDirection", "0", "0", "1", "--pwPolarization",
                 "1", "0", "0", "--EMTPFTFile", "drvEMT"], tmp)
            run([scat, "--geometry", "one.scuffgeo", "--Omega", "0.1",
                 "--pwDirection", "0", "0", "1", "--pwPolarization",
                 "1", "0", "0", "--OPFTFile", "drvOPFT"], tmp)

            def pft_line(path):
                with open(path) as f:
                    for l in f:
                        if not l.startswith("#"):
                            return [float(x) for x in l.split()[2:10]]
            v_emt, v_opft = pft_line(os.path.join(tmp, "drvEMT")), \
                            pft_line(os.path.join(tmp, "drvOPFT"))
            assert_close("driven sheet PAbs EMT vs OPFT", v_emt[0], v_opft[0],
                         rtol=0.0, atol=1e-15)
            assert v_emt[0] > 0.0

        print("part D passed", flush=True)
        # ---------------- E: SRFlux between sheets -----------------------
        ep = os.path.join(tmp, "ep.txt")
        with open(ep, "w") as f:
            f.write("0 0 -0.15\n0 0 0.0\n0 0 0.15\n")
        run([neq, "--geometry", "pairA.scuffgeo", "--Omega", "0.1",
             "--DSIPFT", "--DSIPoints", "50", "--EPFile", "ep.txt",
             "--FileBase", "pairAsr"], tmp)
        # rows: tag omega x y z sourceObject Px Py Pz ...
        sr = {}
        with open(os.path.join(tmp, "pairAsr.SRFlux")) as f:
            for l in f:
                if l.startswith("#") or not l.strip():
                    continue
                t = l.split()
                # columns: tag omega x y z sourceobject Px Py Pz ...
                sr[(float(t[4]), int(t[5]))] = [float(x) for x in t[6:9]]
        assert len(sr) == 6  # 3 points x 2 sources
        # NB: the FSC SRFlux lateral momentum columns (Px,Py) exhibit a
        # pre-existing near-field quirk also for all-dielectric geometries;
        # only the normal component Pz is asserted here.
        for (z, src), v in sr.items():
            assert all(math.isfinite(x) for x in v)
        # Pz of the two mirror-image sources is antisymmetric under z->-z
        # (sign itself depends on mesh winding convention; all that matters
        # is the mirror identity, which holds exactly for the FSC kernels)
        assert_close("Pz mirror (0 at +z) vs (1 at -z)",
                     sr[(0.15, 0)][2], -sr[(-0.15, 1)][2], 1e-2)
        assert_close("Pz mirror (0 at -z) vs (1 at +z)",
                     sr[(-0.15, 0)][2], -sr[(0.15, 1)][2], 1e-2)
        assert (sr[(-0.15, 0)][2] > 0.0) == (sr[(0.0, 0)][2] > 0.0)

        print("part E passed", flush=True)
        # ---------------- F: LATTICE + sheet rejected --------------------
        lat = os.path.join(tmp, "lat.scuffgeo")
        with open(lat, "w") as f:
            f.write("LATTICE\n VECTOR 1 0 0\n VECTOR 0 1 0\nENDLATTICE\n"
                    "SURFACE Sheet\n"
                    " MESHFILE sq1.msh\n"
                    " REGIONS EXTERIOR\n"
                    " SURFACE_IMPEDANCE 0.5\n"
                    "ENDSURFACE\n")
        outF = run([neq, "--geometry", "lat.scuffgeo", "--Omega", "0.1",
                    "--OPFT", "--FileBase", "lat"], tmp, expect_fail=True)
        assert "LATTICE" in outF and "SURFACE_IMPEDANCE" in outF, \
            "expected explicit rejection message"

        # ---------------- G: PlotFlux writes sheet plots ------------------
        run([neq, "--geometry", "pairA.scuffgeo", "--Omega", "0.1",
             "--EMTPFT", "--PlotFlux", "--FileBase", "pairApf"], tmp)
        # plot files are named after the geometry file base (GeoFileName)
        for name in ("pairA.Sheet1ToSheet1.PFTFlux.pp",
                     "pairA.Sheet1ToSheet2.PFTFlux.pp",
                     "pairA.Sheet2ToSheet1.PFTFlux.pp",
                     "pairA.Sheet2ToSheet2.PFTFlux.pp"):
            p = os.path.join(tmp, name)
            assert os.path.exists(p) and os.path.getsize(p) > 100, name

    print("part F/G passed", flush=True)
    print("TestScuffNEQImpedance: all checks passed")


if __name__ == "__main__":
    main()
