#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issue #190 (scuff-rf port files):
#
#  1. Port files written in the syntax documented in the scuff-rf manual
#     -- POSITIVE/NEGATIVE keywords followed by 3N vertex coordinates,
#     as used by all MicrostripDevices example port files -- aborted at
#     startup with "unknown keyword POSITIVE" because the parser only
#     accepted the legacy POBJECT/PSURFACE/PEDGES/PPOLYGON/... keywords.
#
#  2. The documented format also requires: point-defined terminals (a
#     single vertex), terminals spanning multiple geometry surfaces (the
#     CPW.ports negative terminal spans two flank objects), repeated
#     POSITIVE/NEGATIVE lines accumulating into one terminal, and ports
#     with no NEGATIVE line (negative terminal at infinity).
#
#  3. Driving --Moments together with --ZParameters crashed (heap use
#     after free under ASan) because the --Moments panel loops clobbered
#     the 'np' loop variable of the Z-parameter port-row loop, making
#     ZMatrix->SetEntry() write ~TotalPanels rows past the matrix.
#
# Verifies --PlotPorts (parser only) and full --ZParameters / --Moments /
# --EPFile runs on the MicrostripDevices EdgeFedAntenna and CPW examples,
# with finite nonzero results.

import math
import os
import subprocess
import sys
import tempfile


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


def assert_finite(label, values):
    for v in values:
        if not math.isfinite(v):
            raise AssertionError(f"{label}: non-finite value {v}")


def parse_plotports_summary(output):
    """Return {port_index: (positive_edge_count, negative_edge_count)} from
    the per-port summary lines printed by --PlotPorts, e.g.
    ' Port  1, positive edge: 9 edges (perimeter 8.687667e+00)'."""
    summary = {}
    for line in output.splitlines():
        if "positive edge:" in line or "negative edge:" in line:
            fields = line.split()
            port = int(fields[1].rstrip(","))
            counts = summary.setdefault(port, [0, 0])
            counts[0 if "positive edge:" in line else 1] = int(fields[4])
    return {port: (pos, neg) for port, (pos, neg) in summary.items()}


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
    ef_geo = os.path.join(geo_dir, "EFAntenna_L0_Coarse.scuffgeo")
    ef_ports = os.path.join(port_dir, "EFAntenna.ports")
    cpw_geo = os.path.join(geo_dir, "CPW_Coarse.scuffgeo")
    cpw_ports = os.path.join(port_dir, "CPW.ports")
    for path in (ef_geo, ef_ports, cpw_geo, cpw_ports):
        if not os.path.isfile(path):
            raise AssertionError(f"Missing example input file: {path}")

    with tempfile.TemporaryDirectory(prefix="scuff-rf-190-test.") as tmp:
        #--------------------------------------------------------------
        # Part 1: EFAntenna.ports (the file from the issue report) is a
        # line-defined port with no NEGATIVE line.
        #--------------------------------------------------------------
        output = run_cmd(
            [scuff_rf, "--geometry", ef_geo, "--portfile", ef_ports,
             "--PlotPorts"],
            cwd=tmp, mesh_path=mesh_path,
        )
        summary = parse_plotports_summary(output)
        if 1 not in summary or summary[1][0] <= 0:
            raise AssertionError(f"EFAntenna positive terminal has no edges: {summary}")
        if summary[1][1] != 0:
            raise AssertionError(f"EFAntenna negative terminal should be empty: {summary}")
        pp_file = os.path.join(tmp, "EFAntenna_L0_Coarse.ports.pp")
        if not os.path.isfile(pp_file):
            raise AssertionError(f"Port visualization file not created: {pp_file}")

        #--------------------------------------------------------------
        # Part 2: CPW.ports has two ports whose negative terminals each
        # span two geometry surfaces, via repeated NEGATIVE lines.
        #--------------------------------------------------------------
        output = run_cmd(
            [scuff_rf, "--geometry", cpw_geo, "--portfile", cpw_ports,
             "--PlotPorts"],
            cwd=tmp, mesh_path=mesh_path,
        )
        summary = parse_plotports_summary(output)
        if sorted(summary) != [1, 2]:
            raise AssertionError(f"Expected 2 CPW ports, got: {summary}")
        for port, (npos, nneg) in summary.items():
            if npos <= 0 or nneg <= 0:
                raise AssertionError(f"CPW port {port} terminals not populated: {summary}")
        if os.path.isfile(os.path.join(tmp, "CPW_Coarse.ports.pp")) is False:
            raise AssertionError("CPW port visualization file not created")

        #--------------------------------------------------------------
        # Part 3: point-defined terminal (single POSITIVE vertex) at a
        # mesh vertex on the feed base of the antenna, plus the
        # malformed-input diagnostics.
        #--------------------------------------------------------------
        vertex = None
        with open(os.path.join(mesh_path, "EFAntenna_L0_Coarse.msh"),
                  encoding="utf-8") as f:
            msh_lines = f.read().splitlines()
        n_nodes = int(msh_lines[msh_lines.index("$Nodes") + 1])
        for n in range(n_nodes):
            fields = [float(x) for x in
                      msh_lines[msh_lines.index("$Nodes") + 2 + n].split()[1:4]]
            if fields[1] == 0.0 and fields[2] == 0.0:
                vertex = fields
                break
        if vertex is None:
            raise AssertionError("No feed-base vertex found in antenna mesh")

        point_ports = os.path.join(tmp, "PointPort.ports")
        with open(point_ports, "w", encoding="utf-8") as f:
            f.write("PORT\n  POSITIVE %g %g %g\nENDPORT\n" % tuple(vertex))
        output = run_cmd(
            [scuff_rf, "--geometry", ef_geo, "--portfile", point_ports,
             "--PlotPorts"],
            cwd=tmp, mesh_path=mesh_path,
        )
        summary = parse_plotports_summary(output)
        if summary[1][0] <= 0:
            raise AssertionError(f"Point terminal matched no panels: {summary}")

        bad_ports = os.path.join(tmp, "Bad.ports")
        with open(bad_ports, "w", encoding="utf-8") as f:
            f.write("PORT\n  FOOPOLYGON 0 0 0\nENDPORT\n")
        run_cmd_expect_fail(
            [scuff_rf, "--geometry", ef_geo, "--portfile", bad_ports,
             "--PlotPorts"],
            cwd=tmp, mesh_path=mesh_path,
            expect_in_output="unknown keyword FOOPOLYGON",
        )
        with open(bad_ports, "w", encoding="utf-8") as f:
            f.write("PORT\n  POSITIVE 42 0 0\nENDPORT\n")
        run_cmd_expect_fail(
            [scuff_rf, "--geometry", ef_geo, "--portfile", bad_ports,
             "--PlotPorts"],
            cwd=tmp, mesh_path=mesh_path,
            expect_in_output="no mesh vertex found at or near (42,0,0)",
        )

        #--------------------------------------------------------------
        # Part 4: full --ZParameters run on the issue's port file.  The
        # port has an empty negative terminal (at infinity); Z11 must be
        # finite and nonzero.
        #--------------------------------------------------------------
        freqs = ["5.0", "6.0"]
        run_cmd(
            [scuff_rf, "--geometry", ef_geo, "--portfile", ef_ports,
             "--ZParameters", "--frequency", freqs[0], "--frequency", freqs[1]],
            cwd=tmp, mesh_path=mesh_path,
        )
        z_file = os.path.join(tmp, "EFAntenna_L0_Coarse.zparms")
        if not os.path.isfile(z_file):
            raise AssertionError(f"Z-parameters file not created: {z_file}")
        z11 = {}
        with open(z_file, encoding="utf-8") as f:
            rows = 0
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                fields = [float(x) for x in line.split()]
                assert_finite("Z-parameters", fields)
                z11[fields[0]] = (fields[1], fields[2])
                rows += 1
        if rows != len(freqs):
            raise AssertionError(f"Expected {len(freqs)} Z-parameter rows, got {rows}")
        for freq in freqs:
            if z11[float(freq)] == (0.0, 0.0):
                raise AssertionError(f"Z11 at f={freq} is identically zero")

        #--------------------------------------------------------------
        # Part 5: --Moments --ZParameters (the loop-variable clobbering
        # scenario).  The run must complete and Z11 must agree with the
        # Part 4 value at the same frequency.
        #--------------------------------------------------------------
        run_cmd(
            [scuff_rf, "--geometry", ef_geo, "--portfile", ef_ports,
             "--Moments", "--ZParameters", "--frequency", freqs[0]],
            cwd=tmp, mesh_path=mesh_path,
        )
        moments_file = os.path.join(tmp, "EFAntenna_L0_Coarse.zparms.1")
        if not os.path.isfile(moments_file):
            raise AssertionError(f"Moments Z-parameters file not created: {moments_file}")
        with open(moments_file, encoding="utf-8") as f:
            fields = None
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                fields = [float(x) for x in line.split()]
                break
        if fields is None:
            raise AssertionError("Moments Z-parameters file has no data rows")
        assert_finite("Moments Z-parameters", fields)
        ref = z11[float(freqs[0])]
        for got, want in zip(fields[1:3], ref):
            if not math.isclose(got, want, rel_tol=1e-6, abs_tol=1e-9):
                raise AssertionError(
                    f"Z11 with --Moments ({got}) disagrees with plain run ({want})"
                )

        #--------------------------------------------------------------
        # Part 6: radiated fields from user-specified port currents on
        # the multi-surface CPW geometry (per-terminal-surface code).
        #--------------------------------------------------------------
        pc_file = os.path.join(tmp, "CPW.pc")
        with open(pc_file, "w", encoding="utf-8") as f:
            f.write("2.0 1.0 0.0 0.0 0.0\n")
        ep_file = os.path.join(tmp, "CPW.epf")
        with open(ep_file, "w", encoding="utf-8") as f:
            f.write("0 0 20\n0 0 40\n")
        run_cmd(
            [scuff_rf, "--geometry", cpw_geo, "--portfile", cpw_ports,
             "--portcurrentfile", pc_file, "--EPFile", ep_file,
             "--FileBase", os.path.join(tmp, "CPWRad")],
            cwd=tmp, mesh_path=mesh_path,
        )
        fields_file = os.path.join(tmp, "CPWRad.fields")
        if not os.path.isfile(fields_file):
            # CreateUniqueFile() may have suffixed the name
            candidates = [fn for fn in os.listdir(tmp) if fn.startswith("CPWRad.fields")]
            if not candidates:
                raise AssertionError("Radiated-fields file not created")
            fields_file = os.path.join(tmp, candidates[0])
        with open(fields_file, encoding="utf-8") as f:
            n_rows = 0
            for line in f:
                values = [float(x) for x in line.split()]
                assert_finite("radiated fields", values)
                if any(abs(v) > 1e-30 for v in values[3:]):
                    n_rows += 1
        if n_rows == 0:
            raise AssertionError("All radiated-field values are zero")

    print("TestScuffRF190: all checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
