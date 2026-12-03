#!/usr/bin/env python3
# Copyright (C) 2026 M. Nečada
#
# Regression test for upstream issues #237/#229/#180 (scuff-integrate
# aborting on scuff-neq .SIFlux files with "Interp1D: grid must have 2
# or more data points", and silently corrupt results otherwise):
#
#  1. HMatrix::ImportFromText counted non-numeric fields (the
#     geometrical-transform tag string in column 1 of every .SIFlux
#     file written for geometries with named .trans transforms) as
#     columns when sizing the matrix, but skipped them when reading,
#     shifting every subsequent field left by one column.  scuff-
#     integrate then sorted/grouped on data columns instead of
#     (tag, SD index), splitting each (source,dest) frequency sweep
#     into single-row groups and aborting in Interp1D.
#
#  2. HMatrix::Sort's row comparator returned true for rows with equal
#     sort keys, violating std::sort's strict weak ordering (ASan:
#     heap-buffer-overflow inside std::sort); one duplicated frequency
#     in the OmegaFile sufficed to scramble the grouping.
#
#  3. scuff-integrate read each source object's temperature from
#     column SourceObject+1 of the temperature matrix, although
#     SourceObject is 1-based and column 0 is the environment: lower
#     source objects read the WRONG object's temperature (vanishing
#     integrals whenever it equalled the environment temperature),
#     and the highest-index source object read past the end of the
#     matrix (ASan: heap-buffer-overflow; garbage temperatures in
#     plain builds).
#
#  4. The per-destination totals rows were broken: the accumulator was
#     only reset under a condition that can never be true for
#     object-indexed SD values (SD >= 11), totals were printed after
#     the wrong source object, and the totals rows printed the
#     frequency column instead of the transform-tag column.
#
# Verifies .SIFlux autodetection with string and numeric transform
# tags, correct per-pair integrals against the analytic integral of
# the tabulated data, and correct per-destination totals rows.

import math
import os
import subprocess
import sys
import tempfile

HBAROMEGA02 = 9.491145534e-06
BOLTZMANNK = 4.36763e-4


def theta_factor(omega, t):
    if t == 0.0:
        return 0.0
    exp_arg = omega / (BOLTZMANNK * t)
    if exp_arg > 100.0:
        return 0.0
    return omega / (math.exp(exp_arg) - 1.0)


def write_siflux(path, tag, omegas):
    """Write a scuff-neq-style .SIFlux.EMTPFT file (11 columns: tag,
    omega, SD = 10*source+dest, then PAbs/PRad/forces/torques)."""
    with open(path, "w") as f:
        f.write("# scuff-neq synthetic data for TestScuffIntegrate\n")
        f.write("# data file columns: \n")
        f.write("# 1 transform tag\n# 2 omega \n# 3 (sourceSurface,destSurface) \n")
        for q in range(4, 12):
            f.write(f"# {q} flux spectral density\n")
        for omega in omegas:
            for sd in (11, 12, 21, 22):
                pabs = (1.0e-2 * sd) * omega**2
                cols = [
                    pabs,               # PAbs:  A * omega^2
                    -pabs,              # PRad
                    2.0 * omega,        # XForce: omega
                    2.0 * omega,        # YForce
                    3.0 * omega**3,     # ZForce: omega^3
                    4.0,                # XTorque: const
                    4.0,                # YTorque
                    5.0 * omega**3,     # ZTorque: omega^3
                ]
                f.write(f"{tag} {omega:.6e} {sd} ")
                f.write(" ".join(f"{v:+.8e}" for v in cols) + " \n")


def analytic_integral(omega_grid, column_values, temperatures, src):
    """Reference value of scuff-integrate's integral for one data column:
    HBAROMEGA02 * int [Theta(omega,T_src) - Theta(omega,T_env)] * y(omega) domega
    (composite Simpson on the tabulated frequency grid)."""
    t_env, t_src = temperatures[0], temperatures[src]
    total = 0.0
    for n in range(len(omega_grid) - 1):
        a, b = omega_grid[n], omega_grid[n + 1]
        m = (a + b) / 2.0
        h6 = (b - a) / 6.0
        fa = theta_factor(a, t_src) - theta_factor(a, t_env)
        fm = theta_factor(m, t_src) - theta_factor(m, t_env)
        fb = theta_factor(b, t_src) - theta_factor(b, t_env)
        total += h6 * (fa * column_values(a) + 4.0 * fm * column_values(m)
                       + fb * column_values(b))
    return HBAROMEGA02 * total


def run_integrate(scuff_integrate, cwd, args):
    cmd = [scuff_integrate] + args
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n{proc.stdout}")
    return proc.stdout


def read_integrated(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.split())
    return rows


def check_case(scuff_integrate, tmp, tag, temperatures):
    # frequency grid with one duplicated frequency at both ends of the
    # file: duplicates are common in hand-built OmegaFiles and used to
    # trigger std::sort undefined behavior in HMatrix::Sort
    omegas = [0.1 + 0.015 * n for n in range(41)]
    omegas.append(omegas[-1])
    omegas.sort()

    # unique file base per case: scuff-integrate appends to
    # <filebase>.Integrated instead of overwriting it
    data_file = os.path.join(tmp, f"scuffintegrate{tag.replace('.', '')}.SIFlux.EMTPFT")
    write_siflux(data_file, tag, omegas)

    args = [
        "--DataFile", data_file,
        "--Temperature", "0", str(temperatures[0]),
        "--Temperature", "1", str(temperatures[1]),
        "--Temperature", "2", str(temperatures[2]),
    ]
    run_integrate(scuff_integrate, tmp, args)

    # scuff-integrate names its output <filebase>.Integrated, where
    # <filebase> strips only the final extension ("x.SIFlux.EMTPFT"
    # becomes "x.SIFlux.Integrated")
    out_file = data_file.rsplit(".", 1)[0] + ".Integrated"
    if not os.path.exists(out_file):
        raise RuntimeError("scuff-integrate produced no output file")
    rows = read_integrated(out_file)
    # 4 SD-group rows + 2 totals rows = 6 per temperature set
    if len(rows) != 6:
        raise RuntimeError(f"expected 6 data rows in output, got {len(rows)}")

    t_env, t1, t2 = temperatures
    # per-SD analytic values for selected data columns
    # (data col 3 = PAbs: A*omega^2; data col 6 = ZForce: 3*omega^3;
    #  data col 10 = ZTorque: 5*omega^3 -- col_idx counts from 0)
    def expected(sd, col_idx):
        a_pair = 1.0e-2 * sd
        if col_idx == 0:
            f = lambda w: a_pair * w**2
        elif col_idx == 4:
            f = lambda w: 3.0 * w**3
        else:
            f = lambda w: 5.0 * w**3
        src = sd // 10
        return analytic_integral(omegas, f, temperatures, src)

    seen_pairs = set()
    totals = {}
    for fields in rows:
        sd_field, first_int = fields[1], 5
        if sd_field.startswith("0"):
            # totals row for destination object int(sd_field[1])
            dest = int(sd_field[1])
            totals[dest] = [float(v) for v in fields[5:13]]
        else:
            sd = int(sd_field)
            seen_pairs.add(sd)
            vals = [float(v) for v in fields[5:13]]
            for col_idx in (0, 4, 7):
                ref = expected(sd, col_idx)
                got = vals[col_idx]
                if ref == 0.0 or abs(got - ref) > 5e-3 * abs(ref):
                    raise RuntimeError(
                        f"tag {tag!r}: SD={sd} column {col_idx + 4}: "
                        f"integrated {got:.6e}, expected {ref:.6e}"
                    )
    if seen_pairs != {11, 12, 21, 22}:
        raise RuntimeError(f"missing SD pair rows: {seen_pairs}")

    # totals rows: contribution of all source objects to each destination
    for dest in (1, 2):
        ref = []
        for col_idx in (0, 4, 7):
            total = 0.0
            for src in (1, 2):
                total += expected(10 * src + dest, col_idx)
            ref.append(total)
        for col_idx, ref_val in zip((0, 4, 7), ref):
            got = totals[dest][col_idx]
            if abs(got - ref_val) > 1e-4 * abs(ref_val):
                raise RuntimeError(
                    f"tag {tag!r}: totals row for dest {dest} column {col_idx + 4}: "
                    f"got {got:.6e}, expected {ref_val:.6e}"
                )


def main():
    if len(sys.argv) != 2:
        sys.stderr.write(f"Usage: {sys.argv[0]} <scuff-integrate>\n")
        return 2
    scuff_integrate = os.path.abspath(sys.argv[1])

    with tempfile.TemporaryDirectory(prefix="scuff-integrate-test-") as tmp:
        # string transform tag (named .trans transforms): exercised the
        # ImportFromText column shift
        check_case(scuff_integrate, tmp, "DEFAULT", (300.0, 800.0, 400.0))
        # numeric transform tag (scuff-neq's default "0.0" / shorthand
        # TRANS files): exercised the Sort / temperature-column defects
        check_case(scuff_integrate, tmp, "0.0", (300.0, 800.0, 400.0))

        # out-of-range column indices must abort cleanly (the old bounds
        # checks compared column indices against the row count, silently
        # accepting indices that read past the end of matrix rows).  Use
        # a plain (non-autodetected) data-file name so that the user's
        # --DataColumn is not replaced by autodetection.
        data_file = os.path.join(tmp, "small.dat")
        with open(data_file, "w") as f:
            f.write("1 2\n3 4\n")
        proc = subprocess.run(
            [scuff_integrate, "--DataFile", data_file, "--DataColumn", "500"],
            cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if proc.returncode == 0 or "not in range" not in proc.stdout:
            raise RuntimeError(
                "--DataColumn 500 on a 2-column file was not rejected: "
                f"exit {proc.returncode}\n{proc.stdout}"
            )

    print("TestScuffIntegrate: all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
