#!/usr/bin/env python3
"""Audit a=25 B2/H0 moving-surface samples and export method comparisons.

Read complete segments in order. The direct 2 m_i sample is an exterior
one-sided estimate on the component KS surface. The force is a local proxy.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from check_bbh_transport import INNER, LEGACY, OMEGA, history, require, table

RADII = [1., 1.25, 1.5, 1.75, 2.]
QUANTITIES = {"mdot": "mdot", "flux": "flux", "net": "net", "north": "north",
              "pem": "pem", "edot": "edot", "ldot_z": "ldot"}


def read_surfaces(path):
    # Avoid string inference over millions of float fields on a long run.
    with path.open() as stream:
        fields = stream.readline().strip().split()
        data = np.loadtxt(stream, dtype=[(key, float) for key in fields], ndmin=1)
    require(len(data) > 0 and all(np.isfinite(data[k]).all() for k in fields),
            f"empty or nonfinite table in {path}")
    return data


def continuations(values):
    """Linear and quadratic continuations of a *signed integral* to 1 M."""
    y1, y2, y3 = np.moveaxis(values[..., 1:4], -1, 0)
    return 2*y1-y2, 3*y1-3*y2+y3


def close(left, right, why):
    require(np.allclose(left, right, rtol=1.e-10, atol=1.e-10), why)


def load(paths, h0=False, samples_per_root=32, rho_inf=1., speed=.1):
    a, box, sub, ext = history(paths, h0, samples_per_root)
    samples, gravity = [], []
    for path in paths:
        base = str(next(Path(path).glob("*.bhl.tsv")))[:-len(".bhl.tsv")]
        samples.append(read_surfaces(Path(base+".horizon.tsv")))
        gravity.append(table(base+".gravity.tsv"))
    h, g = np.concatenate(samples), np.concatenate(gravity)
    t = box["time"] if sub is None else sub[:, 0]
    require(len(h) == len(t)*10 and len(g) == len(box)*4, "missing horizon or gravity rows")
    h = h.reshape(-1, 2, 5)
    g = g.reshape(-1, 2, 2)
    for arr, radii, times in ((h, RADII, t), (g, [1, 2], box["time"])):
        require(np.all(arr["hole"] == [[1], [2]]) and np.all(arr["r"] == radii) and
                np.allclose(arr["time"], times[:, None, None], rtol=0, atol=1.e-8),
                "bad time, component or radius")
    require(np.all(g["cycle"] == box["cycle"][:, None, None]) and np.all(g["rout"] == 10),
            "invalid gravity series")
    close(h["phase"], OMEGA*h["time"], "incorrect orbital phase")
    require(np.all(h["nq"] == 2*int(a["nmu"][0, 0, 0])**2), "incomplete angular coverage")
    require(np.all(h["valid"] == 1) and np.all(h["missing"] == 0) and
            np.all(h["mask_before"][:, :, 1:] == 0), "missing support or masked exterior")
    for name in ("mask_before", "buffer_used"):
        require(np.all((h[name] >= -1.e-12) & (h[name] <= 1+1.e-12)), f"invalid {name}")
    require(np.all(h["flux"] >= 0) and np.all(abs(h["net"]) <= 2*h["flux"]+1.e-10),
            "bad magnetic flux")
    require(rho_inf > 0 and 0 < speed < 1, "invalid upstream parameters")
    mdot_hl = np.pi*(2/speed**2)**2*rho_inf*speed
    close(h["mdotHL_total"], h["mdot"]/mdot_hl, "total HL units")
    close(h["mdotHL_i"], 4*h["mdotHL_total"], "component HL units")
    positive = h["mdot"] > 0
    phi = np.zeros_like(h["flux"])
    phi[positive] = h["flux"][positive]/np.sqrt(h["mdot"][positive])
    close(h["varphi_bhl"], phi, "BHL magnetic units")
    close(h["varphi_m"], 2*phi, "component magnetic units")
    close(h["phi_gauss"], np.sqrt(4*np.pi)*2*phi, "Gaussian magnetic units")
    close(h["edot"], h["edot_gas"]+h["edot_em"], "energy partition")
    close(h["edot_em"], -h["pem"], "EM sign")
    close(h["p_no_rest"], h["mdot"]-h["edot"], "rest-mass subtraction")
    close(h["ldot_z"], h["ldot_gas_z"]+h["ldot_em_z"], "angular partition")
    close(h["ldot_z"], -h["jdot_out_z"], "angular sign")
    if h0:
        for name in ("flux", "net", "north", "pem", "edot_em", "ldot_em_z",
                     "varphi_m", "varphi_bhl", "phi_gauss"):
            require(np.all(h[name] == 0), f"magnetized H0 {name}")
    other = a[:, 0, INNER] if ext is None else ext
    for key, field in QUANTITIES.items():
        close(h[key][:, :, [1, 2, 4]].reshape(-1, 6), other[field],
              f"exterior {field} differs from transport")
    indices = np.searchsorted(t, box["time"]-1.e-8)
    require(np.all(indices < len(t)) and
            np.allclose(t[indices], box["time"], rtol=0, atol=1.e-8),
            "gravity missing a simultaneous horizon sample")
    raw = a["mdot"][:, 0, LEGACY] if sub is None else sub[:, [2, 10]]
    return h, g, indices, raw

def export(h, g, indices, raw, folder):
    folder.mkdir(parents=True, exist_ok=True)
    columns = {"time": h["time"][:, :, 0], "phase": h["phase"][:, :, 0],
               "hole": h["hole"][:, :, 0], "mdot_legacy": raw,
               "mask_before": h["mask_before"][:, :, 0],
               "buffer_used": h["buffer_used"][:, :, 0]}
    for key in QUANTITIES:
        v = h[key]
        columns[key+"_trace"] = v[..., 0]
        columns[key+"_linear"], columns[key+"_quadratic"] = continuations(v)
        columns[key+"_2M"] = v[..., -1]
    with (folder/"horizon.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(zip(*(x.ravel() for x in columns.values())))
    at_root = h[indices][:, :, [0, 4]]
    columns = {key: g[key] for key in ("cycle", "time", "hole", "r", "rout")}
    for axis in "xyz":
        grav = g["fg_"+axis]
        columns["fg_"+axis] = grav
        columns["fd_adv_"+axis] = grav-at_root["fm_adv_"+axis]
        columns["fd_full_"+axis] = grav-at_root["fmom_"+axis]
    with (folder/"drag.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(zip(*(x.ravel() for x in columns.values())))


def analyze(paths, h0=False, output=None, **options):
    h, g, indices, raw = load(paths, h0, **options)
    if output is not None:
        export(h, g, indices, raw, Path(output))
    linear, quadratic = continuations(h["mdot"])
    result = {
        "root_steps": len(g), "samples_per_hole": len(h),
        "time_range": [h["time"][i, 0, 0] for i in (0, -1)],
        "points_per_sphere": int(h["nq"][0, 0, 0]),
        "invalid_surfaces": int(np.count_nonzero(h["valid"] != 1)),
        "exterior_buffer_max": float(h["buffer_used"][..., 1:].max()),
        "nonpositive_mdot_rows": int(np.count_nonzero(h["mdot"] <= 0)),
        "mdot_pair_sample_means": {
            name: float(values.sum(axis=1).mean()) for name, values in (
                ("legacy", raw), ("trace", h["mdot"][..., 0]), ("linear", linear),
                ("quadratic", quadratic), ("2M", h["mdot"][..., -1]))},
    }
    for key in ("mask_before", "buffer_used"):
        v = h[key][..., 0]
        result[key+"_range_1M"] = [float(v.min()), float(v.max())]
    for hole in range(2):
        result[f"bh{hole+1}_trace_sample_means"] = {
            key: float(h[key][:, hole, 0].mean()) for key in QUANTITIES}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("segments", nargs="+", type=Path)
    parser.add_argument("--output", type=Path, help="export horizon.csv and drag.csv")
    parser.add_argument("--zero-field", action="store_true")
    parser.add_argument("--samples-per-root", type=int, default=32)
    parser.add_argument("--rho-inf", type=float, default=1.)
    parser.add_argument("--speed", type=float, default=.1)
    args = parser.parse_args()
    print(json.dumps(analyze(args.segments, args.zero_field, args.output,
                             samples_per_root=args.samples_per_root,
                             rho_inf=args.rho_inf, speed=args.speed), indent=2, allow_nan=False))
