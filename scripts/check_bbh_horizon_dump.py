#!/usr/bin/env python3
"""Reconstruct r_KS=1 M fluxes from B2/H0 native bh1 and bh2 float32 cubes.

Use the synchronized cube and its own timestamp. Reconstruct the geometric
cut and build the mixed GRMHD stress tensor directly in four dimensions.
This check is specific to the equal-mass, nonspinning, a=25 M production run.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from check_bbh_horizon import read_surfaces, require
from check_bbh_substep import snapshot

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"vis/python"))
from check_bbh_wind_volumes import OMEGA, adm, dot, orbit  # noqa: E402
from plot_bbh_grmhd import read_binary_header  # noqa: E402


def outside(cells, time, hole, step):
    keep = np.ones(len(cells), dtype=bool)
    for t in (time-step, time, time+step):
        center, v = orbit(t)[hole-1]
        delta = cells-center
        keep &= dot(delta, delta)+dot(delta, v)**2/(1-dot(v, v)) > 1
    return keep


def exterior(data, x, time, hole, step):
    """Interpolate across active blocks of the same finest level at the cut."""
    level = data["loc"][:, 3].max()
    finest = np.flatnonzero(data["loc"][:, 3] == level)
    lower = data["bounds"][finest, ::2]
    sizes = data["bounds"][finest, 1::2]-lower
    n = data["v"].shape[-1]
    width = sizes[0, 0]
    require(np.all(sizes == width), "nonuniform blocks")
    dx = width/n
    origin = lower.min(axis=0)
    block = np.rint((lower-origin)/width).astype(int)
    grid = np.full(block.max(axis=0)+1, -1)
    grid[tuple(block.T)] = finest
    q = (x-origin)/dx-.5
    base = np.floor(q).astype(int)
    frac = q-base
    numerator = np.zeros((len(q), 8))
    support = np.zeros(len(q))
    for corner in range(8):
        bits = (corner >> np.arange(3)) & 1
        idx = base+bits
        loc = idx//n
        require(np.all((loc >= 0) & (loc < grid.shape)), "missing stencil block")
        owners = grid[tuple(loc.T)]
        require(np.all(owners >= 0), "cut surface crosses a refinement boundary")
        cells = origin+(idx+.5)*dx
        keep = outside(cells, time, hole, step)
        weights = np.where(bits, frac, 1-frac).prod(axis=1)*keep
        i, j, k = (idx % n).T
        numerator += weights[:, None]*data["v"][owners, :8, k, j, i]
        support += weights
    require(np.all(support > 1.e-12), "incomplete exterior coverage")
    return numerator/support[:, None], float(1-support.mean())


def integrate(prim, geometry, normal, offset, gamma):
    """Evaluate N_mu T^mu_nu via 4-vectors, returning signed integrals."""
    space, sg, shift, lapse = geometry
    rho, p = prim[:, 0], prim[:, 4]
    u = prim[:, 1:4]
    magnetic = prim[:, 5:8]/sg[:, None]
    gcov = np.empty((len(u), 4, 4))
    gcov[:, 1:, 1:] = space
    gcov[:, 0, 1:] = gcov[:, 1:, 0] = np.einsum("nij,nj->ni", space, shift)
    gcov[:, 0, 0] = -lapse**2+dot(gcov[:, 0, 1:], shift)
    lor = np.sqrt(1+np.einsum("ni,nij,nj->n", u, space, u))
    ucon = np.column_stack((lor/lapse, u-shift*(lor/lapse)[:, None]))
    ucov = np.einsum("nij,nj->ni", gcov, ucon)
    bcon = np.column_stack((np.zeros(len(u)), magnetic))
    bcon = (bcon+ucon*dot(bcon, ucov)[:, None])/lor[:, None]
    bcov = np.einsum("nij,nj->ni", gcov, bcon)
    require(np.allclose(dot(ucon, ucov), -1) and
            np.allclose(dot(ucov, bcon), 0, atol=1.e-9), "bad four-vectors")
    bsq = dot(bcon, bcov)
    identity = np.eye(4)
    uu = ucon[:, :, None]*ucov[:, None, :]
    gas = (rho+p*gamma/(gamma-1))[:, None, None]*uu+p[:, None, None]*identity
    em = bsq[:, None, None]*(uu+.5*identity)-bcon[:, :, None]*bcov[:, None, :]
    element = (lapse*sg)[:, None]*normal
    current = np.einsum("ni,nij->nj", element, gas+em)
    electric = np.einsum("ni,nij->nj", element, em)
    flux = dot(normal[:, 1:], prim[:, 5:8])
    angular = -np.cross(offset, current[:, 1:]).sum(axis=0)
    result = dict(mdot=-dot(element, ucon).dot(rho), flux=.5*abs(flux).sum(),
                  net=flux.sum(), north=flux[offset[:, 2] > 0].sum(),
                  edot=current[:, 0].sum(), pem=-electric[:, 0].sum(),
                  ldot_em_z=-np.cross(offset, electric[:, 1:])[:, 2].sum())
    for i, axis in enumerate("xyz"):
        result["ldot_"+axis] = angular[i]
        result["fmom_"+axis] = current[:, i+1].sum()
        result["fm_adv_"+axis] = result["fmom_"+axis]-element[:, i+1].dot(p+.5*bsq)
    return result


def quadrature(t, hole, n):
    mu, phi = np.meshgrid(2*(np.arange(n)+.5)/n-1, np.pi*(np.arange(2*n)+.5)/n)
    st = np.sqrt(1-mu*mu)
    directions = np.column_stack(((st*np.cos(phi)).ravel(), (st*np.sin(phi)).ravel(), mu.ravel()))
    holes = orbit(t)
    center, v = holes[hole-1]
    lor = 1/np.sqrt(1-dot(v, v))
    transform = np.eye(3)-lor/(1+lor)*np.outer(v, v)
    offset = np.einsum("ni,ij->nj", directions, transform)
    acc = -OMEGA**2*center
    deriv = lor/(1+lor)*(np.outer(acc, v)+np.outer(v, acc))
    speed = v-np.einsum("ni,ij->nj", directions, deriv)
    ds = (4*np.pi/len(offset))*np.linalg.det(transform)*np.einsum(
        "ni,ij->nj", directions, np.linalg.inv(transform))
    normal = np.column_stack((-dot(ds, speed), ds))
    x = center+offset
    return holes, x, normal, offset


def reconstruct(path, hole):
    t, data = snapshot(path)
    cfg = read_binary_header(path).parameters
    p = cfg["problem"]
    expected = {"mass_ratio": 1, "mass_scale1": 1, "mass_scale2": 1, "chi1": 0,
                "chi2": 0, "omega": OMEGA, "separation": 25, "trajectory_time_offset": 0}
    require(p["trajectory_mode"] == "circular" and
            all(np.isclose(float(p[key]), val) for key, val in expected.items()),
            "expected circular B2 or H0 geometry")
    n = int(p["wind_nmu"])
    holes, x, normal, offset = quadrature(t, hole, n)
    w, mask = exterior(data, x, t, hole, float(p["metric_fd_step"]))
    result = integrate(w, adm(x, holes), normal, offset, float(cfg["mhd"]["gamma"]))
    result["mask_before"] = mask
    return t, result


def compare(path, history, strict=True):
    which = [i for i in (1, 2) if f".bh{i}." in path.name]
    require(len(which) == 1, "use a native bh1 or bh2 cube")
    hole = which[0]
    t, values = reconstruct(path, hole)
    matching = history[(abs(history["time"]-t) < 1.e-8) &
                       (history["hole"] == hole) & (history["r"] == 1)]
    require(len(matching) == 1 and matching[0]["valid"] == 1, "missing valid 1 M sample")
    ref = matching[0]
    # Absolute floor for nearly cancelling signed fluxes. Report errors, too.
    errors = {k: float(abs(values[k]-ref[k])) for k in values}
    failed = {}
    for k, err in errors.items():
        bound = 1.e-10 if k == "mask_before" else 2.e-5+2.e-6*abs(ref[k])
        if not np.isfinite(err) or err > bound:
            failed[k] = dict(archive=values[k], online=ref[k], bound=bound)
    require(not strict or not failed, f"{path} outside strict tolerance: {failed}")
    return dict(file=path.name, time=t, hole=hole, absolute_errors=errors,
                strict_pass=not failed, strict_mismatches=failed,
                relative_errors={k: v/abs(ref[k]) for k, v in errors.items() if abs(ref[k]) >= 1})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path, help="completed .horizon.tsv table")
    parser.add_argument("cubes", type=Path, nargs="+")
    parser.add_argument("--report-only", action="store_true",
                        help="list all numerical mismatches while retaining strict_pass=false")
    args = parser.parse_args()
    history = read_surfaces(args.history)
    print(json.dumps([compare(p, history, strict=not args.report_only) for p in args.cubes], indent=2, allow_nan=False))
