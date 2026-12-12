#!/usr/bin/env python3
"""Independent mass and magnetic flux estimates from archived a=25 B2 volumes.

Reconstruct the analytic, nonspinning superposed metric at the surface. The
float32 dumps lack ghost cells. Interpolation across a leaf boundary samples
the adjacent leaf at the missing stencil point, using its nearest active cell.
This is a cross-check of sign and scale, not solver-precision quadrature.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

from analyze_bbh_wind import Volume

OMEGA = .008


def dot(a, b):
    return np.sum(a*b, axis=-1)


class Samples:
    def __init__(self, volume):
        self.vol = volume
        self.stride = int(volume.root.max()) << volume.level
        keys = self.key(volume.data["loc"][:, :3].astype(np.int64), volume.data["loc"][:, 3])
        self.order = np.argsort(keys)
        self.keys = keys[self.order]

    def key(self, xyz, lev):
        x, y, z = xyz.T
        return x+self.stride*(y+self.stride*(z+self.stride*lev.astype(np.int64)))

    def locate(self, points):
        vol = self.vol
        p = np.floor((points-vol.lo)/vol.width*(1 << vol.level)).astype(np.int64)
        idx = np.full(len(p), -1)
        todo = np.arange(len(p))
        for level in range(vol.level, -1, -1):
            key = self.key(p[todo] >> (vol.level-level), np.int64(level))
            pos = np.minimum(np.searchsorted(self.keys, key), len(self.keys)-1)
            ok = self.keys[pos] == key
            idx[todo[ok]] = self.order[pos[ok]]
            todo = todo[~ok]
            if not todo.size:
                break
        if todo.size:
            raise ValueError("incomplete B2 volume coverage")
        lo = vol.data["bounds"][idx, ::2]
        width = (vol.data["bounds"][idx, 1]-lo[:, 0])/vol.n
        return idx, lo, width[:, None]

    def interpolate(self, points):
        idx, lo, width = self.locate(points)
        q = (points-lo)/width-.5
        base = np.floor(q).astype(int)
        frac = q-base
        out = np.zeros((len(q), 7))
        fields = self.vol.fields[:1]+self.vol.fields[2:]
        for corner in range(8):
            offsets = (corner >> np.arange(3)) & 1
            weight = np.where(offsets, frac, 1-frac).prod(1)
            cell = base+offsets
            other = ((cell < 0) | (cell >= self.vol.n)).any(1)
            leaf = idx.copy()
            if other.any():
                x = lo[other]+(cell[other]+.5)*width[other]
                leaf[other], lower, size = self.locate(x)
                cell[other] = np.floor((x-lower)/size).astype(int)
            i, j, k = cell.T
            values = self.vol.data["field"][leaf, :, k, j, i]
            out += weight[:, None]*values[:, fields]
        return out


def orbit(t):
    x = 12.5*np.array([np.cos(OMEGA*t), np.sin(OMEGA*t), 0.])
    v = OMEGA*np.array([-x[1], x[0], 0.])
    return [(x, v), (-x, -v)]


def adm(points, holes):
    """Specialization of superposed_bbh.hpp outside r_KS = 2m_i."""
    g = np.broadcast_to(np.diag([-1., 1., 1., 1.]), (len(points), 4, 4)).copy()
    for center, v in holes:
        lor = 1/np.sqrt(1-dot(v, v))
        factor = lor**2/(1+lor)
        dx = points-center
        rest = dx+factor*dot(dx, v)[:, None]*v
        r = np.linalg.norm(rest, axis=1)
        if r.min() < 1-1.e-9:
            raise ValueError("surface penetrates the metric taper")
        n = rest/r[:, None]
        k = np.column_stack((lor*(1-dot(n, v)), n+(factor*dot(n, v)[:, None]-lor)*v))
        g += k[:, :, None]*k[:, None, :]/r[:, None, None]  # 2m_i = 1
    space = g[:, 1:, 1:]
    shift = np.linalg.solve(space, g[:, 0, 1:, None])[:, :, 0]
    alpha = np.sqrt(dot(g[:, 0, 1:], shift)-g[:, 0, 0])
    return space, np.sqrt(np.linalg.det(space)), shift, alpha


def surface(samples, holes, h, r, directions):
    center, v = holes[h-1] if h else (np.zeros(3), np.zeros(3))
    lor = 1/np.sqrt(1-dot(v, v))
    # Rotate the principal axes, map a unit sphere to a contracted ellipsoid.
    transform = np.eye(3)-lor/(1+lor)*np.outer(v, v)
    acc = -OMEGA**2*center
    deriv = -lor/(1+lor)*(np.outer(v, acc)+np.outer(acc, v))
    points = center+r*np.einsum("ni,ij->nj", directions, transform)
    speed = v+r*np.einsum("ni,ij->nj", directions, deriv)
    ds = (4*np.pi*r*r/len(points))*np.linalg.det(transform)*np.einsum(
        "ni,ij->nj", directions, np.linalg.inv(transform))
    g, sg, shift, lapse = adm(points, holes)
    w = samples.interpolate(points)
    u = w[:, 1:4]
    gamma = np.sqrt(1+np.einsum("ni,nij,nj->n", u, g, u))
    flow = -sg*w[:, 0]*dot(lapse[:, None]*u-(speed+shift)*gamma[:, None], ds)
    flux = dot(w[:, 4:], ds)
    return [flow.sum(), np.maximum(0, flow).sum(), np.maximum(0, -flow).sum(),
            .5*np.abs(flux).sum(), flux.sum(), flux[directions[:, 2] > 0].sum()]


def check(path, directions, eager=False, inner_only=False):
    vol = Volume(path, eager=eager)
    cfg = vol.header.parameters["problem"]
    for name, expected in {"separation": 25, "mass_ratio": 1, "chi1": 0, "chi2": 0,
                           "mass_scale1": 1, "mass_scale2": 1,
                           "trajectory_time_offset": 0, "omega": OMEGA}.items():
        if not np.isclose(float(cfg[name]), expected):
            raise ValueError(f"not the pilot geometry: {name}")
    if cfg["trajectory_mode"] != "circular":
        raise ValueError("circular orbit required")
    holes = orbit(vol.header.time)
    samples = Samples(vol)
    for h in ([1, 2] if inner_only else [1, 2, 0]):
        radii = [1, 2, 4, 8, 10] if h else [32, 64]
        for r in ([1.25, 1.5] if inner_only else radii):
            row = surface(samples, holes, h, r, directions)
            if not np.isfinite(row).all():
                raise ValueError(f"nonfinite measurement at {path} {h} {r}")
            yield [vol.header.cycle, vol.header.time, h, r, *row]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dumps", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--nmu", type=int, default=128)
    parser.add_argument("--eager", action="store_true", help="read one volume into RAM at a time")
    parser.add_argument("--inner-only", action="store_true",
                        help="check the two additional exterior probes at 1.25 M and 1.5 M")
    args = parser.parse_args()
    n = args.nmu
    if n < 8 or n % 2:
        parser.error("use even nmu >= 8")
    mu, phi = np.meshgrid(2*(np.arange(n)+.5)/n-1, np.pi*(np.arange(2*n)+.5)/n)
    st = np.sqrt(1-mu*mu)
    directions = np.column_stack(((st*np.cos(phi)).ravel(), (st*np.sin(phi)).ravel(), mu.ravel()))
    with args.output.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("cycle time hole r mdot positive negative flux net north".split())
        for path in args.dumps:
            writer.writerows(check(path, directions, args.eager, args.inner_only))
            f.flush()
            print(path.name, flush=True)


if __name__ == "__main__":
    main()
