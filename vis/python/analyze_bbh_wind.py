#!/usr/bin/env python3
"""Phase curves and exploratory magnetic/flow diagnostics for AthenaK B2 runs.

Only use a synchronized, full three-dimensional mhd_w_bcc dump for tracing.
Flux tubes crossing both component surfaces are *candidates*, not evidence of
reconnection. Spatial derivatives below are coordinate proxies, not four-current.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import numpy as np

from plot_bbh_grmhd import read_binary_header


def phase_table(path, bins=32, start=0.0):
    """Fold a single history, fitting harmonics only after two complete orbits."""
    header = next(line for line in path.read_text().splitlines()
                  if line.startswith("#") and "[1]=" in line)
    names = re.findall(r"\[\d+\]=([^\s]+)", header)
    rows = np.loadtxt(path, ndmin=2)
    if len(names) != rows.shape[1] or not np.isfinite(rows).all():
        raise ValueError("malformed or nonfinite BHL history")
    rows = rows[rows[:, 0] >= start]
    if len(rows) < 2 or np.any(np.diff(rows[:, 0]) <= 0) or bins < 4:
        raise ValueError("need monotone times, at least two samples and four phase bins")
    values = dict(zip(names, rows.T))
    phase = values["phase"]
    if np.any(np.diff(phase) <= 0):
        raise ValueError("expected unwrapped positive circular phase")
    cycles = float(np.ptp(phase)/(2*np.pi))
    index = np.floor(np.mod(phase, 2*np.pi)*bins/(2*np.pi)).astype(int) % bins
    hist = np.bincount(index, minlength=bins)
    result = dict(start=float(rows[0, 0]), end=float(rows[-1, 0]), orbits=cycles,
                  counts=hist.tolist(), bin_centers_rad=((np.arange(bins)+0.5)*2*np.pi/bins).tolist(),
                  series={}, harmonics={})
    for name in ("mdot", "flux", "pem", "edot", "ldot", "phi"):
        a, b = values[name+"1"], values[name+"2"]
        values[name+"_sum"] = a+b
        if name in ("mdot", "flux"):
            # Keep the signed mass-rate denominator. Flag cancellation as missing.
            valid = np.abs(a+b) > 1.e-12*(np.abs(a)+np.abs(b))
            values["A_"+name] = np.divide(a-b, a+b, out=np.full_like(a, np.nan), where=valid)
    for name, v in values.items():
        if name in ("time", "dt", "phase", "sep"):
            continue
        means = []
        for k in range(bins):
            ok = (index == k) & np.isfinite(v)
            means.append(float(np.mean(v[ok])) if np.any(ok) else None)
        result["series"][name] = means
        if cycles >= 2 and min(hist) > 0 and np.isfinite(v).all():
            # Fit both harmonics together to avoid confusing a DC offset with a peak.
            design = np.column_stack([np.ones_like(phase), np.cos(phase), np.sin(phase),
                                      np.cos(2*phase), np.sin(2*phase)])
            coeff = np.linalg.lstsq(design, v, rcond=None)[0]
            result["harmonics"][name] = [
                {"n": i+1, "amplitude": float(np.hypot(c, s)),
                 "phase_rad": float(np.arctan2(s, c))}
                for i, (c, s) in enumerate(coeff[1:].reshape(2, 2))]
    return result


class Volume:
    """Memory-map leaf records, indexing them by their logical location."""
    def __init__(self, path, *, eager=False):
        h = read_binary_header(path)
        self.header = h
        cfg = h.parameters
        n = int(cfg["meshblock"]["nx1"])
        self.n = n
        for d in "123":
            if int(cfg["meshblock"]["nx"+d]) != n:
                raise ValueError("expected cubic blocks")
        self.lo = np.array([float(cfg["mesh"]["x"+d+"min"]) for d in "123"])
        self.hi = np.array([float(cfg["mesh"]["x"+d+"max"]) for d in "123"])
        self.root = np.array([int(cfg["mesh"]["nx"+d])//n for d in "123"])
        self.width = (self.hi-self.lo)/self.root
        if not np.allclose(self.width, self.width[0]):
            raise ValueError("expected isotropic cells")
        dtype = np.dtype([("indices", "=i4", 6), ("loc", "=i4", 4),
                          ("bounds", f"=f{h.location_size}", 6),
                          ("field", f"=f{h.variable_size}", (len(h.variables), n, n, n))])
        length = path.stat().st_size-h.data_offset
        if not length or length % dtype.itemsize:
            raise ValueError("expected a complete uncoarsened 3D dump")
        # On a network filesystem a sequential read can be much faster than
        # faulting in the header page of every leaf separately.
        if eager:
            self.data = np.fromfile(path, dtype=dtype, offset=h.data_offset)
        else:
            self.data = np.memmap(path, mode="r", offset=h.data_offset, dtype=dtype)
        indices = self.data["indices"]
        if np.any(indices[:, 1::2]-indices[:, ::2]+1 != n):
            raise ValueError("sliced or ghost-zone dump")
        self.lookup = {tuple(map(int, xyzl)): i for i, xyzl in enumerate(self.data["loc"])}
        self.level = int(max(loc[3] for loc in self.lookup))
        if len(self.lookup) != len(self.data) or not np.isclose(
                sum(8.**(-loc[3]) for loc in self.lookup), np.prod(self.root), rtol=0, atol=1e-9):
            raise ValueError("incomplete or duplicate volume coverage")
        self.fields = [h.variables.index(name) for name in
                       ("dens", "press", "velx", "vely", "velz", "bcc1", "bcc2", "bcc3")]

    def locate(self, point):
        x, y, z = np.floor((point-self.lo)/self.width*(1 << self.level)).astype(int)
        for level in range(self.level, -1, -1):
            m = self.lookup.get((x, y, z, level))
            if m is not None:
                return m, self.width[0]/(self.n << level)
            x, y, z = x >> 1, y >> 1, z >> 1
        raise ValueError(f"outside volume or missing block at {point}")

    def sample(self, point, magnetic=False):
        m, dx = self.locate(point)
        rec = self.data[m]
        fields = self.fields[5:] if magnetic else self.fields
        # Trilinear on the owning leaf. Extend to the outer half cell using
        # one-sided linear extrapolation, never interpolate across excised gaps.
        q = (point-rec["bounds"][::2])/dx-0.5
        ijk = np.clip(np.floor(q).astype(int), 0, self.n-2)
        i, j, k = ijk
        x, y, z = q-ijk
        corners = rec["field"][fields, k:k+2, j:j+2, i:i+2]
        return np.einsum("vzyx,z,y,x->v", corners, [1-z, z], [1-y, y], [1-x, x]), dx


def coherence(field, spacing):
    """First e-folding of the uncentered in-plane field correlation along x."""
    count = field.shape[1]
    ft = np.fft.rfft(field, n=2*count, axis=1)
    corr = np.fft.irfft((ft*ft.conj()).real, n=2*count, axis=1).sum(axis=(0, 2))[:count]
    corr /= np.arange(count, 0, -1)
    if corr[0] <= 0:
        return None
    below = np.flatnonzero(corr[:count//2] <= corr[0]/math.e)
    return float(below[0]*spacing) if len(below) else None


def plane_proxies(vol, centers, half=200., cells=256):
    """Uniform, cell-centered equatorial raster for shock and current-sheet screening."""
    dx = 2*half/cells
    axis = (np.arange(cells)+0.5)*dx-half
    field = np.array([[vol.sample(np.array([x, y, 0.]))[0] for x in axis] for y in axis])
    rho, press, vx, vy, _, bx, by, bz = field.transpose(2, 0, 1)
    gamma = float(vol.header.parameters["mhd"]["gamma"])
    x, y = np.meshgrid(axis, axis)
    mask = np.ones_like(x, dtype=bool)
    for c in centers:
        mask &= (x-c[0])**2+(y-c[1])**2 > (2+2*dx)**2
    if not np.isfinite(field).all() or np.any(rho[mask] <= 0) or np.any(press[mask] <= 0):
        raise ValueError("invalid equatorial fields")
    # Exclude horizon neighborhoods, where coordinate compression dominates.
    compress = -np.gradient(vx, dx, axis=1)-np.gradient(vy, dx, axis=0)
    curl_z = np.gradient(by, dx, axis=1)-np.gradient(bx, dx, axis=0)
    entropy = np.log(press/rho**gamma)
    maps = dict(x=axis, y=axis, density=rho, pressure=press, entropy=entropy,
                compression_xy=compress, curl_z=curl_z, bx=bx, by=by, bz=bz, mask=mask)
    return maps, dict(dx=dx, coherence_x_M=coherence(field[:, :, 5:7]*mask[:, :, None], dx),
                      compression_p99=float(np.percentile(compress[mask], 99)),
                      abs_curl_z_p99=float(np.percentile(np.abs(curl_z[mask]), 99)))


def trace(vol, centers, velocities, seeds, max_length, step_fraction=0.45):
    """Launch outward field lines on both boosted 2m surfaces of the B2 binary."""
    lines, status = {}, []
    for source in range(2):
        v, c = velocities[source], centers[source]
        boost = 1/math.sqrt(1-v@v)
        for k in range(seeds):
            z = 2*(k+0.5)/seeds-1
            phi = k*np.pi*(3-math.sqrt(5))
            n = np.array([math.sqrt(1-z*z)*math.cos(phi), math.sqrt(1-z*z)*math.sin(phi), z])
            point = c + (n - boost/(1+boost)*(v@n)*v)
            normal = n + boost**2/(1+boost)*(v@n)*v
            b, _ = vol.sample(point, True)
            direction = 1 if b@normal >= 0 else -1
            path = [point]
            arc = 0.
            result = "length_limit"
            while arc < max_length:
                if np.any(point <= vol.lo) or np.any(point >= vol.hi):
                    result = "domain_exit"
                    break
                b, dx = vol.sample(point, True)
                ds = min(step_fraction*dx, 0.25, max_length-arc)
                norm = np.linalg.norm(b)
                if not math.isfinite(norm) or norm == 0:
                    result = "null_or_invalid"
                    break
                mid = point + 0.5*direction*ds*b/norm
                if np.any(mid <= vol.lo) or np.any(mid >= vol.hi):
                    result = "domain_exit"
                    break
                bm, _ = vol.sample(mid, True)
                norm = np.linalg.norm(bm)
                if not math.isfinite(norm) or norm == 0:
                    result = "null_or_invalid"
                    break
                point = point + direction*ds*bm/norm
                path.append(point)
                arc += ds
                offset = point-centers
                r2 = (offset**2).sum(axis=1)+((velocities*offset).sum(axis=1)*boost)**2
                if min(r2) <= 1:
                    result = "return" if r2[source] <= 1 else "bridge_candidate"
                    break
            name = f"bh{source+1}_{k}"
            lines[name] = np.asarray(path)
            status.append(dict(line=name, end=result, length_M=arc))
    return lines, status


def analyze_volume(path, prefix, seeds=16, cells=256, step_fraction=0.45):
    vol = Volume(path)
    p = vol.header.parameters["problem"]
    sep = float(p["separation"])
    if (float(p["mass_ratio"]) != 1 or float(p["chi1"]) != 0 or float(p["chi2"]) != 0
            or float(p["mass_scale1"]) != 1 or float(p["mass_scale2"]) != 1
            or p["trajectory_mode"] != "circular" or p["initial_data"] != "bhl"):
        raise ValueError("the field-line tracer assumes the B2 circular equal-mass model")
    omega = float(p.get("omega", sep**-1.5))
    angle = omega*(vol.header.time + float(p.get("trajectory_time_offset", 0)))
    centers = np.outer([0.5*sep, -0.5*sep], [math.cos(angle), math.sin(angle), 0.])
    velocities = omega*np.column_stack((-centers[:, 1], centers[:, 0], centers[:, 2]))
    maps, stats = plane_proxies(vol, centers, cells=cells)
    lines, status = trace(vol, centers, velocities, seeds, 2*sep, step_fraction)
    np.savez_compressed(str(prefix)+".npz", centers=centers, **maps, **lines)
    return dict(time=vol.header.time, phase_rad=angle, plane=stats, traces=status,
                candidates=sum(x["end"] == "bridge_candidate" for x in status))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path, help="*.user.hst or *.volume.*.bin")
    ap.add_argument("prefix", type=Path)
    ap.add_argument("--start", type=float, default=0.)
    ap.add_argument("--bins", type=int, default=32)
    ap.add_argument("--seeds", type=int, default=16, help="number of field lines per hole")
    ap.add_argument("--cells", type=int, default=256)
    ap.add_argument("--step-fraction", type=float, default=0.45)
    a = ap.parse_args()
    if a.seeds < 1 or a.cells < 8 or not 0 < a.step_fraction <= 0.5:
        ap.error("need at least one seed, eight plane cells and step fraction in (0,0.5]")
    result = (phase_table(a.input, a.bins, a.start) if a.input.suffix == ".hst" else
              analyze_volume(a.input, a.prefix, a.seeds, a.cells, a.step_fraction))
    Path(str(a.prefix)+".json").write_text(json.dumps(result, allow_nan=False, indent=2)+"\n")
