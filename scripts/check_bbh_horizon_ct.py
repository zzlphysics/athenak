#!/usr/bin/env python3
"""Compare the solver's ghost and the archive's active B stencils at a B2 restart.

Read only small regions of a closed, single-file checkpoint. The two fluxes
use the same double-precision CT faces and angular quadrature. No time step
is taken. The calculation requires a uniform finest-level stencil at each r.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from check_bbh_horizon_dump import dot, orbit, outside, quadrature
from check_bbh_horizon import read_surfaces, require
from compare_athenak_restart_fields import (
    _derive_layout, _file_signature, _validate_file_layout, read_restart_metadata,
)


def cell_field(data, gids, ijk, layout):
    """Average faces at the cell in the selected block, including ghosts."""
    i, j, k = ijk.T + layout.nghost
    nx, ny, nz = layout.stored_shape
    require(np.all((ijk+layout.nghost >= 0) & (ijk+layout.nghost < (nx, ny, nz))),
            "outside stored block")
    face = []
    for a, (idx, stride) in enumerate((((k*ny+j)*(nx+1)+i, 1),
                                       ((k*(ny+1)+j)*nx+i, nx),
                                       ((k*ny+j)*nx+i, nx*ny))):
        slot = layout.face_offsets[a]//layout.real_bytes+idx
        face.append(.5*(data[gids, slot]+data[gids, slot+stride]))
    return np.column_stack(face)


def surface(data, layout, grid, origin, width, hole, r, time, step, nmu):
    n = layout.block_shape[0]
    holes, _, normal, offset = quadrature(time, hole, nmu)
    x = holes[hole-1][0]+r*offset
    ds = normal[:, 1:]*r**2
    block_pos = (x-origin)/width
    block = np.floor(block_pos).astype(int)
    q = n*block_pos-.5
    base = np.floor(q).astype(int)
    frac = q-base
    support = np.zeros(len(q))
    b = np.zeros((2, len(q), 3))
    for corner in range(8):
        bits = (corner >> np.arange(3)) & 1
        idx = base+bits
        weight = np.where(bits, frac, 1-frac).prod(axis=1)
        centers = origin+(idx+.5)*(width/n)
        keep = outside(centers, time, hole, step)
        require(r == 1 or np.all(keep), "masked reference stencil")
        weight *= keep
        support += weight
        for mode, location in enumerate((block, idx//n)):
            require(np.all((location >= 0) & (location < grid.shape)), "stencil outside patch")
            gids = grid[tuple(location.T)]
            require(gids.min() >= 0, f"hole {hole}, r={r} needs a same-level stencil")
            field = cell_field(data, gids, idx-location*n, layout)
            b[mode] += weight[:, None]*field
    require(support.min() > 1.e-12, "incomplete exterior coverage")
    b /= support[None, :, None]
    q = dot(b, ds)
    unsigned = .5*np.abs(q).sum(axis=1)
    signed = q.sum(axis=1)
    return dict(hole=hole, r=r, ghost_flux=unsigned[0], active_flux=unsigned[1],
                ghost_net=signed[0], active_net=signed[1],
                max_point_delta_B=float(abs(b[0]-b[1]).max()),
                mask_before=float(1-support.mean()))


def face_jumps(data, layout, grid, origin, width, state):
    """Compare both stored copies of each same-level normal face at 1 < r <= 2."""
    n = layout.block_shape[0]
    center, v = state
    pairs = []
    for axis in range(3):
        transverse = [a for a in range(3) if a != axis]
        both = (grid >= 0) & (np.roll(grid, -1, axis=axis) >= 0)
        blocks = np.argwhere(both)
        blocks = blocks[blocks[:, axis]+1 < grid.shape[axis]]
        adjacent = blocks.copy()
        adjacent[:, axis] += 1
        local = np.zeros((n*n, 3), dtype=int)
        local[:, transverse] = np.indices((n, n)).reshape(2, -1).T
        centers = local.astype(float)
        centers[:, transverse] += .5
        delta = origin+width*(adjacent[:, None]+centers/n)-center
        r2 = dot(delta, delta)+dot(delta, v)**2/(1-dot(v, v))
        row, cell = np.nonzero((r2 > 1) & (r2 <= 4))
        if not len(row):
            continue
        shape = np.array(layout.stored_shape)
        shape[axis] += 1
        offset = layout.face_offsets[axis]//layout.real_bytes
        values = []
        for ids, plane in ((blocks, n), (adjacent, 0)):
            ijk = local[cell]+layout.nghost
            ijk[:, axis] += plane
            slot = offset+np.ravel_multi_index(tuple(ijk.T), tuple(shape), order="F")
            values.append(data[grid[tuple(ids[row].T)], slot])
        pairs.append(np.column_stack(values))
    if not pairs:
        return None
    b = np.concatenate(pairs)
    delta = abs(b[:, 0]-b[:, 1])
    rms = np.sqrt(np.mean(b**2))
    return dict(faces=len(b), above_1e_12=int(np.count_nonzero(delta > 1.e-12)),
                max_abs=float(delta.max()), rms_field=float(rms),
                rms_jump_over_rms_field=float(np.sqrt(np.mean(delta**2))/rms) if rms else None)


def check(path, samples=None, radii=(1., 1.25, 1.5, 1.75, 2.)):
    sig = _file_signature(path)
    meta = read_restart_metadata(path)
    layout = _derive_layout(meta)
    with path.open("rb") as stream:
        start = _validate_file_layout(stream, path, sig, meta, layout)
    data = np.memmap(path, mode="r", dtype=layout.real_dtype, offset=start,
                     shape=(meta.nmb_total, layout.data_size//layout.real_bytes))
    p, mesh = meta.parameters["problem"], meta.parameters["mesh"]
    expected = {"mass_ratio": 1, "mass_scale1": 1, "mass_scale2": 1, "chi1": 0,
                "chi2": 0, "omega": .008, "separation": 25, "trajectory_time_offset": 0}
    require(p["trajectory_mode"] == "circular" and
            all(np.isclose(float(p[k]), v) for k, v in expected.items()), "need B2 geometry")
    level = max(b.level for b in meta.locations)
    lower = np.array([float(mesh[f"x{a}min"]) for a in "123"])
    extent = np.array([float(mesh[f"x{a}max"]) for a in "123"])-lower
    cells = np.array([int(mesh[f"nx{a}"]) for a in "123"])
    n = layout.block_shape[0]
    widths = extent*n/cells/(1 << (level-meta.root_level))
    require(len(set(layout.block_shape)) == 1 and np.all(widths == widths[0]),
            "expected cubic cells and blocks")
    width = widths[0]
    records = []
    nmu = int(p["wind_nmu"])
    holes = orbit(meta.time)
    jumps = {}
    for h, (center, _) in enumerate(holes, 1):
        pad = int(np.ceil(max(radii)/width))+1
        origin_idx = np.floor((center-lower)/width).astype(int)-pad
        origin = lower+origin_idx*width
        grid = np.full((2*pad+1,)*3, -1)
        for gid, loc in enumerate(meta.locations):
            if loc.level == level:
                ijk = (loc.lx1, loc.lx2, loc.lx3)-origin_idx
                if np.all((ijk >= 0) & (ijk < grid.shape)):
                    grid[tuple(ijk)] = gid
        jumps[h] = face_jumps(data, layout, grid, origin, width, holes[h-1])
        for r in radii:
            row = surface(data, layout, grid, origin, width, h, r, meta.time,
                          float(p["metric_fd_step"]), nmu)
            if samples is not None:
                sel = samples[(abs(samples["time"]-meta.time) < 1.e-8) &
                              (samples["hole"] == h) & (samples["r"] == r)]
                require(len(sel) == 1, f"need one history row at {meta.time}, {h}, {r}")
                for field in ("net", "flux"):
                    err = abs(row["ghost_"+field]-sel[field][0])
                    row["ghost_error_"+field] = err
                    require(err < 1.e-9, f"online {field} differs at {h}, {r}: {err}")
            records.append(row)
    require(sig == _file_signature(path), "checkpoint changed during audit")
    return dict(source=str(path), time=meta.time, cycle=meta.cycle, rows=records,
                shared_faces_1_to_2M=jumps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restart", type=Path)
    parser.add_argument("--history", type=Path, help="matching .horizon.tsv or .inner.tsv")
    parser.add_argument("--radii", type=float, nargs="+", default=[1, 1.25, 1.5, 1.75, 2])
    args = parser.parse_args()
    samples = read_surfaces(args.history) if args.history else None
    print(json.dumps(check(args.restart, samples, args.radii), indent=2, allow_nan=False))
