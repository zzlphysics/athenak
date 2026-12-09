#!/usr/bin/env python3
"""Check B2 substep files, including AMR restriction, without loading a full dump."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def snapshot(path):
    """Memory-map single-file AthenaK primitive output, preserving its on-disk order."""
    with path.open('rb') as f:
        lines = [f.readline().decode().strip() for _ in range(9)]
        assert lines[0] == 'Athena binary output version=1.1'
        assert lines[4].endswith('=8') and lines[5].endswith('=4')
        t = float(lines[2].split('=')[1])
        names = lines[7].split()[1:]
        assert names[:8] == 'dens velx vely velz press bcc1 bcc2 bcc3'.split()
        assert names[8:] in ([], ['temperature'])
        off = f.tell() + int(lines[-1].split('=')[1])
        f.seek(off)
        ix = np.fromfile(f, dtype='i4', count=6).reshape(3, 2)
        nx, ny, nz = (ix[:, 1] - ix[:, 0] + 1).tolist()
    assert nx == ny == nz and nx > 0
    dtype = np.dtype([('ix', 'i4', 6), ('loc', 'i4', 4), ('bounds', 'f8', 6),
                      ('v', 'f4', (len(names), nz, ny, nx))])
    count, rest = divmod(path.stat().st_size - off, dtype.itemsize)
    assert count > 0 and rest == 0, path
    data = np.memmap(path, dtype=dtype, offset=off, mode='r', shape=(count,))
    assert np.all(data['ix'] == ix.ravel()) and len(np.unique(data['loc'], axis=0)) == count
    return t, data


def check_means(uniform, native):
    """Reconstruct all target cells from a simultaneous, possibly wider native dump."""
    assert uniform['v'].shape[1] == 8 and native['v'].shape[1] == 9
    targets = {tuple(row['loc'][:3]): i for i, row in enumerate(uniform)}
    level = int(uniform['loc'][0, 3])
    assert np.all(uniform['loc'][:, 3] == level)
    n = uniform['v'].shape[-1]
    seen = np.zeros((len(uniform), n, n, n), dtype=bool)
    worst = 0.
    for row in native:
        x, y, z, lev = map(int, row['loc'])
        if lev < level:
            continue
        r = 1 << (lev - level)
        block = targets.get((x // r, y // r, z // r))
        if block is None:
            continue
        m = n // r
        assert m*r == n
        sub = tuple(slice((p % r)*m, (p % r + 1)*m) for p in (z, y, x))
        mask = seen[block][sub]
        assert not mask.any()
        mask[:] = True
        values = row['v'][:8].reshape(8, m, r, m, r, m, r).astype('f8')
        mean = values.mean(axis=(2, 4, 6))
        got = uniform[block]['v'][(slice(None), *sub)]
        # Native values are already rounded to FP32. Bound the input and
        # output rounding errors even where magnetic components cancel.
        scale = np.abs(values).mean(axis=(2, 4, 6))
        err = np.abs(got - mean)
        assert np.all(err <= 2*np.finfo('f4').eps*scale + 1.e-43)
        worst = max(worst, float(err.max()))
    assert seen.all()
    return {'cells': int(seen.size), 'max_abs': worst}


def check_run(directory, steps, start, root_dt=4.8, levels=(5, 1, 3), stride=4):
    """Check a restarted run with no repeated initial frame and a final forced dump."""
    h, b, u = levels
    bh, user = [np.loadtxt(next(directory.glob(f'*.{suffix}.hst')), ndmin=2)
                for suffix in ('bh', 'user')]
    assert bh.shape == (steps * 2**h, 20) and user.shape == (steps, 22)
    assert np.isfinite(bh).all() and np.isfinite(user).all()
    dt = root_dt / 2**h
    np.testing.assert_allclose(bh[:, 0], start+np.arange(1, len(bh)+1)*dt,
                               rtol=0, atol=2e-10)
    np.testing.assert_allclose(bh[:, 1], dt, rtol=1e-13)
    np.testing.assert_array_equal(bh[2**h-1::2**h, 2:], user[:, 2:20])
    np.testing.assert_allclose(bh[:, 18], .008*bh[:, 0], rtol=1e-13)
    assert np.all(bh[:, 19] == 25.)
    summary = {'bh_rows': len(bh), 'identical_root_diagnostics': True}
    frames = {}
    for key, depth in [('bh1', b), ('bh2', b), ('center', u), ('center_amr', 0)]:
        paths = sorted((directory/'bin').glob(f'*.{key}.*.bin'))
        if key == 'center_amr':
            cycle = round(start/root_dt)
            times = [start+i*root_dt for i in range(1, steps+1)
                     if (cycle+i) % stride == 0 or i == steps]
        else:
            times = start + np.arange(1, steps*2**depth+1)*root_dt/2**depth
        assert len(paths) == len(times), (key, len(paths), len(times))
        frames[key] = {}
        for path, target in zip(paths, times):
            t, data = snapshot(path)
            assert abs(t - target) < 2.e-10 and np.isfinite(data['v']).all(), path
            assert np.all(data['v'][:, 0] > 0) and np.all(data['v'][:, 4] > 0)
            if key.startswith('bh'):
                phase = .008*t
                pos = 12.5*np.array([np.cos(phase), np.sin(phase), 0.])
                if key == 'bh2':
                    pos *= -1
                bounds = data['bounds'].reshape(-1, 3, 2)
                assert np.all(bounds[:, :, 0] < pos+2) and np.all(bounds[:, :, 1] > pos-2)
                assert np.all(bounds[:, :, 0].min(axis=0) <= pos-2)
                assert np.all(bounds[:, :, 1].max(axis=0) >= pos+2)
            frames[key][round(t, 8)] = path
        summary[key] = {'frames': len(paths), 'bytes': sum(p.stat().st_size for p in paths)}
    summary['means'] = []
    for t, path in frames['center_amr'].items():
        _, native = snapshot(path)
        _, uniform = snapshot(frames['center'][t])
        summary['means'].append(check_means(uniform, native))
        lookup = {tuple(row['loc']): i for i, row in enumerate(native)}
        for key in ('bh1', 'bh2'):
            _, moving = snapshot(frames[key][t])
            for row in moving:
                ref = native[lookup[tuple(row['loc'])]]
                assert row.tobytes() == ref.tobytes()
    summary['moving_blocks_identical'] = True
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--steps', type=int, default=4)
    parser.add_argument('--start', type=float, default=3072.)
    args = parser.parse_args()
    print(json.dumps(check_run(args.directory, args.steps, args.start), indent=2))
