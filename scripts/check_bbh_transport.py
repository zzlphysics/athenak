#!/usr/bin/env python3
"""Validate a=25 BHL transport histories, audit shell budgets and fit orbital modes.

Supply directories in chronological order, one trajectory per argument group.
Files at restart boundaries may be in separate directories. Gaps and duplicate
frames are errors. A short validation run never earns an orbital detection.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

OMEGA = .008
PERIOD = 2*np.pi/OMEGA
REFERENCE = 168.
RADII = [1, 1.25, 1.5, 2, 4, 8, 10]
SURFACES = [(h, r) for h in (1, 2) for r in RADII] + [
    (0, r) for r in (32, 64, 80, 120, 160)]
SHELLS = [(i, [i-1]) for i in range(14) if i % 7] + [(14, [6, 13]), (15, [14])]
LEGACY = [0, 7]     # horizon-scale geometric excision boundary
EXTERIOR = [3, 10]  # 2 M, original innermost independent exterior pair
INNER = [1, 2, 3, 8, 9, 10]
LABELS = [f"bh{h}_r{r}" if h else f"com_r{r}" if r < 80 else f"x{r}" for h, r in SURFACES]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def table(path):
    a = np.genfromtxt(path, names=True, dtype=None, encoding="utf-8", ndmin=1)
    require(len(a) > 0, f"no samples in {path}")
    for key in a.dtype.names:
        if key != "kind":
            require(np.isfinite(a[key]).all(), f"invalid {key} in {path}")
    return a


def history(paths, h0=False, samples_per_root=32):
    """Return (nstep, norder, 19) synchronized surfaces and 1D wake and BH tables."""
    require(samples_per_root >= 2, "a substep history requires at least two samples per step")
    batches, boxes, local, inner = [], [], [], []
    for folder in paths:
        files = list(Path(folder).glob("*.bhl.tsv"))
        require(len(files) == 1, f"need exactly one .bhl.tsv in {folder}")
        base = str(files[0])[:-len(".bhl.tsv")]
        data, box = table(files[0]), table(base+".wake.tsv")
        n = len(box)
        orders = np.unique(data["nmu"])
        require(len(orders) in (1, 2) and orders[0] >= 8 and
                (len(orders) == 1 or orders[1] == 2*orders[0]), "invalid angular orders")
        require(len(data) == n*len(orders)*19, "missing surface rows")
        a = data.reshape(n, len(orders), 19)
        require(np.all(a["nmu"] == orders[None, :, None]), "inconsistent angular orders")
        for col in ("cycle", "time", "phase"):
            require(np.all(a[col] == box[col][:, None, None]), f"{col} mismatch")
        require(np.all(a["hole"] == np.array(SURFACES)[:, 0]) and
                np.all(a["r"] == np.array(SURFACES)[:, 1]) and
                np.all(a["kind"] == ["sphere"]*16+["plane"]*3), "surface layout mismatch")
        require(np.all(a["nq"] == a["nmu"]**2*np.where(a["kind"] == "plane", 1, 2)),
                "incomplete angular coverage")
        require(np.allclose(a["area"][:, :, 14:16], 4*np.pi*np.array([32, 64])**2)
                and np.allclose(a["area"][:, :, 16:], 1600)
                and np.allclose(box["volume"], 128000), "area or volume mismatch")
        require(np.all(a["shell_mass"] >= 0) and
                np.all(a["shell_mass"] == a["shell_mass"][:, :1]), "invalid inventory")
        require(np.all(a["positive"] >= 0) and np.all(a["negative"] >= 0) and
                np.allclose(a["mdot"], a["positive"]-a["negative"], atol=1.e-9),
                "bad signed mass flux")
        root = np.loadtxt(base+".user.hst", ndmin=2)
        require(root.shape == (n, 22) and np.isfinite(root).all() and
                np.allclose(root[:, 0], box["time"], rtol=0, atol=1.e-8) and
                np.allclose(root[:, 18], box["phase"]) and np.allclose(root[:, 19], 25),
                "root history mismatch")
        for i, field in enumerate(("mdot", "flux", "net", "north", "pem", "edot", "ldot")):
            require(np.allclose(a[field][:, 0, LEGACY], root[:, [2+i, 10+i]],
                                rtol=1.e-10, atol=1.e-10), f"legacy mismatch for {field}")
        if h0:
            for field in ("flux", "net", "north", "pem", "pb", "em_n", "em_y", "pb_y", "pb_z"):
                require(np.all(a[field] == 0), f"H0 nonzero {field}")
            for field in ("ct_max", "pb", "pb_y", "pb_z", "y_pb"):
                require(np.all(box[field] == 0), f"H0 nonzero {field}")
            require(np.all(root[:, [9, 17, 20]] == 0), "H0 nonzero phi or divB")
        else:
            require(np.all(box["ct_max"] > 0), "expected magnetized history, use --zero-field for H0")
        subfile = Path(base+".bh.hst")
        require(subfile.exists() == Path(base+".inner.tsv").exists(),
                "component and exterior substep histories must be paired")
        if subfile.exists():
            sub = np.loadtxt(subfile, ndmin=2)
            require(sub.shape[1] == 20 and np.isfinite(sub).all()
                    and np.allclose(sub[:, 18], OMEGA*sub[:, 0]) and np.all(sub[:, 19] == 25),
                    "bad high-frequency data")
            if h0:
                require(np.all(sub[:, [3,4,5,6,9,11,12,13,14,17]] == 0), "magnetized H0 substep")
            ext = table(base+".inner.tsv")
            require(len(ext) == 6*len(sub), "missing exterior substep rows")
            ext = ext.reshape(-1, 6)
            require(np.all(ext["hole"] == [1, 1, 1, 2, 2, 2]) and
                    np.all(ext["r"] == [1.25, 1.5, 2]*2) and
                    np.allclose(ext["time"], sub[:, 0, None], rtol=0, atol=1.e-8) and
                    np.allclose(ext["phase"], sub[:, 18, None]) and
                    np.allclose(ext["mdot"], ext["positive"]-ext["negative"]),
                    "exterior history layout or transport mismatch")
            if h0:
                for name in ("flux", "net", "north", "pem", "pb", "em_n", "em_y"):
                    require(np.all(ext[name] == 0), "magnetized H0 exterior history")
            inner.append(ext)
            # Fresh starts may have an initial sample at t=0.
            for j, (row, cycle) in enumerate(zip(root, box["cycle"])):
                if cycle == 0:
                    continue
                match = np.flatnonzero(abs(sub[:, 0]-row[0]) < 1.e-8)
                require(len(match) == 1 and np.allclose(row[2:20], sub[match[0], 2:20],
                                                      rtol=1.e-10, atol=1.e-10),
                        "missing or inconsistent substep endpoint")
                for name in ("mdot", "flux", "pb", "em_n", "mask_weight", "buffer_area"):
                    require(np.allclose(ext[name][match[0]], a[name][j, 0, INNER],
                                        rtol=1.e-10, atol=1.e-10), "exterior endpoint mismatch")
            local.append(sub)
        batches.append(a)
        boxes.append(box)
    a, box = np.concatenate(batches), np.concatenate(boxes)
    require(np.all(np.diff(box["cycle"]) == 1) and np.all(np.diff(box["time"]) > 0),
            "missing, out-of-order or duplicate root output")
    require(np.all(a["nmu"] == a["nmu"][:1]) and np.allclose(
        box["phase"], OMEGA*box["time"], rtol=0, atol=1.e-8), "changed sampling or phase offset")
    require(not local or len(local) == len(batches), "incomplete substep history")
    sub = np.concatenate(local) if local else None
    if sub is not None:
        require(np.all(np.diff(sub[:, 0]) > 0), "duplicate or out-of-order substeps")
        # Match each interval against its equal substeps, including the
        # first interval after a restart. No assumption about the next dt column.
        left = 0
        for i, t in enumerate(box["time"]):
            right = np.searchsorted(sub[:, 0], t+1.e-8)
            if box["cycle"][i] == 0:
                require(right <= 1, "unexpected initial samples")
            else:
                require(right-left == samples_per_root, "missing or duplicate substeps")
                times = sub[left:right, 0]
                start = box["time"][i-1] if i else times[0]-(times[1]-times[0])
                require(np.allclose(times, np.linspace(start, t, samples_per_root+1)[1:],
                                    rtol=0, atol=1.e-8),
                        "nonuniform substeps")
            left = right
        require(left == len(sub), "extra substep samples")
    return a, box, sub, np.concatenate(inner) if inner else None


def budgets(t, a, sub=None, inner_hst=None):
    """Return interval-centered storage, predicted rate and unassigned remainder.

    Integrate the innermost flux on actual L5 sample times where available.
    The flux at the left endpoint is always taken from the previous root row.
    """
    dt = np.diff(t)
    require(np.all(dt > 0), "nonpositive time interval")
    mdot = a["mdot"]
    gross = a["positive"]+a["negative"]
    rate = .5*(mdot[:-1]+mdot[1:])
    if sub is not None:
        for j, (lo, hi) in enumerate(zip(t, t[1:])):
            i0, i1 = np.searchsorted(sub[:, 0], [lo+1.e-8, hi+1.e-8])
            time = np.r_[lo, sub[i0:i1, 0]]
            indices = LEGACY
            samples = sub[i0:i1, [2, 10]]
            if inner_hst is not None:
                indices = LEGACY + INNER
                samples = np.column_stack((samples, inner_hst["mdot"][i0:i1]))
            flux = np.vstack((mdot[j, indices], samples))
            rate[j, indices] = np.einsum("i,ij->j", np.diff(time),
                                        .5*(flux[1:]+flux[:-1]))/dt[j]
    out = {}
    for outer, inner in SHELLS:
        storage = np.diff(a["shell_mass"][:, outer])/dt
        supply = rate[:, outer]-rate[:, inner].sum(1)
        total = gross[:, outer]+gross[:, inner].sum(1)
        scale = .25*(total[:-1]+total[1:])
        out[LABELS[outer]] = (storage, supply, storage-supply, scale)
    return out

def modes(t, values):
    """Complex coefficient C=cosine+i*sine, after fitting a common linear trend."""
    phase = OMEGA*t
    matrix = np.column_stack((np.ones(len(t)), (t-t.mean())/PERIOD, np.cos(phase),
                              np.sin(phase), np.cos(2*phase), np.sin(2*phase)))
    b, _, rank, _ = np.linalg.lstsq(matrix, values, rcond=None)
    require(rank == 6, "rank-deficient phase coverage")
    return b[2::2]+1j*b[3::2], values-np.einsum("ij,j...->i...", matrix, b)


def harmonics(t, rates):
    """Input has one column per component or a single common surface."""
    c, _ = modes(t, rates)
    mean = float(np.mean(rates.sum(1)))
    summary = dict(mean=mean, samples=len(t))
    for k, row in enumerate(c, 1):
        z = row.sum()
        scale = np.abs(row).sum()
        eps = np.abs(rates).mean()*1.e-10
        summary[f"k{k}"] = dict(
            components=[[v.real, v.imag] for v in row], absolute=float(abs(z)),
            relative=float(abs(z)/mean) if mean > eps else None,
            peak_deg=float(np.angle(z, deg=True) % 360 / k) if abs(z) > eps else None,
            reinforcement=float(abs(z)/scale) if len(row) > 1 and scale > eps else None)
    z = c[1].sum()
    if mean > np.abs(rates).mean()*1.e-10:
        summary["C2_normalized"] = [float(z.real/mean), float(z.imag/mean)]
        summary["S168"] = float((z*np.exp(-2j*np.deg2rad(REFERENCE))).real/mean)
    return summary


def lagged_residuals(t, x, y):
    """Positive lag means x leads y. No interpolation across a window edge."""
    _, residual = modes(t, np.column_stack((x, y)))
    first, second = residual.T
    if np.any(residual.std(0) <= 1.e-11*np.maximum(np.abs([x, y]).mean(1), 1.e-30)):
        return None
    # Report the whole prespecified curve. Maximizing over lags alone
    # produces a large correlation even for unrelated red noise.
    results = []
    for lag in np.arange(-192, 193, 9.6):
        shifted = t+lag
        valid = (shifted >= t[0]) & (shifted <= t[-1])
        left = first[valid]
        right = np.interp(shifted[valid], t, second)
        corr = None
        if left.std() > 0 and right.std() > 0:
            corr = float(np.corrcoef(left, right)[0, 1])
        results.append([round(float(lag), 2), corr])
    return results


def windows(t, a, budget):
    """Only complete, adequately sampled windows enter the orbital test."""
    if len(t) < 32:
        return {}
    result = {}
    for label, begin, end in (("A", 5, 9), ("B", 9, 13)):
        lo, hi = begin*PERIOD, end*PERIOD
        if t[0] > lo or t[-1] < hi:
            continue
        mask = (t >= lo) & (t < hi)
        if np.diff(np.r_[lo, t[mask], hi]).max() > PERIOD/32:
            continue
        f = a["mdot"]
        per = []
        for j in range(begin, end):
            m = (t >= j*PERIOD) & (t < (j+1)*PERIOD)
            per.append(harmonics(t[m], f[m][:, EXTERIOR]))
        block = {"per_orbit": per, "mass": {}, "residual_2omega_over_accretion": {}}
        for i, radius in enumerate(RADII+[32, 64, 80, 120, 160]):
            indices = [i, i+7] if i < 7 else [i+7]
            name = f"r{radius}" if radius < 80 else f"x{radius}"
            block["mass"][name] = harmonics(t[mask], f[mask][:, indices])
        near = block["mass"]["r2"]
        require(near["mean"] > 0, "nonpositive mean accretion")
        block["aligned_orbits"] = sum(
            item["k2"]["peak_deg"] is not None and
            abs((item["k2"]["peak_deg"]-REFERENCE+90) % 180-90) <= 25 for item in per)
        centers = .5*(t[:-1]+t[1:])
        use = (centers >= lo) & (centers < hi)
        for key, (_, _, err, _) in budget.items():
            c, _ = modes(centers[use], err[use])
            block["residual_2omega_over_accretion"][key] = float(abs(c[1])/near["mean"])
        # The physically audited budget terminates at 2 M. Preserve individual
        # contaminated inner shells above but keep them out of the exterior sum.
        summed = np.sum([budget[LABELS[i]][2] for i, _ in SHELLS
                         if SURFACES[i][1] > 2], axis=0)
        c, _ = modes(centers[use], summed[use])
        block["residual_2omega_over_accretion"]["exterior_sum"] = float(abs(c[1])/near["mean"])
        block["near"] = {}
        for key in ("flux", "north", "pb", "lnK", "em_n", "em_y"):
            quantity = a[key][mask][:, EXTERIOR]
            block["near"][key] = harmonics(t[mask], quantity)
        # Use raw magnetic flux. phi has an explicit mdot denominator.
        accretion = f[mask][:, EXTERIOR].sum(1)
        leading = {key: a[key][mask][:, EXTERIOR].sum(1) for key in ("flux", "pb", "em_n")}
        leading.update(r10=f[mask][:, [6, 13]].sum(1), r32=f[mask, 14], r64=f[mask, 15])
        block["residual_lag_M_to_r2"] = {
            key: lagged_residuals(t[mask], x, accretion) for key, x in leading.items()}
        for key in ("mdot", "flux"):
            left, right = a[key][mask][:, EXTERIOR].T
            if np.all(left+right > 0):
                diff = (left-right)/(left+right)
                c, _ = modes(t[mask], diff)
                block[key+"_partition_C1"] = [float(c[0].real), float(c[0].imag)]
        # Predeclared sensitivity checks for harmonic leakage and grid imprint.
        theta = OMEGA*t[mask]
        for label2, extra in (
                ("k3k4", [fn(k*theta) for k in (3, 4) for fn in (np.cos, np.sin)]),
                ("L8_grid", [fn(2*np.pi*16*12.5*pos) for pos in (np.cos(theta), np.sin(theta))
                             for fn in (np.cos, np.sin)])):
            design = np.column_stack([np.ones(len(theta)), theta-theta.mean(),
                                      np.cos(theta), np.sin(theta), np.cos(2*theta),
                                      np.sin(2*theta), *extra])
            coeff, _, rank, _ = np.linalg.lstsq(design, accretion, rcond=None)
            if rank == design.shape[1]:
                angle = 2*np.deg2rad(REFERENCE)
                block["S168_"+label2] = float((coeff[4]*np.cos(angle)+coeff[5]*np.sin(angle))
                                              /near["mean"])
        result[label] = block
    return result


def compare_windows(b2, h0):
    out = {}
    for key in sorted(b2.keys() & h0.keys()):
        left, right = b2[key]["mass"]["r2"], h0[key]["mass"]["r2"]
        out[key] = dict(delta_S168=left["S168"]-right["S168"],
                        delta_C2=(np.array(left["C2_normalized"])-
                                  np.array(right["C2_normalized"])).tolist(),
                        delta_absolute=left["k2"]["absolute"]-right["k2"]["absolute"])
        out[key]["delta_S168_by_surface"] = {
            name: m["S168"]-h0[key]["mass"][name]["S168"]
            for name, m in b2[key]["mass"].items()
            if "S168" in m and "S168" in h0[key]["mass"][name]}
    return out


def analyze(paths, h0=False, interval_file=None):
    data, box, sub, inner = history(paths, h0)
    t = box["time"].astype(float)
    a = data[:, 0]
    budget = budgets(t, a, sub, inner)
    out = dict(reference_surface_M=2, frames=len(t), subframes=0 if sub is None else len(sub),
               cycles=[int(i) for i in box["cycle"][[0, -1]]], time_M=[t[0], t[-1]],
               nmu=data["nmu"][0, :, 0].tolist(), ct_max=float(box["ct_max"].max()),
               mean_mdot=a["mdot"].mean(0).tolist(), labels=LABELS)
    for field in ("mask_weight", "mask_area", "buffer_weight", "buffer_area"):
        require(np.all((data[field] >= 0) & (data[field] <= 1+1.e-10)), "bad mask fraction")
        out[field+"_max"] = dict(zip(LABELS[:16], data[field].max((0, 1))[:16].tolist()))
    if inner is not None:
        out["exterior_substep_mask"] = float(inner["mask_area"].max())
        out["exterior_substep_buffer"] = float(inner["buffer_area"].max())
    out["unmasked_2M"] = bool(np.all(data["buffer_area"][:, :, EXTERIOR] == 0)
                              and np.all(data["mask_area"][:, :, EXTERIOR] == 0) and
                              (inner is None or (np.all(inner["buffer_area"][:, [2, 5]] == 0)
                               and np.all(inner["mask_area"][:, [2, 5]] == 0))))
    out["windows"] = windows(t, a, budget) if out["unmasked_2M"] else {}
    if len(t) > 1:
        out["budget"] = {}
        for key, (storage, supply, err, scale) in budget.items():
            out["budget"][key] = dict(
                integrated_residual=float(err @ np.diff(t)),
                mean_abs_rate=float(np.average(abs(err), weights=np.diff(t))),
                abs_over_gross=float(abs(err) @ np.diff(t)/(scale @ np.diff(t)))
                if np.any(scale > 0) else None)
        if interval_file:
            with Path(interval_file).open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["left_M", "right_M", "outer_surface", "dM_dt",
                                 "net_supply", "residual_rate", "mean_gross_rate"])
                for key, values in budget.items():
                    for row in zip(t[:-1], t[1:], *values):
                        writer.writerow([*row[:2], key, *row[2:]])
    if data.shape[1] == 2:
        hi = data[:, 1]
        out["quadrature"] = {}
        for name, scale in (("mdot", hi["positive"]+hi["negative"]),
                            ("flux", hi["flux"]), ("pb", hi["pb"])):
            change = abs(hi[name]-a[name])
            rel = np.divide(change, scale, out=np.zeros_like(change, dtype=float),
                            where=scale > 0)
            require(not np.any((scale == 0) & (change != 0)), "undefined quadrature error")
            out["quadrature"][name] = dict(zip(LABELS, rel.max(0).tolist()))
    for key in ("pb", "rho"):
        if np.all(box[key] > 0):
            out[key+"_hemisphere_contrast"] = {
                axis: (box[key+"_"+axis]/box[key]).tolist() for axis in "yz"}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path, help="ordered restart directories")
    parser.add_argument("--zero-field", action="store_true", help="verify H0 in runs")
    parser.add_argument("--compare-h0", nargs="+", type=Path, help="matched H0 directories")
    parser.add_argument("--intervals", type=Path, help="write shell budgets for runs to CSV")
    args = parser.parse_args()
    if args.zero_field and args.compare_h0:
        parser.error("use B2 for the first group when comparing")
    result = analyze(args.runs, args.zero_field, args.intervals)
    if args.compare_h0:
        other = analyze(args.compare_h0, True)
        result = dict(B2=result, H0=other, difference=compare_windows(
            result["windows"], other["windows"]))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
