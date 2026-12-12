#!/usr/bin/env python3
"""Generate a pre-refined circular B2 or zero-field H0 wind input."""
import argparse
from itertools import product
import math
from pathlib import Path
import tempfile

import audit_bbh_amr_preseed as audit

TEMPLATE = Path(__file__).resolve().parents[1] / "inputs/dyngr/bbh_bhl.athinput.in"
RADII = (210, 210, 210, 32, 32, 24, 8, 4, 1.6)
ROOT_DT = 4.8


def boxes(points):
    """Coalesce adjacent marked parents without filling gaps."""
    remaining = points.copy()
    while remaining:
        lo = min(remaining)
        hi = list(lo)
        for axis in range(3):
            while True:
                face = [range(a, b + 1) for a, b in zip(lo, hi)]
                face[axis] = [hi[axis] + 1]
                if not all(p in remaining for p in product(*face)):
                    break
                hi[axis] += 1
        remaining.difference_update(product(*(range(a, b + 1) for a, b in zip(lo, hi))))
        yield lo, hi


def generate(separation, steps, finest=9, checkpoints=True, zero_field=False,
             transport=False, horizon=False):
    if separation not in (25, 100) or finest not in (8, 9) or steps < 1:
        raise ValueError("use a=25 or 100, L8 or L9 and positive steps")
    if horizon:
        transport = True
    if transport and separation != 25:
        raise ValueError("transport surfaces require a=25")
    stride = 1 if separation == 25 else 4
    params = dict(SEP=separation, STEPS=steps, TLIM=f"{steps * ROOT_DT:.10f}",
                  LEVELS=finest + 1, XY=4*stride, XZ=8*stride, VOLUME=40*stride,
                  RST=160 if checkpoints else 0,
                  RADII="\n".join(f"refinement_radius_level_{i} = {r}"
                                  for i, r in enumerate(RADII[:finest], 1)))
    text = TEMPLATE.read_text()
    if zero_field:
        text = text.replace("B2 magnetized", "H0 zero-field")
        text = text.replace("basename = bhl_a", "basename = h0_a")
        text = text.replace("wind_beta = 100", "wind_zero_field = true")
    if transport:
        overlay = TEMPLATE.with_name("bbh_bhl_transport.athinput").read_text()
        options, history = overlay.split("<problem>")[1].split("<output10>")
        if horizon:
            options += "wind_horizon = true\n"
        text = text.replace("<output1>", options.strip() + "\n\n<output1>")
        text += "\n<output10>" + history
    for key, value in params.items():
        text = text.replace(f"@{key}@", str(value))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "input"
        path.write_text(text.replace("@REGIONS@", ""))
        blocks = audit.parse_athinput(path)
        geo = audit.geometry_from_input(blocks)
        parents = audit.required_floor_parents(blocks, geo)
        omega = separation ** -1.5
        for level, r in enumerate(RADII[:finest], 1):
            mark = parents.setdefault(level, set())
            for t, sign in product(range(5), (-1, 1)):
                angle = omega * ROOT_DT * t / 4
                x = 0.5 * sign * separation
                mark.update(audit.intersecting_parents(
                    geo, level-1, (x*math.cos(angle), x*math.sin(angle), 0.0),
                    r + ROOT_DT/8))
        regions = []
        for level in range(1, finest+1):
            width = geo.block_width(level-1, 0)
            for lo, hi in boxes(parents[level]):
                lines = [f"<refined_region{len(regions)+1}>", f"level = {level}"]
                for a in range(3):
                    for tag, pos in (("min", lo), ("max", hi)):
                        coord = geo.lower[a] + (pos[a]+0.5)*width
                        lines.append(f"x{a+1}{tag} = {coord}")
                regions.append("\n".join(lines) + "\n")
        text = text.replace("@REGIONS@", "\n".join(regions))
        path.write_text(text)
        tree = audit.model_refined_regions(audit.parse_athinput(path), geo)
        leaves = tree.leaf_locations()
        internal = tree.internal_locations()
        for level, points in parents.items():
            if any(audit.Location(geo.root_level+level-1, *p) not in internal
                   for p in points):
                raise ValueError("initial tracker coverage failed")
        work = sum(1 << (p.level-geo.root_level) for p in leaves)
        return text, len(leaves), work


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--separation", type=int, choices=(25, 100), required=True)
    parser.add_argument("--steps", type=int, default=3)
    parser.add_argument("--finest", type=int, choices=(8, 9), default=9)
    parser.add_argument("--no-checkpoints", action="store_true")
    parser.add_argument("--zero-field", action="store_true", help="initialize H0 with B=0")
    parser.add_argument("--transport", action="store_true",
                        help="add synchronized transport and L5 component histories")
    parser.add_argument("--horizon", action="store_true",
                        help="include the exterior trace and local drag proxies, implies --transport")
    args = parser.parse_args()
    text, count, work = generate(args.separation, args.steps, args.finest,
                                 not args.no_checkpoints, args.zero_field, args.transport,
                                 args.horizon)
    args.output.write_text(text)
    print(f"{args.output}  blocks={count}  first-step block updates={work}")
