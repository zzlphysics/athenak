"""B2 inlet, moving-surface flux normalization, growth and restart tests."""
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from compare_athenak_restart_payloads import compare_restart_payloads  # noqa: E402
from generate_bbh_wind import generate  # noqa: E402


def smoke():
    text = (ROOT / "inputs/dyngr/effective_bbh_amr_subcycle_smoke.athinput").read_text()
    text = text.split("<output1>")[0].replace("ix1_bc = outflow", "ix1_bc = user")
    # Force both growth and coarse/fine interaction in a small bounds-checking run.
    text = re.sub(r"(?m)^(nx[123]) + = 32$", r"\1 = 16", text)
    text = text.replace("<mesh_refinement>", "<mesh_refinement>\ndynamic_field_capacity = true")
    text = text.replace("1.3333333333333333", "1.6666666666666667")
    text = text.replace("<time>", "<time>\nroot_dt_max = 0.3")
    text = re.sub(r"(?m)^omega +.*$", "omega = 0.008", text)
    text = re.sub(r"(?m)^separation +.*$", "separation = 25", text)
    text = re.sub(r"(?m)^rho0 +.*$", "rho0 = 1", text)
    return text + """
initial_data = bhl
wind_speed = 0.1
wind_sound_speed = 0.05
wind_beta = 100
wind_nmu = 32
refinement_lookahead_samples = 5
user_hist = true
<output1>
file_type = hst
data_format = %.17e
dcycle = 1
<output2>
file_type = rst
dcycle = 1
<output3>
file_type = log
write_zeros = true
dcycle = 1
"""


def run(d, *options, restart=None, fail=False, text=None):
    d.mkdir()
    inp = d / "wind.athinput"
    inp.write_text(text or smoke())
    source = ["-i", str(inp)] if restart is None else ["-r", str(restart)]
    if restart is not None and text:
        source.extend(["-i", str(inp)])
    serial = os.environ.get("ATHENA_SERIAL_TEST_EXE")
    launch = [serial] if serial else [shutil.which("mpirun") or "mpiexec", "-np", "2",
                                     "./athena"]
    cmd = [*launch, *source, "-d", str(d), "time/nlim=3", *options]
    res = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         timeout=240, check=False)
    (d / "run.log").write_text(res.stdout)
    assert bool(res.returncode) == fail, res.stdout[-3000:]
    if not fail:
        assert "Terminating on cycle limit" in res.stdout
    return res.stdout


def test_bhl_surface_and_restart(tmp_path):
    d, r = tmp_path/"base", tmp_path/"restart"
    log = run(d)
    assert "Resident field growth" in log
    rows = [[float(x) for x in line.split()] for line in next(d.glob("*.user.hst"))
            .read_text().splitlines() if line.strip() and not line.startswith("#")]
    assert len(rows) == 4 and all(len(row) == 22 for row in rows)
    for row in rows:
        assert all(map(math.isfinite, row))
        assert row[18] == pytest.approx(0.008*row[0])
        assert row[19] == 25
        assert row[20] < 1e-8
        assert row[21] < 1e-7
    # In a uniform vertical field the hemisphere projects to an ellipse of
    # area pi R^2 / W_orbit. Both components have R=1 and speed 0.1.
    gamma = 5/3
    p = 0.05**2/(gamma*(1-0.05**2/(gamma-1)))
    expected = math.pi * math.sqrt(2*p/100)
    for idx in (2, 10):
        assert rows[0][idx+1] == pytest.approx(expected, rel=1e-10)
        assert rows[0][idx+2] == pytest.approx(0, abs=1e-12)
        assert rows[0][idx+3] == pytest.approx(expected, rel=1e-10)
    files = sorted((d / "rst").glob("*.rst"))
    run(r, restart=files[1])
    match = compare_restart_payloads(files[-1], sorted((r/"rst").glob("*.rst"))[-1])
    assert match["match"], match
    err = run(tmp_path/"changed", "problem/wind_beta=90", restart=files[1], fail=True)
    assert "restart contract" in err


@pytest.mark.parametrize("option, message", [
    ("problem/wind_speed=1", "invalid BHL"),
    ("problem/wind_beta=-1", "invalid BHL"),
    ("mesh/ix1_bc=outflow", "ix1_bc=user"),
    ("problem/chi1=0.5", "nonspinning"),
])
def test_bhl_invalid(tmp_path, option, message):
    assert message in run(tmp_path/"invalid", option, fail=True)


def test_bhl_mesh():
    for a, n, work in [(25, 15632, 1931072), (100, 17228, 1902272)]:
        text, total, updates = generate(a, 3)
        assert (total, updates) == (n, work)
        assert "@" not in text
    text, count, _ = generate(25, 2, 8, zero_field=True, horizon=True)
    assert "wind_horizon = true" in text and "wind_transport = true" in text
    assert count == 13952 and "wind_zero_field = true" in text and "wind_beta" not in text
    assert text.count("<problem>") == 1 and "subcycle_level = 5" in text
    with pytest.raises(ValueError):
        generate(100, 2, transport=True)


def test_bhl_geometry(tmp_path):
    out = tmp_path/"geometry"
    subprocess.run(["c++", "-std=c++17", "-O2", "-I", str(ROOT/"src"),
                    str(Path(__file__).with_name("bhl_geometry.cpp")), "-o", str(out)],
                   check=True)
    subprocess.run([str(out)], check=True)


@pytest.mark.parametrize("zero", [True, False])
def test_bhl_transport(tmp_path, zero):
    """AMR growth, H0, analytic uniform flux, restart continuity, no state change."""
    import numpy as np
    from check_bbh_horizon import analyze as check_horizon
    from check_bbh_transport import analyze, history
    opts = ("wind_nmu = 32\nwind_transport = true\nwind_horizon = true\nwind_double_order = true\n"
            "wind_zero_field = "+str(zero).lower())
    text = smoke().replace("48.0", "192.0").replace("wind_nmu = 32", opts)
    base, split, plain = [tmp_path/k for k in ("base", "split", "plain")]
    log = run(base, text=text)
    assert "Resident field growth" in log
    rst = sorted((base/"rst").glob("*.rst"))
    run(split, restart=rst[1])
    run(plain, "problem/wind_transport=false", "problem/wind_double_order=false",
        "problem/wind_horizon=false", text=text)
    for pattern in ("*.bhl.tsv", "*.horizon.tsv", "*.gravity.tsv"):
        assert not list(plain.glob(pattern))
    for pattern, size in (("*.horizon.tsv", 10), ("*.gravity.tsv", 4)):
        samples = np.genfromtxt(next(base.glob(pattern)), names=True)
        resumed = np.genfromtxt(next(split.glob(pattern)), names=True)
        assert len(samples) == 4*size and np.array_equal(samples[2*size:], resumed)
        if size == 10:
            initial = samples[:10]
            press = .05**2/((5/3)*(1-.05**2/(2/3)))
            field = 0 if zero else np.sqrt(2*press/(100*.99))
            assert np.allclose(initial["flux"], np.pi*initial["r"]**2*np.sqrt(.99)*field)
            assert np.allclose(initial["north"], initial["flux"])
            assert np.allclose(initial["net"], 0, atol=1.e-11)
            assert np.allclose(samples["ldot_z"], -samples["jdot_out_z"])
            assert np.allclose(samples["edot"], samples["edot_gas"]+samples["edot_em"])
    for other in [plain, split]:
        ref = sorted((other/"rst").glob("*.rst"))[-1]
        result = compare_restart_payloads(rst[-1], ref)
        assert result["match"], result
    root = np.loadtxt(next(base.glob("*.user.hst")))
    assert np.isfinite(root).all()
    assert np.array_equal(root, np.loadtxt(next(plain.glob("*.user.hst"))))
    for pattern in ["*.bhl.tsv", "*.wake.tsv"]:
        def read(d):
            return np.genfromtxt(next(d.glob(pattern)), names=True, dtype=None, encoding="utf-8")
        a = read(base)
        assert np.array_equal(a[a["cycle"] > 1], read(split))
        for field in set(a.dtype.names)-{"kind"}:
            assert np.isfinite(a[field]).all()
        if "ct_max" in a.dtype.names:
            assert np.all(a["volume"] == 128000)
            assert np.all(a["ct_max"] == 0) == zero
            continue
        assert len(a) == 4*2*19
        assert np.allclose(a["positive"]-a["negative"], a["mdot"])
        assert np.all(a["shell_mass"] >= 0)
        for h in [1, 2]:
            mask = (a["hole"] == h) & (a["r"] == 1) & (a["nmu"] == 32)
            assert np.allclose(a["mdot"][mask], root[:, 2+8*(h-1)])
        sphere = a[(a["cycle"] == 0) & (a["kind"] == "sphere")]
        expected = np.pi*sphere["r"]**2*np.where(sphere["hole"] == 0, 1., np.sqrt(.99))
        p = .05**2/((5/3)*(1-.05**2/(2/3)))
        expected *= 0 if zero else np.sqrt(2*p/(100*.99))
        assert np.allclose(sphere["flux"], expected)
        assert np.allclose(sphere["north"], expected)
        assert np.allclose(sphere["net"], 0, atol=1.e-11)
        plane = a[(a["cycle"] == 0) & (a["kind"] == "plane")]
        assert np.all(plane["mdot"] > 0) and np.allclose(plane["area"], 1600)
        if zero:
            for name in ["flux", "net", "north", "pb", "pem", "em_n", "em_y"]:
                assert np.all(a[name] == 0)
            assert np.all(root[:, [3,4,5,6,9,11,12,13,14,17,20]] == 0)
    change = "problem/wind_zero_field="+str(not zero).lower()
    assert "restart contract" in run(tmp_path/"changed", change, restart=rst[1], fail=True)
    report = analyze([base], zero, tmp_path/"budget.csv")
    assert report["frames"] == 4 and report["windows"] == {}
    assert len(report["budget"]) == 14 and report["nmu"] == [32, 64]
    # The smoke mesh starts at L0. Turn on L1 samples after the first regrid.
    high = tmp_path/"high"
    overlay = (ROOT/"inputs/dyngr/bbh_bhl_transport.athinput").read_text()
    overlay = "<output10>"+overlay.split("<output10>")[1].replace("level = 5", "level = 1")
    run(high, text=overlay, restart=rst[1])
    _, _, sub, inner = history([high], zero, samples_per_root=2)
    assert sub.shape == (4, 20) and inner.shape == (4, 6)
    assert check_horizon([base], zero)["samples_per_hole"] == 4
    output = tmp_path/"surface_checks"
    summary = check_horizon([high], zero, output, samples_per_root=2)
    assert summary["samples_per_hole"] == 4 and summary["invalid_surfaces"] == 0
    for name in ("horizon", "drag"):
        data = np.genfromtxt(output/f"{name}.csv", delimiter=",", names=True)
        assert len(data) == 8
    surface_path = next(high.glob("*.horizon.tsv"))
    lines = surface_path.read_text().splitlines()
    row = lines[1].split()
    row[4] = "0"
    lines[1] = " ".join(row)
    surface_path.write_text("\n".join(lines))
    with pytest.raises(ValueError, match="missing support"):
        check_horizon([high], zero, samples_per_root=2)
    assert compare_restart_payloads(rst[-1], sorted((high/"rst").glob("*.rst"))[-1])["match"]
    with pytest.raises(ValueError, match="duplicate root"):
        analyze([base, split], zero)
    path = next(split.glob("*.bhl.tsv"))
    path.write_text("\n".join(path.read_text().splitlines()[:-1]))
    with pytest.raises(ValueError, match="missing surface"):
        analyze([split], zero)


def test_bhl_substep_output(tmp_path):
    """Refine, enable the overlay on a closed checkpoint and resume it again."""
    from check_bbh_substep import check_run, snapshot
    import numpy as np

    # A local serial build can run this test without an MPI launcher.
    serial = os.environ.get("ATHENA_SERIAL_TEST_EXE")
    launch = [serial] if serial else [shutil.which("mpirun") or "mpiexec", "-np", "2",
                                     "./athena"]

    def evolve(name, stop, rst=None, overlay="", fail=False, overrides=()):
        d = tmp_path/name
        d.mkdir()
        cmd = [*launch, "-d", str(d), f"time/nlim={stop}", *overrides]
        if rst:
            cmd.extend(["-r", str(rst)])
        if not rst or overlay:
            inp = d/"input"
            inp.write_text(overlay or smoke())
            cmd.extend(["-i", str(inp)])
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, timeout=240, check=False)
        (d/"run.log").write_text(res.stdout)
        assert bool(res.returncode) == fail, res.stdout[-3000:]
        return d

    base = evolve("base", 4)
    restarts = sorted((base/"rst").glob("*.rst"))
    # Production B2 headers exceed 40 KiB. Split the terminator across two
    # chunks and include its spelling in a comment to check the binary seek.
    source = tmp_path/"large-header.rst"
    with restarts[2].open("rb") as src, source.open("wb") as dst:
        for line in src:
            if line == b"<par_end>\n":
                break
            dst.write(line)
        else:
            pytest.fail("source checkpoint lacks its parameter terminator")
        dst.write(b"# marker in comment: <par_end>\n")
        dst.write(b"#" + b" "*(65536+4096-6-dst.tell()) + b"\n")
        assert dst.tell()%4096 == 4092
        dst.write(b"<par_end>\n")
        shutil.copyfileobj(src, dst)
    overlay = (ROOT/"inputs/dyngr/bbh_bhl_substep.athinput").read_text()
    overlay = overlay.replace("subcycle_level = 5", "subcycle_level = 2")
    overlay = overlay.replace("subcycle_level = 3", "subcycle_level = 1")
    overlay = overlay.replace("uniform_level = 6", "uniform_level = 1")
    overlay = re.sub(r"(?m)^region_half_width([123]) = \d+", r"region_half_width\1 = 48",
                     overlay).replace("dcycle = 4 ", "dcycle = 1 ")
    full = evolve("full", 4, source, overlay)
    result = check_run(full, 2, .6, .3, (2, 1, 1), 1)
    assert [v["cells"] for v in result["means"]] == [32**3]*2
    assert result["bh_rows"] == 8
    checkpoints = sorted((full/"rst").glob("*.rst"))
    assert compare_restart_payloads(restarts[-1], checkpoints[-1])["match"]
    child = evolve("child", 4, checkpoints[0])
    check_run(child, 1, .9, .3, (2, 1, 1), 1)
    assert compare_restart_payloads(checkpoints[-1], next((child/"rst").glob("*.rst")))["match"]
    np.testing.assert_array_equal(np.loadtxt(next((child).glob("*.bh.hst"))),
                                  np.loadtxt(next(full.glob("*.bh.hst")))[4:])
    for path in (child/"bin").glob("*.bin"):
        # Counter continuity as well as equality of each substep field.
        t, data = snapshot(path)
        ref_t, ref = snapshot(full/"bin"/path.name)
        assert t == ref_t and data.tobytes() == ref.tobytes()

    for name, flags, message in [
        ("badlevel", ("output10/subcycle_level=3",), "exceeds occupied depth"),
        ("badregion", ("output13/region_half_width1=23",), "must align"),
        ("stale", ("output14/subcycle_level=2",), "unsynchronized MeshBlock"),
        ("duplicate", ("output12/id=bh1",), "duplicate subcycle binary id"),
    ]:
        text = overlay + ("subcycle_level = 1\n" if name == "stale" else "")
        failed = evolve(name, 3, source, text, True, flags)
        assert message in (failed/"run.log").read_text()
