"""B2 inlet, moving-surface flux normalization, growth and restart tests."""
import math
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


def run(d, *options, restart=None, fail=False):
    d.mkdir()
    inp = d / "wind.athinput"
    inp.write_text(smoke())
    source = ["-i", str(inp)] if restart is None else ["-r", str(restart)]
    cmd = [shutil.which("mpirun") or "mpiexec", "-np", "2", "./athena",
           *source, "-d", str(d), "time/nlim=3", *options]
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


def test_bhl_substep_output(tmp_path):
    """Refine, enable the overlay on a closed checkpoint and resume it again."""
    from check_bbh_substep import check_run, snapshot
    import numpy as np
    import os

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
