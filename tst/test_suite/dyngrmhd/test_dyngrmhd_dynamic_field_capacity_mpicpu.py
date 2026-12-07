"""Regression tests for resident-field growth at synchronized BBH regrids."""

from pathlib import Path
import re
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from compare_athenak_restart_payloads import compare_restart_payloads  # noqa: E402

INPUT = ROOT / "inputs/dyngr/subcycling_stable_amr_restart_dyngrmhd.athinput"


def run(directory, dynamic, *, restart=None, extra="", options=(), fail=False):
    directory.mkdir()
    text = INPUT.read_text().replace(
        "<mesh_refinement>\n",
        f"<mesh_refinement>\ndynamic_field_capacity = {str(dynamic).lower()}\n",
    )
    path = directory / "input.athinput"
    path.write_text(text + extra)
    source = ["-i", str(path)] if restart is None else ["-r", str(restart)]
    cmd = [
        shutil.which("mpirun") or "mpiexec", "-np", "2", "./athena", *source,
        "-d", str(directory), "time/nlim=3", "output1/dcycle=0",
        "output2/dcycle=0", "output3/dcycle=0", "output4/dcycle=1",
        "mesh_refinement/num_levels=3", "mesh_refinement/max_nmb_per_rank=48", *options,
    ]
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, timeout=180, check=False)
    (directory / "run.log").write_text(result.stdout)
    assert (result.returncode != 0) == fail, result.stdout[-4000:]
    if not fail:
        assert "Terminating on cycle limit" in result.stdout
    return result.stdout


def checkpoints(d):
    return sorted((d / "rst").glob("*.rst"))


def test_growth_preserves_fields_and_restart(tmp_path):
    fixed, growing, resumed = (tmp_path / d for d in ("fixed", "growing", "resumed"))
    # Exercise the cached density slice on the step after a resize. The high
    # threshold leaves positive user flags intact and marks the other blocks to drop.
    extra = "\n<amr_criterion1>\nmethod = min_max\nvariable = mhd_w_d\nvalue_max = 1e20\n"
    baseline = run(fixed, False, extra=extra)
    log = run(growing, True, extra=extra)
    assert "Resident field growth" not in baseline
    assert re.search(r"Resident field rows on rank 0 = [12] \(limit 48, Tmunu omitted\)", log)
    events = re.findall(r"growth on rank 0 = (\d+) -> (\d+) .required (\d+)", log)
    assert len(events) == 2
    assert int(events[-1][1]) == 48  # rounded growth is clipped to the configured limit
    for old, new, required in events:
        assert int(old) < int(required) <= int(new) <= 48
    left, right = checkpoints(fixed), checkpoints(growing)
    assert len(left) == len(right) == 4
    for a, b in zip(left, right):
        result = compare_restart_payloads(a, b)
        assert result["match"], result
    # Switch from an existing fixed-capacity checkpoint to exact-size storage.
    restarted = run(resumed, True, restart=left[1],
                    options=("mesh_refinement/dynamic_field_capacity=true",))
    assert "Resident field rows on rank 0" in restarted
    assert len(checkpoints(resumed)) == 2
    for a, b in zip(right[2:], checkpoints(resumed)):
        result = compare_restart_payloads(a, b)
        assert result["match"], result


def test_explicit_tensor_output_keeps_storage(tmp_path):
    log = run(tmp_path / "output", True, options=(
        "time/nlim=1", "output1/variable=tmunu_E", "output1/dcycle=1",
        "output4/dcycle=0",
    ))
    assert "Tmunu allocated" in log
    assert len(list((tmp_path / "output/bin").glob("*.bin"))) == 2


@pytest.mark.parametrize("options, message", [
    (("mesh_refinement/max_nmb_per_rank=2",), "Cannot fit"),
    (("time/subcycling=none",), "dynamic_field_capacity requires"),
])
def test_invalid_growth_failures(tmp_path, options, message):
    log = run(tmp_path / "invalid", True, options=("output4/dcycle=0", *options), fail=True)
    assert message in log
