"""Check the actual CT kernel against GS05 (51), including exact signed zeros.

The manufactured-data problem checks every active edge, all magnetic components
and multiple MeshBlocks. Nonzero fluxes, however small, must retain upwinding.
The one-dimensional face-to-edge copy path must remain unchanged.
"""

import pytest

import test_suite.testutils as testutils


@pytest.mark.parametrize("ndim", [1, 2, 3])
@pytest.mark.parametrize(
    "mode", range(7),
    ids=["positive-zero", "negative-zero", "positive", "negative",
         "tiny-positive", "tiny-negative", "mixed"],
)
def test_ct_corner(ndim, mode):
    flags = [f"problem/flux_mode={mode}"]
    for direction in range(ndim + 1, 4):
        flags += [f"mesh/nx{direction}=1", f"meshblock/nx{direction}=1"]
    testutils.run("inputs/ut_ct_corner.athinput", flags)
