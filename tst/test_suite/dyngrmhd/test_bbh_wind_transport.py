"""Offline transport regressions. No accelerator or solver needed."""
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "vis/python"))
import check_bbh_transport as transport  # noqa: E402
from check_bbh_wind_volumes import orbit, surface  # noqa: E402


def fields(n):
    return np.zeros((n, 19), dtype=[(k, float) for k in
                    "mdot positive negative flux north lnK pb em_n em_y shell_mass".split()])


def test_budget_signs_and_nonuniform_time():
    t = np.array([0., 4.8, 9.6, 10.])
    a = fields(len(t))
    a["mdot"] = np.arange(1, 20)+t[:, None]
    a["positive"] = a["mdot"]
    for i in [i for i, _ in transport.SHELLS if i != 14]:
        a["shell_mass"][:, i] = 200+t
    # Outer COM 32 encloses both 10 M moving surfaces, rate 15-7-14-t.
    a["shell_mass"][:, 14] = 200-6*t-.5*t**2
    result = transport.budgets(t, a)
    assert len(result) == 14
    for _, _, err, _ in result.values():
        assert np.allclose(err, 0, atol=1.e-12)
    a["shell_mass"][-1, 14] += .1
    result = transport.budgets(t, a)
    assert result["com_r32"][2][-1] == pytest.approx(.25)
    with pytest.raises(ValueError, match="nonpositive"):
        transport.budgets(t[::-1], a)


def test_substep_integration():
    t = np.arange(3.)
    a = fields(3)
    sub = np.zeros((64, 20))
    sub[:, 0] = np.arange(1, 65)/32
    sub[:, 2] = np.sin(np.pi*sub[:, 0])**2
    sub[:, 10] = 2*sub[:, 2]
    result = transport.budgets(t, a, sub)
    assert np.allclose(result["bh1_r1.25"][1], -.5)
    assert np.allclose(result["bh2_r1.25"][1], -1)
    assert np.allclose(result["bh1_r4"][1], 0)


def waves(amplitude):
    t = np.arange(0, transport.PERIOD*13+4.8, 4.8)
    a = fields(len(t))
    phase = t*transport.OMEGA
    signal = amplitude*np.cos(2*(phase-np.deg2rad(168)))
    for i, sign in [(0, 1), (7, -1)]:
        a["mdot"][:, i] = 1+signal+sign*.2*np.sin(phase)
        a["mdot"][:, i+1:i+7] = a["mdot"][:, i, None]
    a["mdot"][:, 14:16] = 2*(1+signal[:, None])
    a["positive"] = a["mdot"]
    return t, a


def test_frozen_windows_and_controls():
    out = []
    for amplitude in (.12, .08):
        t, a = waves(amplitude)
        budget = transport.budgets(t, a)
        result = transport.windows(t, a, budget)
        assert set(result) == {"A", "B"}
        for block in result.values():
            near = block["mass"]["r2"]
            assert near["k1"]["reinforcement"] < 1.e-12
            assert near["k2"]["reinforcement"] == pytest.approx(1)
            # At dt=4.8 the samples do not divide a period exactly. The
            # reference statistic uses the discrete mean over each window.
            assert near["S168"]*near["mean"] == pytest.approx(2*amplitude)
            assert block["aligned_orbits"] == 4
            assert max(block["residual_2omega_over_accretion"].values()) < 1.e-12
        assert not transport.windows(t[:4], a[:4], {})
        assert not transport.windows(t[::20], a[::20], {})
        out.append(result)
    delta = transport.compare_windows(*out)
    assert delta["B"]["delta_S168"] == pytest.approx(
        .24/out[0]["B"]["mass"]["r2"]["mean"]-.16/out[1]["B"]["mass"]["r2"]["mean"])


def test_archived_field_geometry():
    class Uniform:
        def interpolate(self, x):
            # Densitized uniform Bz.
            return np.tile([1, 0, 0, 0, 0, 0, .5], (len(x), 1))

    n = 32
    mu, phi = np.meshgrid(2*(np.arange(n)+.5)/n-1, np.pi*(np.arange(2*n)+.5)/n)
    st = np.sqrt(1-mu*mu)
    normal = np.column_stack(((st*np.cos(phi)).ravel(), (st*np.sin(phi)).ravel(), mu.ravel()))
    for h, r in [(1, 1), (2, 4), (0, 32)]:
        net, pos, neg, flux, signed, north = surface(Uniform(), orbit(174.), h, r, normal)
        expected = .5*np.pi*r**2*(np.sqrt(.99) if h else 1.)
        assert net == pytest.approx(pos-neg)
        assert flux == pytest.approx(expected)
        assert north == pytest.approx(expected)
        assert signed == pytest.approx(0, abs=1.e-11)


def test_detect_injected_budget_harmonic():
    t, a = waves(.12)
    # A spurious addition in the outer shell with 2Ω rate amplitude 0.06.
    dt = np.diff(t)
    injected = .06*np.cos(transport.OMEGA*(t[1:]+t[:-1]))
    a["shell_mass"][:, 15] = 50+np.r_[0., np.cumsum(injected*dt)]
    result = transport.windows(t, a, transport.budgets(t, a))
    for block in result.values():
        error = block["residual_2omega_over_accretion"]
        assert error["exterior_sum"] == pytest.approx(error["com_r64"])
        assert error["exterior_sum"]*block["mass"]["r2"]["mean"] == pytest.approx(.06)
