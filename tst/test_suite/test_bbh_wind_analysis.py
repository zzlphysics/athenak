"""Analytic wind signals, field lines and binary layout for the B2 postprocessor."""
from pathlib import Path
import struct
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "vis/python"))
from analyze_bbh_wind import Volume, coherence, phase_table, trace  # noqa: E402


class WindAnalysis(unittest.TestCase):
    def test_harmonics(self):
        phase = np.linspace(0, 6*np.pi, 241)
        names = ["time", "phase"]
        columns = [phase*125, phase]
        for key in ("mdot", "flux", "pem", "edot", "ldot", "phi"):
            names += [key+"1", key+"2"]
            columns.extend([1+0.1*np.cos(2*phase)+sign*0.3*np.sin(phase)
                            for sign in (1, -1)])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"a.user.hst"
            header = " ".join(f"[{i+1}]={key}" for i, key in enumerate(names))
            np.savetxt(path, np.array(columns).T, header=header)
            folded = phase_table(path)
            self.assertEqual(sum(folded["counts"]), len(phase))
            fit = folded["harmonics"]
            self.assertAlmostEqual(fit["mdot_sum"][0]["amplitude"], 0)
            self.assertAlmostEqual(fit["mdot_sum"][1]["amplitude"], 0.2)
            self.assertAlmostEqual(fit["mdot1"][0]["phase_rad"], np.pi/2)
            self.assertEqual(phase_table(path, start=12*125)["harmonics"], {})

    def test_tracing(self):
        class Uniform:
            lo, hi = np.full(3, -100.), np.full(3, 100.)
            field = np.array([0., 0., 1.])

            def sample(self, point, magnetic):
                return self.field, 0.5

        grid = Uniform()
        centers = np.array([[12.5, 0., 0.], [-12.5, 0., 0.]])
        vel = np.array([[0., 0.1, 0.], [0., -0.1, 0.]])
        for direction, expected in ((2, 0), (0, 8)):
            grid.field = np.eye(3)[direction]
            for step in (0.45, 0.225):
                _, status = trace(grid, centers, vel, 8, 50., step)
                self.assertEqual(sum(s["end"] == "bridge_candidate" for s in status),
                                 expected)

    def test_cube(self):
        params = "<mesh>\n" + "".join(
            f"nx{i} = 4\nx{i}min = 0\nx{i}max = 4\n" for i in (1, 2, 3))
        params += "<meshblock>\nnx1 = 4\nnx2 = 4\nnx3 = 4\n"
        header = ("Athena binary output version=1.1\nsize of preheader=5\n"
                  "time=0\ncycle=0\nsize of location=8\nsize of variable=4\n"
                  "number of variables=9\n"
                  "variables: dens velx vely velz press bcc1 bcc2 bcc3 temperature\n"
                  f"header offset={len(params)}\n"+params)
        record = struct.pack("=10i6d", *([0, 3]*3+[0]*4+[0., 4.]*3))
        z, y, x = np.mgrid[0:4, 0:4, 0:4]+0.5
        fields = np.stack([i+x+2*y+3*z for i in range(9)]).astype("=f4")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"cube.bin"
            path.write_bytes(header.encode()+record+fields.tobytes())
            vol = Volume(path)
            state, dx = vol.sample(np.array([0.25, 1.5, 3.]))
            self.assertEqual(dx, 1.)
            np.testing.assert_allclose(state, 12.25+np.array([0, 4, 1, 2, 3, 5, 6, 7]))
            with self.assertRaises(ValueError):
                vol.locate(np.array([4., 1., 1.]))

    def test_coherence(self):
        field = np.ones((4, 32, 2))
        self.assertIsNone(coherence(field, 0.25))
        field[:, ::2] = -1
        self.assertEqual(coherence(field, 0.25), 0.25)


if __name__ == "__main__":
    unittest.main()
