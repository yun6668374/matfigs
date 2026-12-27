import tempfile
import unittest
from pathlib import Path

from matfigs.conv import read_conv, figure


class Convergence(unittest.TestCase):
    def read(self, raw, *options):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "计算 1.log"
            path.write_text(raw, encoding="utf8")
            return read_conv(path, *options)

    def test_md(self):
        raw = "1 T=300 E=99 F=-8 E0= -7.9 EK=1\n2 T=310 E=90 F=-9 E0=-8 d E=1"
        self.assertEqual(self.read(raw).energy, [-7.9, -8])
        self.assertEqual(self.read(raw, "ionic", "F").energy, [-8, -9])

    def test_restart(self):
        raw = ("RMM: 1 2D+1\nDAV: 2 -.3\n1 F=-1 E0=-2\n"
               "CG : 1 -4\n2 F=-3 E0=-4\n1 F=-8 E0=-9\nDAV: 1 -10\nDAV: 2 -1E-")
        data = self.read(raw, "ionic")
        self.assertEqual(data.energy, [-9])
        self.assertTrue(data.notes)
        self.assertEqual(self.read(raw, "electronic").energy, [-10])
        self.assertEqual(self.read(raw, "electronic", None, 1).energy, [20, -.3])
        self.assertEqual(self.read(raw, "ionic", None, 1).energy, [-2, -4])

        self.assertEqual(self.read(raw).energy, [-10])
        self.assertTrue(self.read(raw).incomplete)
        self.assertFalse(self.read(raw).summary)

    def test_gaps_and_missing(self):
        raw = "1 F=-3 E0=-2\n2 F=-4 E0=***\n3 F=-5 E0=-6\n4 F=-7 E0=1E-"
        data = self.read(raw, "ionic", "E0")
        self.assertTrue(data.incomplete)
        self.assertEqual(data.steps, [1, 3])
        for paper in (True, False):
            ax = figure(data, paper, False).axes[0]
            x, y = ax.lines[0].get_data()
            self.assertTrue(x[1] != x[1])
            self.assertEqual([y[0], y[-1]], [4000, 0])
        self.assertEqual(self.read("1 F=-3").field, "F")
        with self.assertRaises(ValueError):
            self.read("1 F=-3", "ionic", "E0")
        with self.assertRaises(ValueError):
            self.read("1 T=20 E=5 EK=3")
        with self.assertRaises(ValueError):
            self.read("DAV: 1 -4", "electronic", "F")

    def test_scale(self):
        for n in (1, 3, 1001):
            raw = "".join(f"{i} F=1.23\n" for i in range(1, n+1))
            data = self.read(raw)
            self.assertEqual(data.steps, list(range(1, n+1)))
            for paper in (True, False):
                fig = figure(data, paper, False)
                self.assertEqual(fig.axes[0].lines[0].get_ydata().tolist(), [0]*n)
                self.assertTrue(any("1.23 eV" in t.get_text() for t in fig.texts))

    def test_electronic_reset(self):
        data = self.read("DMP: 1 -50\nDMP: 2 -60\nRMM: 1 8\nRMM: 2 6\n1 F=5 E0=4")
        self.assertEqual(data.count, 2)
        self.assertEqual(data.relative.tolist(), [2, 0])
        self.assertEqual(data.summary, {"F": 5, "E0": 4})

    def test_truncated_tail(self):
        raw = "DAV: 1 5\n1 F=-5 E0=-4\n2 F=-7 E0=***\nDAV: 1 ****"
        data = self.read(raw)
        self.assertEqual(data.energy, [-5, -7])
        self.assertTrue(data.incomplete)
        self.assertEqual(self.read(raw, "ionic", "E0").energy, [-4])
        with self.assertRaises(ValueError):
            self.read(raw, "electronic")
        with self.assertRaises(ValueError):
            self.read(raw, "ionic", None, 3)
