import tempfile
import unittest
from pathlib import Path
import numpy as np

from matfigs.polar import analyze


class PolarTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for x, d in [(-13, -.4), (7, 0), (19, 1.6), (80, .9)]:
            self.point(x, d)

    def point(self, x, d, name=None, cell=2):
        folder = self.root / (name or f"试算 Run {x}")
        folder.mkdir(exist_ok=True)
        (folder / "POSCAR").write_text(f"distortion {x}%\n")
        (folder / "OUTCAR").write_text(
            f"direct lattice vectors\n3 0 0\n1 {cell} 0\n0 0 4\n"
            f"p[ion]=(0 1 0)\np[elc]=(0 -1 0)\n"
            f"p[ion]=(0 0 0)\np[elc]=({d/2} {d} 0D0)\n")

    def read(self, axis=(0, 1, 0), **kw):
        return analyze(self.root, axis, 7, **kw)

    def test_oblique(self):
        p = self.read()
        np.testing.assert_allclose(p.y, np.array([-.2, 0, -.2, -.55])*p.quantum)
        np.testing.assert_allclose(p.quantum, 1602.176634*np.sqrt(5)/24)
        self.assertEqual(p.shift[-1].tolist(), [0, -1, 0])
        np.testing.assert_allclose(self.read((0, -2, 0)).y, -p.y)
        np.testing.assert_allclose(self.read((0, 0, 1)).y, 0)

    def test_dense_flat(self):
        from matfigs.polar_plot import figure
        from dataclasses import replace
        p = self.read((0, 0, 1))
        self.assertGreater(p.transverse, 0)
        p = replace(p, x=np.linspace(-3, 3, 301), y=np.zeros(301), ref=150)
        for paper in (True, False):
            ax = figure(p, paper, False).axes[0]
            np.testing.assert_array_equal(ax.lines[-1].get_xdata(), p.x)
            self.assertLess(ax.get_ylim()[0], 0)
            self.assertIn("[0 0 1]", ax.get_ylabel())

    def test_file_mapping(self):
        import gzip
        paths = []
        for x, d in [(-2, .1), (0, 0)]:
            name = f"任意文件 {x}.gz"
            with gzip.open(self.root / name, "wt") as stream:
                stream.write("direct lattice vectors\n3 0 0\n0 3 0\n0 0 3\n"
                             f"p[ion]=({d} 0 0)\np[elc]=(0 0 0)\n")
            paths.append((x, name))
        p = analyze(self.root, (1, 0, 0), points=paths)
        self.assertAlmostEqual(p.y[0], 1602.176634*.1/27)

    def test_invalid(self):
        for pattern, call in [
            ("轴", lambda: self.read((0, 0, 0))),
            ("参考", lambda: analyze(self.root, (1, 0, 0), 0)),
            ("缺", lambda: self.read(expect=[7, 50])),
        ]:
            with self.assertRaisesRegex(ValueError, pattern):
                call()
        self.point(19, 1)
        with self.assertRaisesRegex(ValueError, "分支"):
            self.read()
        self.point(19, .2, cell=3)
        with self.assertRaisesRegex(ValueError, "晶格"):
            self.read()

    def test_duplicate(self):
        self.point(7, 0, "zero2")
        with self.assertRaisesRegex(ValueError, "重复"):
            self.read()

    def test_truncated(self):
        with (self.root / "试算 Run 7/OUTCAR").open("a") as f:
            f.write("p[ion]=(1 2 3)")
        with self.assertRaisesRegex(ValueError, "elc"):
            self.read()
