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

    def test_energy_path(self):
        from matfigs.polar import energy_path
        from matfigs.polar_plot import figure
        for f, e in zip(self.read().files, [2, 3, 1, 4]):
            with f.open("a") as out:
                out.write(f"ions per type = 3 6\nfree energy TOTEN = -{e}D0 eV\n")
        path = self.read()
        y = energy_path(path, "free", None, None)
        np.testing.assert_allclose(y, np.array([2, 1, 3, 0])*1000/3)
        for paper in [False, True]:
            line = figure(path, paper, False, energy=y).axes[0].lines[-1]
            np.testing.assert_allclose(line.get_xdata(), path.y)
            np.testing.assert_allclose(line.get_ydata(), y)
        np.testing.assert_allclose(energy_path(path, "free", 1, 7), [1000, 0, 2000, -1000])
        with self.assertRaises(ValueError):
            energy_path(path, "sigma", None, None)
        with path.files[-1].open("a") as out:
            out.write("FREE ENERGIE OF THE ION-ELECTRON SYSTEM (eV)\n")
        with self.assertRaises(ValueError):
            energy_path(path, "free", None, None)

    def test_energy_compressed_flat(self):
        import gzip
        from matfigs.polar import energy_path
        from matfigs.polar_plot import figure
        points = []
        for x, file in zip(self.read().x, self.read().files):
            target = file.with_suffix(".gz")
            with gzip.open(target, "wt") as stream:
                stream.write(file.read_text() + "energy without entropy= -10.0\n")
            points.append((x, target))
        path = self.read(points=points)
        with self.assertRaisesRegex(ValueError, "formula-units"):
            energy_path(path, None, None, None)
        with self.assertRaisesRegex(ValueError, "缺少预期"):
            self.read(points=points, expect=[7, 9])
        y = energy_path(path, None, 2, None)
        np.testing.assert_array_equal(y, np.zeros(4))
        for paper in [True, False]:
            ax = figure(path, paper, False, energy=y).axes[0]
            self.assertLess(ax.get_ylim()[0], 0)
            self.assertGreater(ax.get_ylim()[1], 0)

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


class GapTests(unittest.TestCase):
    def test_sampling(self):
        from matfigs.polar import gap_path
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for x, occ, edge in [(3, 2, 3), (9, 1.8, 2), (45, 2, -1)]:
                folder = root / str(x)
                folder.mkdir()
                (folder / "EIGENVAL").write_text(
                    "1 1 1 1\na\nb\nc\nX\n2 2 2\n"
                    f"0 0 0 .5\n1 0 {occ}\n2 4 {2-occ}\n"
                    f".5 0 0 .5\n1 -2 2\n2 {edge} 0\n")
            p = gap_path(root, 3)
            np.testing.assert_allclose(p.y, [3, np.nan, 0])
            with self.assertRaises(ValueError):
                gap_path(root, 3, expect=[5])
            (root / "9/EIGENVAL").write_text("broken")
            with self.assertRaises(ValueError):
                gap_path(root, 3)

    def test_spinor_outcar_and_compressed_eigenval(self):
        import gzip
        from matfigs.polar import gap_path
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for x in (0, 10):
                folder = root / str(x)
                folder.mkdir()
                (folder / "OUTCAR").write_text(
                    "LSORBIT = T\nNKPTS = 1 NBANDS= 2\nNELECT = 1\nE-fermi : 0\n"
                    "band No. band energies occupation\n1 -1 1\n2 1 0\n")
            with gzip.open(root / "10/EIGENVAL.gz", "wt") as f:
                f.write("1 1 1 1\na\nb\nc\nX\n1 1 2\n0 0 0 1\n1 -1 1\n2 1.00001 0\n")
            np.testing.assert_allclose(gap_path(root).y, [2, 2.00001], rtol=1e-9)

    def test_crossing_and_normalized(self):
        from matfigs.polar import eigen_gap
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "EIGENVAL"
            file.write_text("1 1 1 1\na\nb\nc\nX\n2 2 2\n"
                            "0 0 0 .5\n1 -3 2\n2 -1 2\n"
                            ".5 0 0 .5\n1 1 0\n2 3 0\n")
            self.assertEqual(eigen_gap(file)[0], 0)
            file.write_text("1 1 1 1\na\nb\nc\nX\n2 1 2\n0 0 0 1\n1 0 1\n2 2 0\n")
            self.assertEqual(eigen_gap(file)[0], 2)
