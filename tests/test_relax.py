import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np

from matfigs.mag import discover
from matfigs.relax import read_trace, figure, traces


class TestRelax(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)

    def osz(self, data):
        (self.path / "POSCAR").write_text("salt\n1\n1 0 0\n0 1 0\n0 0 1\nCl Na Na\n4 2 2\n")
        with gzip.open(self.path / "OSZICAR.gz", "wt") as stream:
            stream.write(data)
        return read_trace("salt", self.path)

    def test_segments(self):
        t = self.osz("1 E0=-5\n2 E0=-6\n1 F=-1 E0=-2D0\n3 F=-3 E0=-1\n")
        self.assertEqual(t.steps, [1, 3])
        np.testing.assert_allclose(t.relative, [-250, 0])
        for paper in (True, False):
            ax, = figure([t], paper, False).axes
            self.assertTrue(np.isnan(ax.lines[0].get_ydata()[1]))

    def test_missing(self):
        with self.assertRaisesRegex(ValueError, "末步"):
            self.osz("1 E0=-1\n2 E0=***\n")
        with self.assertRaisesRegex(ValueError, "末步"):
            self.osz("1 E0=-1\nDAV: 1 -2\n")
        self.assertEqual(self.osz("2 F=-5\n3 F=-4\n").field, "F")

    def test_panels(self):
        rows = []
        for n in (1, 2, 7, 101, 1001):
            t = self.osz("".join(f"{i+1} E0={i*n*1e-10}\n" for i in range(n)))
            t.run.name = "compressed sample " * 3 + str(n)
            rows.append(t)
        for paper in (True, False):
            fig = figure(rows, paper, False)
            fig.canvas.draw()
            self.assertEqual(len(fig.axes), 5)
            for t, ax in zip(rows, fig.axes):
                np.testing.assert_allclose(ax.lines[0].get_ydata(), t.relative)
                self.assertLess(ax.get_ylim()[0], min(t.relative))
                self.assertGreater(ax.get_ylim()[1], max(t.relative))

    def test_discovery_and_fields(self):
        for label, field in (("alpha", "F"), ("beta", "E0"), ("gamma", "E0")):
            p = self.path / label
            p.mkdir()
            (p / "OSZICAR").write_text(f"1 {field}=-4\n2 {field}=-6\n")
            (p / "POSCAR").write_text("x\n1\n1 0 0\n0 1 0\n0 0 1\nLi F\n2 2\n")
        runs = discover(self.path, labels_from_path=True)
        self.assertEqual(list(runs), ["alpha", "beta", "gamma"])
        with self.assertRaisesRegex(ValueError, "不一致"):
            traces(runs)
        with self.assertRaisesRegex(ValueError, "缺 OUTCAR"):
            read_trace("alpha", runs["alpha"], source="OUTCAR")
        (runs["beta"] / "OUTCAR").write_text("Iteration 1( 1)\n")
        with self.assertRaisesRegex(ValueError, "截断"):
            read_trace("beta", runs["beta"])
        t = read_trace("beta", runs["beta"], source="OSZICAR")
        np.testing.assert_allclose(t.relative, [1000, 0])

    def test_composition(self):
        (self.path / "OSZICAR").write_text("1 F=0\n")
        with self.assertRaisesRegex(ValueError, "缺元素"):
            read_trace("x", self.path)
        self.osz("1 E0=1\n")
        (self.path / "CONTCAR").write_text("x\n1\n1 0 0\n0 1 0\n0 0 1\nLi F\n2 2\n")
        with self.assertRaisesRegex(ValueError, "组成冲突"):
            read_trace("x", self.path)

    def test_xml(self):
        xml = "<modeling><atominfo><array name='atomtypes'><set><rc><c>2</c><c>Si</c></rc></set></array></atominfo>"
        for f in (2, 1):
            xml += ("<calculation><scstep><energy><i name='e_fr_energy'>1</i>"
                    "<i name='e_0_energy'>1.1</i></energy></scstep>"
                    f"<energy><i name='e_fr_energy'>{f}</i></energy></calculation>")
        (self.path / "vasprun.xml").write_text(xml + "</modeling>")
        t = read_trace("Si", self.path)
        np.testing.assert_allclose(t.relative, [500, 0])
        self.assertAlmostEqual(t.energy[-1], 1.1)

    def test_outcar(self):
        data = "TITEL = PAW_PBE Ge\nions per type = 2\nMETAGGA = SCAN\nIBRION = 2; NSW = 2\n"
        for i in (1, 2):
            data += (f"Iteration {i}( 1)\nenergy(sigma->0) = 99\n"
                     f"FREE ENERGIE OF THE ION-ELECTRON SYSTEM\nfree energy TOTEN = {i*2}\n"
                     f"energy(sigma->0) = {i}\n")
        (self.path / "OUTCAR").write_text(data + "General timing\n")
        np.testing.assert_allclose(read_trace("Ge", self.path).relative, [-500, 0])
        np.testing.assert_allclose(read_trace("Ge", self.path, "F").relative, [-1000, 0])
        (self.path / "OUTCAR").write_text(data + "Iteration 3( 1)\n")
        with self.assertRaisesRegex(ValueError, "截断"):
            read_trace("Ge", self.path)
