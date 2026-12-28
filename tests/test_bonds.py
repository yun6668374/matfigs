import unittest
import tempfile
from pathlib import Path

import numpy as np

from matfigs.bonds import bonds, figure


class TestBonds(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_skew(self):
        # The two nearest images require translations ±(5,-1,0).
        (self.root / "CONTCAR").write_text(
            "chain\n1\n3 0 0\n15 1 0\n0 0 4\nSi\n1\nDirect\n0 0 0\n")
        result = bonds({"chain": self.root}, "Si", "Si", 2)
        np.testing.assert_allclose(result.values[0], [[1], [1], [180]])
        for paper in (True, False):
            axes = figure(result, paper, False).axes
            self.assertEqual(len(axes), 3)
            self.assertEqual(axes[2].texts[0].get_text(), "180.00")

    def test_cutoff(self):
        p = self.root / "POSCAR"
        p.write_text("salt\n2 3 4\n2 0 0\n0 2 0\n0 0 2\nNa Cl\n1 3\n"
                     "Selective dynamics\nCartesian\n0 0 0 F F F\n1.5 0 0 T T T\n"
                     "0 .5 0 T T T\n0 0 .5 T T T\n")
        runs = {"盐 晶胞": self.root}
        lengths, angles = bonds(runs, "1", "Cl", cutoff=2).values[0]
        np.testing.assert_allclose(lengths, [1, 1.5, 2])
        np.testing.assert_allclose(angles, [90]*3)
        self.assertEqual(bonds(runs, "Na", "2,3", 1).values, [[[1]]])
        with self.assertRaisesRegex(ValueError, "无指定近邻"):
            bonds(runs, "1", cutoff=.9)
        with self.assertRaisesRegex(ValueError, "未知元素"):
            bonds(runs, "K", nearest=1)

    def test_parallel(self):
        p = self.root / "CONTCAR"
        p.write_text("cube\n-8\n1 0 0\n0 1 0\n0 0 1\nAr\n1\nDirect\n0 0 0\n")
        runs = {"cube": self.root}
        with self.assertRaisesRegex(ValueError, "并列"):
            bonds(runs, "Ar", nearest=2)
        result = bonds(runs, "1", nearest=6)
        lengths, angles = result.values[0]
        np.testing.assert_allclose(lengths, [2]*6)
        self.assertEqual(sorted(angles), [90]*12 + [180]*3)
        for paper in (True, False):
            ax = figure(result, paper, False).axes[1]
            np.testing.assert_allclose(ax.collections[0].get_segments()[0][:, 1], [90, 180])
            self.assertEqual(ax.texts[0].get_text(), "108.00")

    def test_sources(self):
        import gzip
        runs = {"scan": self.root}
        with gzip.open(self.root / "OUTCAR.gz", "wt") as f:
            f.write("TITEL = PAW_PBE Ge\nions per type = 2\nMETAGGA = SCAN\n"
                    "direct lattice vectors\n4 0 0\n0 4 0\n0 0 4\n"
                    "POSITION TOTAL-FORCE\n----\n0 0 0\n3 0 0\n----\nGeneral timing\n")
        self.assertEqual(bonds(runs, "1", nearest=1).values, [[[1]]])
        p = self.root / "CONTCAR"
        p.write_text("test\n1\n4 0 0\n0 4 0\n0 0 4\nGe\n2\nDirect\n0 0 0\n.5 0 0\n")
        with self.assertRaisesRegex(ValueError, "坐标冲突"):
            bonds(runs, "1", nearest=1)
        p.write_text("test\n1\n4 0 0\n0 4 0\n0 0 4\nGe\n2\nDirect\n0 0 0\n")
        with self.assertRaises(ValueError):
            bonds(runs, "1", nearest=1)

    def test_xml(self):
        (self.root / "vasprun.xml").write_text(
            '<modeling><atominfo><array name="atomtypes"><set><rc><c>2</c><c>C</c></rc>'
            '</set></array></atominfo><structure name="finalpos"><crystal><varray name="basis">'
            '<v>4 0 0</v><v>0 4 0</v><v>0 0 4</v></varray></crystal>'
            '<varray name="positions"><v>0 0 0</v><v>1.25 0 0</v></varray></structure></modeling>')
        self.assertEqual(bonds({"graph": self.root}, "1", nearest=1).values, [[[1]]])

    def test_mixed_coordination(self):
        for i in range(2):
            p = self.root / str(i)
            p.mkdir()
            (p / "CONTCAR").write_text(
                "mix\n1\n5 0 0\n0 5 0\n0 0 5\nB N F\n1 1 1\nDirect\n"
                f"0 0 0\n.2 0 0\n0 {'.2' if i else '.4'} 0\n")
        runs = {f"very-long-configuration-{i}": self.root / str(i%2) for i in range(9)}
        result = bonds(runs, "B", "N,F", cutoff=1.1)
        self.assertEqual(result.values[:2], [[[1], []], [[1, 1], [90]]])
        for paper in (True, False):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            fig = figure(result, paper, False)
            canvas = FigureCanvasAgg(fig)
            canvas.draw()
            self.assertEqual(fig.axes[-1].texts[0].get_text(), "—")
            for ax in fig.axes:
                boxes = [t.get_window_extent() for t in ax.get_xticklabels()]
                self.assertTrue(all(a.x1 < b.x0 for a, b in zip(boxes, boxes[1:])))
                self.assertTrue(all(b.y0 > 0 for b in boxes))
