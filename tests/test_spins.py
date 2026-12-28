import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np

from matfigs.spins import scenes, figure


class Spins(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.runs = {"zig zag": self.path}
        (self.path / "CONTCAR").write_text(
            "wire\n2\n1 0 0\n.1 4 0\n0 0 3\nMn\n2\nSelective dynamics\nCartesian\n"
            "0 0 0 T T T\n1.5 0 0 T T T\n")

    def write(self, values, head=""):
        with gzip.open(self.path / "OUTCAR.gz", "wt") as f:
            f.write(head + "ions per type = 2\n")
            for a, (u, v) in zip("xyz", values):
                f.write(f"magnetization ({a})\n# of ion tot\n---\n2 {v}\n1 {u}\n---\n")
            f.write("General timing\n")

    def test_periodic(self):
        self.write([(1e-6, -2)])
        scene, = scenes(self.runs)
        self.assertEqual(scene.ratio, "2/2")
        self.assertEqual(scene.spins[0], 1e-6)
        for paper in (False, True):
            fig = figure([scene], paper, False)
            self.assertEqual(len(fig.axes[0].patches), len(scene.points))

    def test_soc(self):
        self.write([(0, 0), (0, 0), (1, -1)], "LSORBIT = T\nSAXIS = 1 0 0\n")
        scene, = scenes(self.runs)
        np.testing.assert_allclose(scene.spins[0], [1, 0, 0], atol=1e-9)
        self.assertEqual(scene.ratio, "2/2")

    def test_incomplete(self):
        self.write([(1, -1)], "LNONCOLLINEAR = T\n")
        with self.assertRaisesRegex(ValueError, "magnetization"):
            scenes(self.runs)

    def test_zeros_selection_and_radius(self):
        self.write([(0, -3)])
        scene, = scenes(self.runs)
        self.assertEqual(scene.ratio, "N/A")
        self.assertEqual(scenes(self.runs, sites="2")[0].ratio, "0/2")
        self.assertEqual(scenes(self.runs, radius=.2)[0].ratio, "N/A")
        with self.assertRaisesRegex(ValueError, "未知元素"):
            scenes(self.runs, elements="K")

    def test_oblique_vectors(self):
        self.write([(1, 0), (0, 2), (0, 0)], "SAXIS = 1 2 3\n")
        scene, = scenes(self.runs)
        self.assertEqual(scene.ratio, "0/2")
        self.assertAlmostEqual(np.dot(*scene.spins.values()), 0)
        self.assertEqual(len(figure([scene], True, False).axes[0].patches), len(scene.points))

    def test_many_sites(self):
        n = 32
        (self.path / "CONTCAR").write_text(
            f"chain\n1\n{n} 0 0\n0 4 0\n0 0 3\nV\n{n}\nDirect\n" +
            "".join(f"{i/n} 0 0\n" for i in range(n)))
        (self.path / "OUTCAR").write_text(
            f"METAGGA = SCAN\nions per type = {n}\nmagnetization (x)\n# of ion tot\n" +
            "".join(f"{i+1} {(-1)**i}\n" for i in range(n)) + "General timing\n")
        data = scenes({"configuration with a long name "+str(i): self.path for i in range(5)})
        self.assertTrue(all(s.ratio=="2/2" and len(s.spins)==n for s in data))
        fig = figure(data, False, False)
        self.assertEqual(len(fig.axes), 5)
        self.assertIn("V (+)", {t.get_text() for t in fig.texts})

    def test_conflicts(self):
        self.write([(2, -2)], "TITEL = PAW Ni\n")
        with self.assertRaisesRegex(ValueError, "冲突"):
            scenes(self.runs)

    def test_skew(self):
        (self.path / "CONTCAR").write_text(
            "skew\n1\n3 0 0\n15 1 0\n0 0 4\nMn\n2\nDirect\n0 0 0\n.5 0 .5\n")
        self.write([(1, -1)])
        scene, = scenes(self.runs)
        self.assertEqual(scene.ratio, "0/2")
        self.assertIn((0,5,-1,0), scene.points)
