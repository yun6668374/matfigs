import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np

from matfigs.mag_plot import figure
from matfigs.volume import volumes, read_volume

BASIS = "2 0 0\n1 3 0\n0 1 4\n"


class TestVolume(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def cell(self, name, scale="1", species="Na Cl", counts="1 1", basis=BASIS):
        p = self.root / name
        p.mkdir()
        (p / "CONTCAR").write_text(f"salt\n{scale}\n{basis}{species}\n{counts}\nDirect\n"
                                   + "0 0 0\n" * sum(map(int, counts.split())))
        return p

    def test_mixed(self):
        a = self.cell("小 胞")
        b = self.cell("larger", "2 1 1", "Cl Na", "2 2")
        c = self.cell("split", "-96", "Na Cl Na", "1 4 3")
        runs = {"one": a, "two": b, "four": c}
        rows = volumes(runs)
        self.assertEqual([r.units for r in rows], [1, 2, 4])
        np.testing.assert_allclose([r.value for r in rows], [24]*3)
        for paper in (True, False):
            ax = figure(rows, paper, False).axes[0]
            self.assertIn("Å³/f.u.", ax.get_ylabel())
            self.assertEqual([t.get_text() for t in ax.texts], ["24.00"]*3)
            self.assertTrue(all(l.get_linestyle() == "None" for l in ax.lines))
        with self.assertRaisesRegex(ValueError, "单元数不同"):
            volumes(runs, "cell")

    def test_outcar(self):
        p = self.root / "OUTCAR.gz"
        with gzip.open(p, "wt") as f:
            f.write("TITEL = PAW_PBE Ar\nions per type = 2\nMETAGGA = SCAN\n"
                    "volume of cell : 1\ndirect lattice vectors\n1 0 0\n0 1 0\n0 0 1\n"
                    "volume of cell : 24.00\ndirect lattice vectors\n2D0 0 0 .5 0 0\n"
                    "1 3 0\n0 1 4\nGeneral timing\n")
        r = volumes({"scan": self.root})[0]
        self.assertAlmostEqual(r.value, 24)
        self.assertEqual(r.params["METAGGA"], "SCAN")
        self.assertFalse(r.relaxed)

    def test_xml(self):
        crystal = '<crystal><varray name="basis"><v>2 0 0</v><v>1 3 0</v><v>0 1 4</v></varray></crystal>'
        p = self.root / "vasprun.xml"
        xml = ('<modeling><atominfo><array name="atomtypes"><set><rc><c>3</c><c>Si</c></rc>'
               '</set></array></atominfo><calculation><structure>' + crystal + '</structure></calculation>'
               '<structure name="finalpos">' + crystal + '</structure></modeling>')
        p.write_text(xml)
        self.assertAlmostEqual(volumes({"Si": self.root}, "fu")[0].value, 8)
        p.write_text(xml[:-15])
        with self.assertRaisesRegex(ValueError, "XML"):
            volumes({"Si": self.root})

    def test_conflicts(self):
        a = self.cell("a")
        b = self.cell("b", species="K Cl")
        with self.assertRaisesRegex(ValueError, "组成"):
            volumes({"a": a, "b": b})
        for line, msg in [("volume of cell : 25.0", "打印体积"),
                          ("direct lattice vectors\n2 0 0\n0 3 0\n0 1 4", "晶格冲突"),
                          ("direct lattice vectors\n1 0 0", "三维")]:
            (a / "OUTCAR").write_text(line + "\n")
            with self.assertRaisesRegex(ValueError, msg):
                volumes({"a": a})
        with self.assertRaisesRegex(ValueError, "无效"):
            read_volume("bad", self.cell("bad", basis=BASIS.replace("0 1 4", "0 1 0")))
        (self.root / "POSCAR").write_text("test\n1\n" + BASIS + "Ag\n1\n")
        with self.assertRaisesRegex(ValueError, "缺末步"):
            volumes({"no": self.root})

    def test_many(self):
        runs = {f"configuration-long-{i}": self.cell(str(i), f"-{30+i*.001}") for i in range(9)}
        rows = volumes(runs)
        for paper in (False, True):
            fig = figure(rows, paper, False)
            self.assertEqual(len(fig.axes), 3)
            self.assertEqual(len({t.get_text() for ax in fig.axes for t in ax.texts}), 9)
            self.assertTrue(all(ax.get_ylim()[0] < 30 < ax.get_ylim()[1] for ax in fig.axes))
