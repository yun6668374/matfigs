import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from matfigs.mag import compare, discover


class MagneticEnergy(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "磁 test"
        self.root.mkdir()

    def make(self, name, count=2, energy="-8", settings="METAGGA=SCAN"):
        path = self.root / name
        path.mkdir(parents=True)
        (path / "INCAR").write_text(settings)
        (path / "POSCAR").write_text(f"cell\n1\n1 0 0\n0 1 0\n0 0 1\nMn O\n{count} {count}\n")
        (path / "OSZICAR").write_text(f"1 F= -11 E0= {energy} d E=0\n")
        return path

    def test_normalization(self):
        self.make("FM", 3, "-12")
        self.make("AFM", 1, "-4.025D+00")
        self.make("05_GAFM/relax")
        rows = compare(discover(self.root), "FM")
        self.assertEqual([r.name for r in rows], ["FM", "AFM", "G-AFM"])
        self.assertAlmostEqual(rows[1].delta, -25)
        self.assertEqual(rows[2].delta, 0)
        self.assertAlmostEqual(compare(discover(self.root))[0].delta, 25)
        with self.assertRaisesRegex(ValueError, "参考"):
            compare(discover(self.root), "unknown")

    def test_candidates(self):
        a = self.make("01_A_AFM")
        b = self.make("AAFM")
        with self.assertRaisesRegex(ValueError, "重复"):
            discover(self.root)
        self.assertEqual(discover(self.root, [f"A-AFM={a}"]), {"A-AFM": a.resolve()})
        with self.assertRaises(ValueError):
            discover(None, [f"one={a}", f"two={a}"])
        with self.assertRaisesRegex(ValueError, "METAGGA"):
            (b / "INCAR").write_text("METAGGA=R2SCAN")
            compare(discover(None, [f"one={a}", f"two={b}"]))

    def test_missing_and_truncated(self):
        self.make("FM")
        (self.root / "G-AFM").mkdir()
        with self.assertRaisesRegex(ValueError, "G-AFM"):
            compare(discover(self.root))
        p = self.make("x")
        with self.assertRaisesRegex(ValueError, "候选"):
            discover(self.root)
        (p / "OSZICAR").write_text("1 F= -9 E0= -8\nDAV: 1 -8\n")
        with self.assertRaisesRegex(ValueError, "截断"):
            compare({"x": p})
        (p / "OUTCAR").write_text("Iteration 1( 3)\nenergy(sigma->0) = -22")
        with self.assertRaisesRegex(ValueError, "截断"):
            compare({"x": p})

    def test_recursive(self):
        p = self.make("group/FM/static")
        self.make("outputs/FM")
        self.make(".hidden/FM")
        self.assertEqual(discover(self.root, recursive=True), {"FM": p.resolve()})
        self.make("group/FM/relax")
        with self.assertRaisesRegex(ValueError, "重复"):
            discover(self.root, recursive=True)

    def test_u_and_composition(self):
        method = "LDAU=T;LDAUL=2 -1;LDAUU=5 0;LDAUJ=2*0;ENCUT=450"
        a = self.make("alpha", settings=method)
        b = self.make("beta", settings=method.replace("2 -1", "-1 2").replace("5 0", "0 5"))
        pos = b / "POSCAR"
        pos.write_text(pos.read_text().replace("Mn O", "O Mn"))
        runs = {"alpha": a, "beta": b}
        self.assertEqual(compare(runs)[1].delta, 0)
        (b / "INCAR").write_text(method)
        with self.assertRaisesRegex(ValueError, "LDAUU"):
            compare(runs)
        pos.write_text(pos.read_text().replace("2 2", "2 3"))
        with self.assertRaisesRegex(ValueError, "组成"):
            compare(runs)

    def test_xml_and_outcar(self):
        a = self.root / "spiral"
        a.mkdir()
        xml = """<modeling><atominfo><array name="atomtypes"><set>
        <rc><c>4</c><c>Cr</c><c>0</c><c>0</c><c>PAW_PBE Cr v1</c></rc>
        </set></array></atominfo><incar><i name="LSORBIT">T</i></incar>
        <calculation><scstep><energy><i name="e_fr_energy">-7</i>
        <i name="e_0_energy">-6.9</i></energy></scstep>
        <energy><i name="e_fr_energy">-8</i><i name="e_0_energy">0.1</i></energy>
        </calculation></modeling>"""
        with gzip.open(a / "vasprun.xml.gz", "wt") as f:
            f.write(xml)
        b = self.root / "canted"
        b.mkdir()
        raw = """TITEL = PAW_PBE Cr v1
ions per type = 2
LSORBIT = T
energy(sigma->0) = -8
energy(sigma->0) = -4
General timing and accounting"""
        out = b / "OUTCAR"
        out.write_text(raw)
        runs = {"spiral": a, "canted": b}
        self.assertAlmostEqual(compare(runs)[0].delta, 25)
        for old, new, error in [("v1", "v2", "TITEL"), ("= T", "= F", "LSORBIT"),
                                ("LSORBIT", "NSW=20; IBRION=2; LSORBIT", "收敛")]:
            out.write_text(raw.replace(old, new))
            with self.assertRaisesRegex(ValueError, error):
                compare(runs)

    def test_limits(self):
        p = self.make("FM", settings="IBRION=2;NSW=1")
        with self.assertRaisesRegex(ValueError, "NSW"):
            compare({"FM": p})
        (p / "INCAR").write_text("NELM=1")
        (p / "OSZICAR").write_text("DAV: 1 -8\n1 F=-8 E0=-8\n")
        with self.assertRaisesRegex(ValueError, "NELM"):
            compare({"FM": p})

    def test_layout(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matfigs.mag_plot import figure
        from matfigs.mag import Run
        rows = [Run(f"long-label-{i}-trial", self.root, self.root, counts=[1], elements=["Ti"],
                    delta=(i-7)*1.e-5) for i in range(19)]
        for paper in (True, False):
            for group in (rows, [rows[7]]):
                fig = figure(group, paper, False)
                self.assertEqual(sum(len(ax.get_xticks()) for ax in fig.axes), len(group))
                canvas = FigureCanvasAgg(fig)
                canvas.draw()
                for ax in fig.axes:
                    assert ax.yaxis.label.get_window_extent(canvas.get_renderer()).x0 >= 0
                    self.assertLessEqual(ax.get_ylim()[0], min(r.delta for r in group))
                    self.assertGreater(ax.get_ylim()[1], max(r.delta for r in group))
                    self.assertTrue(any(t.get_text() != "0.00" for t in ax.texts) or len(group) == 1)
