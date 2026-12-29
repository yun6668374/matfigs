import tempfile
import unittest
from pathlib import Path

from matfigs.energy import analyze


class EnergyTest(unittest.TestCase):
    def table(self, text, **options):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "table"
            path.write_text(text, encoding="utf-8-sig")
            return analyze(path, **options)

    def test_formation(self):
        result = self.table("formula,energy,unit,label\nLi2O,-14,eV/fu,A\nOLi,-4000,meV/atom,B",
                            mu=["Li=-3", "O=-5"], norm="atom")
        self.assertAlmostEqual(result[0].delta, -1)
        self.assertEqual(result[1].delta, 0)

    def test_named_reference(self):
        data = "name;formula;energy;fu\na;NaCl;-10;2\nb;ClNa;-4;1"
        rows = self.table(data, reference="b", unit="eV/cell", norm="fu", output_unit="meV")
        self.assertEqual([r.delta for r in rows], [-1000, 0])
        with self.assertRaisesRegex(ValueError, "组成"):
            self.table(data, reference="b", unit="eV/cell")

    def test_exact_zero(self):
        rows = self.table("formula,energy (eV/atom)\nNa0.5K0.5,-0.15", mu=["Na=-0.1", "K=-0.2"])
        self.assertEqual(rows[0].delta, 0)
        self.assertEqual(rows[0].kind, "formation")

    def test_partial_reference(self):
        rows = self.table("formula energy\nNa -2\nNaCl -4", mu=["Na=-1"], unit="eV/fu")
        self.assertEqual([(r.kind, r.delta) for r in rows], [("total", -2), ("total", -4)])
        self.assertEqual(self.table("label energy\nx 1", unit="eV/cell")[0].kind, "total")

    def test_methods_and_units(self):
        rows = self.table("标签\tE\t单位\t方法\nx\t1D0\tHa/atom\tSCAN\ny\t2\tRy/atom\tSCAN",
                          columns=["energy=E"])
        self.assertEqual(rows[0].delta, rows[1].delta)
        self.assertEqual(rows[0].method, "SCAN")
        with self.assertRaisesRegex(ValueError, "method"):
            self.table("label energy method\nx 1 SCAN\ny 2 HSE", unit="eV/atom")

    def test_errors(self):
        for data in ("a,Li,1,", "b,Fe,inf,eV/atom", "c,Li,1", "d,C0,1,eV/fu", "e,C,2,eV"):
            with self.subTest(data=data), self.assertRaises(ValueError):
                self.table("label,formula,energy,unit\n" + data)
        with self.assertRaisesRegex(ValueError, "fu"):
            self.table("formula energy\nO2 -1", unit="eV/cell", norm="atom")
        with self.assertRaisesRegex(ValueError, "组成"):
            self.table("formula energy\nO2 -1\nLi -2", unit="eV/atom", reference="Li")

    def test_artists(self):
        from matfigs.mag_plot import figure
        data = "label,energy\n" + "\n".join(f"long sample number {i},{i-4}" for i in range(10))
        rows = self.table(data, unit="meV/atom", output_unit="meV")
        for paper in (True, False):
            fig = figure(rows, paper, False)
            self.assertEqual(len(fig.axes), 3)
            self.assertEqual([p.get_height() for ax in fig.axes for p in ax.patches],
                             [r.delta for r in rows if r.delta])
            self.assertIn("Total energy (meV/atom)", fig.axes[0].get_ylabel())
            self.assertEqual(fig.axes[1].texts[0].get_text(), "0.000")
            self.assertAlmostEqual(fig.axes[0].patches[0].get_width(), .54)
            self.assertEqual(len(fig.axes[1].lines), 2)

    def test_flat_and_small(self):
        from matfigs.mag_plot import figure
        for values in ("0 0", "1e-8 1.00001e-8", "-100000 -100001"):
            a, b = values.split()
            rows = self.table(f"label energy\na {a}\nb {b}", unit="eV/cell")
            ax = figure(rows, False, False).axes[0]
            self.assertEqual(len({t.get_text() for t in ax.texts}), len({a, b}))
            self.assertLessEqual(ax.get_ylim()[0], 0)
            self.assertGreaterEqual(ax.get_ylim()[1], 0)

    def test_reaction(self):
        from matfigs.reaction import solve
        rows = self.table("formula,energy,unit\nNa,-2,eV/fu\nCl2,-4,eV/fu\nNaCl,-5,eV/fu", norm="fu")
        result = solve(rows)
        self.assertEqual(result.coeff, [1, .5])
        self.assertEqual(result.change, -1)
        self.assertEqual(result.per_atom, -.5)
        self.assertTrue(result.formation)
        with self.assertRaisesRegex(ValueError, "Cl"):
            solve(rows[::2])

    def test_precursors_and_ambiguity(self):
        from matfigs.reaction import solve
        rows = self.table("label formula energy\noxide MgO -5\ngas CO2 -7\nsalt MgCO3 -11",
                          unit="eV/fu")
        with self.assertRaisesRegex(ValueError, "product"):
            solve(rows)
        r = solve(rows, "salt", ["gas", "oxide"])
        self.assertEqual(r.parts, [-7, -5])
        self.assertFalse(r.formation)
        self.assertEqual(r.change, 1)
        refs = self.table("label formula energy\nA C -1\nB C -2\nX O2 -2\nY CO -4", unit="eV/fu")
        with self.assertRaisesRegex(ValueError, "不唯一"):
            solve(refs)
        self.assertEqual(solve(refs, "Y", ["B", "X"]).change, -1)

    def test_reaction_artists(self):
        from matfigs.reaction import solve
        from matfigs.reaction_plot import figure
        for a, b, p in [(-2, -3, -5), (1, -2, 0), (-1, -.001, -4), (2, 1, 4), (0, 0, 0)]:
            rows = self.table(f"formula energy\nNa {a}\nK {b}\nNaK {p}", unit="eV/fu")
            r = solve(rows)
            for paper in (False, True):
                ax = figure(r, paper, False, plot="balance").axes[0]
                self.assertEqual(len(ax.patches), 3)
                for bar, expected in zip(ax.patches, (a, b, p)):
                    self.assertAlmostEqual(bar.get_height(), expected)
                ax = figure(r, paper, False, plot="levels").axes[0]
                self.assertTrue(any(list(line.get_ydata()) == [r.change]*2 for line in ax.lines))
                self.assertTrue(any("eV/atom" in t.get_text() for t in ax.texts))

    def test_directory_and_warning(self):
        from types import SimpleNamespace
        from matfigs.reaction import read_reaction
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for key, elements, counts, energy in [("x", "N", "2", -8), ("y", "H", "2", -4),
                                                   ("z", "N H", "2 6", -22)]:
                folder = root / key / "scf"
                folder.mkdir(parents=True)
                (folder / "POSCAR").write_text(f"cell\n1\n1 0 0\n0 1 0\n0 0 1\n{elements}\n{counts}\n")
                (folder / "INCAR").write_text(f"SYSTEM = isolated {elements}2\nGGA = PE\n")
                (folder / "OSZICAR").write_text(f"1 F= -2 E0= {energy} d E=0\n")
            args = SimpleNamespace(source=root, species=[], product=None, reactant=[], unit=None,
                                   column=[], product_name="")
            result = read_reaction(args)
            self.assertEqual(result.coeff, [.5, 1.5])
            self.assertEqual(result.change, -1)
            args.species = ["N=N2(g)", "H=H2(g)", "NH3=NH3(g)"]
            self.assertEqual(read_reaction(args).change, -1)
            (folder / "INCAR").write_text("GGA = PS\n")
            with self.assertRaisesRegex(ValueError, "GGA"):
                read_reaction(args)
        from matfigs.mag import Run, _outcar
        run = Run("a", Path("."), Path("OUTCAR"))
        _outcar(run, ["ISMEAR = -5; SIGMA = 0.2", "| try ISMEAR = 1 or 2 |", "General timing"])
        self.assertEqual(run.params["ISMEAR"], "-5")

    def test_magnetic_alignment(self):
        from matfigs.mag_levels import align
        from matfigs.reaction import solve
        rows = self.table("formula energy\nNa -1\nCl2 -4\nNa2Cl2 -8", unit="eV/fu")
        result = solve(rows)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for key, z, value in [("stripe", 2, -8.25), ("spiral", 1, -4.25), ("twin", 1, -4.125)]:
                p = root / key
                p.mkdir()
                (p/"POSCAR").write_text(f"cell\n1\n1 0 0\n0 1 0\n0 0 1\nCl Na\n{z} {z}\n")
                (p/"OSZICAR").write_text(f"1 F= -8 E0= {value}\n")
                (p/"INCAR").write_text("METAGGA=SCAN\n")
            with self.assertRaisesRegex(ValueError, "mag-reference"):
                align(result, root, None, None)
            overlay = align(result, root, "stripe", None)
            self.assertEqual(overlay.reference, "stripe")
            self.assertEqual({v.name: v.energy for v in overlay.levels},
                             {"spiral": -2.25, "stripe": -2, "twin": -2})
            self.assertEqual(result.change, -2)
            with self.assertRaisesRegex(ValueError, "不存在"):
                align(result, root, "absent", None)
            result.product.counts = {"K": 1, "Cl": 1}
            with self.assertRaisesRegex(ValueError, "组成"):
                align(result, root, "stripe", None)
            (p/"INCAR").write_text("METAGGA=TPSS\n")
            with self.assertRaisesRegex(ValueError, "METAGGA"):
                align(result, root, "stripe", None)

    def test_overlay_metadata(self):
        from matfigs.mag import Run, _outcar
        from matfigs.mag_levels import reference_name, check_settings
        p = Run("product", Path("."), Path("OUTCAR"))
        _outcar(p, [" SYSTEM = structure C-AFM static", "GGA = PE", "General timing"])
        names = ["AFM", "C-AFM", "FM"]
        self.assertEqual(reference_name(names, None, p), "C-AFM")
        with self.assertRaisesRegex(ValueError, "冲突"):
            reference_name(names, "FM", p)
        p.params["SYSTEM"] = "FM"
        with self.assertRaisesRegex(ValueError, "mag-reference"):
            reference_name(names, None, p)
        q = Run("other", Path("."), Path("OUTCAR"), params={"GGA": "PS"})
        with self.assertRaisesRegex(ValueError, "GGA"):
            check_settings(p, [q])

    def test_overlay_artists(self):
        from matfigs.reaction import solve
        from matfigs.reaction_plot import figure
        from matfigs.mag_levels import Overlay, Level
        rows = self.table("formula energy\nNa -1\nCl2 -4\nNaCl -4", unit="eV/fu")
        r = solve(rows)
        for values in [(0., 0.), (0., -2., -2., 20., 20.0001, 100., 500., 501.)]:
            r.overlay = Overlay("alpha", tuple(
                Level(f"long structure label {i}" if i else "alpha", r.change+v/1000, v)
                for i, v in enumerate(values)))
            for paper in (False, True):
                fig = figure(r, paper, False, plot="levels")
                fig.canvas.draw()
                self.assertEqual(len(fig.axes), 1)
                ax = fig.axes[0]
                self.assertEqual(sorted(line.get_ydata()[0] for line in ax.lines
                                        if line.get_gid() == "product-level"),
                                 sorted(v.energy for v in r.overlay.levels))
                labels = [t for t in ax.texts if t.get_gid() == "level-label"]
                self.assertEqual(len(labels), len(values))
                boxes = [t.get_window_extent() for t in labels]
                for a, b in zip(boxes, boxes[1:]):
                    self.assertFalse(a.overlaps(b))

    def test_shared_element_references(self):
        from matfigs.reaction import solve, add_products
        from matfigs.reaction_plot import figure
        rows = self.table("formula energy\nNa -1\nO2 -4\nK -2\nNaKO -8\nK2O -8", unit="eV/fu")
        r = solve(rows, "NaKO")
        add_products(r, rows, ["K2O"])
        self.assertEqual([v.energy for v in r.overlay.levels], [-3, -2])
        ax, = figure(r, False, False, plot="levels").axes
        self.assertEqual(sorted(t.get_ydata()[0] for t in ax.lines if t.get_gid() == "product-level"),
                         [-3, -2])
        with self.assertRaisesRegex(ValueError, "重复"):
            add_products(r, rows, ["K2O"])
        missing = self.table("formula energy\nNa -1\nO2 -4\nNaO -5\nKO -4", unit="eV/fu")
        with self.assertRaisesRegex(ValueError, "K"):
            add_products(solve(missing, "NaO"), missing, ["KO"])

    def test_magnetic_scale(self):
        from matfigs.mag_levels import Overlay, Level
        from matfigs.reaction import solve
        from matfigs.reaction_plot import figure
        for sign in (-1, 1):
            r = solve(self.table(f"formula energy\nLi -1\nF2 -4\nLiF {-3+sign*5}", unit="eV/fu"))
            r.overlay = Overlay("x", tuple(Level(n, r.change+v/1000, v)
                                           for n, v in zip("xyz", [0, 40, 120])))
            for paper in (True, False):
                fig = figure(r, paper, False, plot="levels")
                fig.canvas.draw()
                ax, = fig.axes
                self.assertIn(0, ax.get_yticks())
                self.assertTrue(any(line.get_gid() == "break" for line in ax.lines))
                levels = [line.get_ydata()[0] for line in ax.lines if line.get_gid() == "product-level"]
                self.assertEqual(levels, sorted([v.energy for v in r.overlay.levels], reverse=True))
                labels = [t.get_position()[1] for t in ax.texts if t.get_gid() == "level-label"]
                for a, b in zip(levels, labels):
                    self.assertAlmostEqual(a, b)
                y = [ax.transData.transform((0, v))[1] for v in levels]
                zero = ax.transData.transform((0, 0))[1]
                for line in ax.lines:
                    if line.get_gid() == "break":
                        for point in line.get_xydata():
                            mark = line.get_transform().transform(point)[1]
                            self.assertTrue(zero < mark < min(y) or max(y) < mark < zero)
                self.assertGreater(y[0]-y[-1], .4*ax.bbox.height)
                self.assertAlmostEqual((y[0]-y[1])/(y[1]-y[2]), 2)
