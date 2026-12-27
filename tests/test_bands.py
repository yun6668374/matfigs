"""Independent synthetic regression cases for the band reader and figures."""
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import warnings

import numpy as np

from matfigs.band import read_band, _path
from matfigs.band_plot import _ppt, _paper, _full_ppt, render


def sample(folder, case):
    """Two independent 11-point segments, six bands, no external calculation files."""
    folder.mkdir(exist_ok=True)
    (folder / "POSCAR").write_text("test\n1\n3 0 0\n0 3 0\n0 0 3\n", encoding="utf8")
    points = [f"{t/20:g} 0 0 0" for t in range(11)]
    points += [f"0 {t/20:g} 0 0" for t in reversed(range(11))]
    (folder / "KPOINTS").write_text("synthetic G-X|Y-G\n22\nReciprocal\n" +
                                     "\n".join(points), encoding="utf8")
    spin = 1 if case == "single" else 2
    lines = [f"1 1 1 {spin}", "1", "1", "CAR", "Synthetic", "6 22 6"]
    for i, point in enumerate(points):
        t = min(i, 21-i) / 10
        gap = {"wide": 5.5, "narrow": .30, "split": 2.28}.get(case, 2.)
        val = -t*t
        cb = gap + ((1-t)**2 if case == "split" else t*t)
        deep = case == "deep"
        energies = [-43 if deep else -7, -3, val, cb, 8, 37 if deep else 10]
        lines.extend(["", point])
        for j, up in enumerate(energies, 1):
            down = up - (.35 if case == "split" and j == 4 else 0)
            occ = int(j <= 3)
            if case == "metal" and j == 3:
                up = down = .25 - t*t
                occ = .5 if i == 5 else int(up < 0)
            if spin == 1:
                lines.append(f"{j} {up} {2*occ}")
            else:
                lines.append(f"{j} {up} {down} {occ} {occ}")
    (folder / "EIGENVAL").write_text("\n".join(lines) + "\n", encoding="utf8")


def line_sample(folder, gap, count=101, nb=40):
    folder.mkdir(exist_ok=True)
    (folder / "POSCAR").write_text("test\n-64\n2 0 0\n0 2 0\n0 0 2\n", encoding="utf8")
    nodes = [(0, 0, "Γ"), (.5, 0, "X"), (.5, .5, "M"), (0, 0, "Γ")]
    lines = ["arbitrary title", f"{count} ! points", "Line-mode", "Reciprocal"]
    eig = ["1 1 1 1", "1", "1", "CAR", "Synthetic", f"{nb} {3*count} {nb}"]
    for a, b in zip(nodes, nodes[1:]):
        lines.extend([f"{x} {y} 0 ! {name}" for x, y, name in (a, b)])
        lines.append("")
        for x, y in np.linspace(a[:2], b[:2], count):
            eig.extend(["", f"{x} {y} 0 1"])
            for j in range(nb):
                filled = j < nb//2
                v = (j-nb//2+1)*.35 - x*x - y*y
                c = gap + (j-nb//2)*.32 + 2*x*x + y*y
                eig.append(f"{j+1} {v if filled else c:.9f} {2 if filled else 0}")
    (folder / "KPOINTS").write_text("\n".join(lines), encoding="utf8")
    (folder / "EIGENVAL").write_text("\n".join(eig), encoding="utf8")


class BandsTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_six_cases(self):
        for case, gap in [("wide", 5.5), ("split", 1.93), ("narrow", .3),
                          ("deep", 2.), ("metal", None), ("single", 2.)]:
            with self.subTest(case=case):
                sample(self.root, case)
                data = read_band(self.root, fermi=0 if case == "metal" else None)
                self.assertEqual(data.energy.shape, (1 if case == "single" else 2, 22, 6))
                if gap is None:
                    self.assertIsNone(data.gap)
                    self.assertIsNone(data.vbm)
                    self.assertIsNone(data.cbm)
                    for fig in (_ppt(data), _paper(data), _paper(data, full=True), _full_ppt(data)):
                        for ax in fig.axes:
                            self.assertIn("F", ax.get_ylabel())
                            self.assertTrue(any(t.get_text() == r"$E_{\mathrm{F}}$" for t in ax.texts))
                            self.assertFalse(any("E_g" in t.get_text() for t in ax.texts))
                    continue
                self.assertAlmostEqual(data.gap, gap)
                self.assertEqual(data.direct, case != "split")
                zoom = _ppt(data).axes[1]
                self.assertGreater(zoom.get_ylim()[1], gap)
                self.assertTrue(any(line.get_marker() == "*" and np.isclose(line.get_ydata()[0], gap)
                                    and not line.get_clip_on()
                                    for line in zoom.lines))
                if case == "deep":
                    self.assertEqual(data.energy_range, (-43, 37))
                if case == "single":
                    self.assertIsNone(data.spin_max)
                    for fig in (_full_ppt(data), _paper(data, full=True)):
                        ax = fig.axes[0]
                        self.assertIsNone(ax.get_legend())
                        self.assertEqual(sum(len(l.get_xdata()) == 11 for l in ax.lines), 12)

    def test_fermi_sources(self):
        sample(self.root, "metal")
        raw = read_band(self.root)
        self.assertIsNone(raw.reference)
        np.testing.assert_array_equal(raw.energy, raw.relative)
        (self.root / "vasprun.xml").write_text('<modeling><i name="efermi">0.015</i></modeling>')
        self.assertEqual(read_band(self.root).fermi, .015)
        (self.root / "OUTCAR").write_text("E-fermi : 0.1\n E-fermi : -0.05 XC(G=0): 1")
        data = read_band(self.root)
        self.assertEqual(data.fermi, -.05)
        np.testing.assert_allclose(data.relative, data.energy + .05)
        self.assertEqual(read_band(self.root, fermi=0).fermi, 0)

    def test_line_mode_volume_and_dense_edges(self):
        for gap in (.01, .15, 12.):
            line_sample(self.root, gap)
            data = read_band(self.root)
            self.assertEqual(data.labels, ["Γ", "X", "M", "Γ"])
            self.assertEqual(data.energy.shape, (1, 303, 40))
            np.testing.assert_allclose(data.reciprocal, np.eye(3)*np.pi/2)
            np.testing.assert_allclose(np.diff(data.ticks), np.array([1, 1, np.sqrt(2)])*np.pi/4)
            self.assertAlmostEqual(data.gap, gap)
            axes = _ppt(data, english=True).axes
            self.assertGreater(axes[0].get_ylim()[1], gap)
            self.assertLess(axes[0].get_xlim()[0], 0)
            if gap > 8:
                self.assertEqual(len(axes), 3)
                self.assertGreater(axes[1].get_ylim()[0], 10)
                self.assertLess(axes[2].get_ylim()[1], 1)
            else:
                self.assertIn(f"{gap:.2f}", axes[0].get_title(loc="right"))
                self.assertIn(f"{gap:.2f}", _paper(data).axes[0].get_title(loc="right"))
                if gap < .1:
                    from matplotlib.backends.backend_agg import FigureCanvasAgg
                    canvas = FigureCanvasAgg(axes[0].figure)
                    canvas.draw()
                    self.assertGreater(axes[1].yaxis.label.get_window_extent(canvas.get_renderer()).x0, 0)

    def test_line_labels_and_cartesian(self):
        sample(self.root, "single")
        p = self.root / "KPOINTS"
        p.write_text("ignore\n11\nline mode\nCartesian\n0 0 0 ! G\n"
                     "0.166666666667 0 0 ! X_1\n\n0 0.166666666667 0 ! K'\n"
                     "0 0 0 Gamma\n", encoding="utf8")
        d = read_band(self.root)
        self.assertEqual(d.labels, ["G", "X_1|K'", "Gamma"])
        self.assertEqual(d.x[10], d.x[11])
        p.write_text(p.read_text().replace("11\n", "12\n"), encoding="utf8")
        with self.assertRaisesRegex(ValueError, "24 .*22"):
            read_band(self.root)

    def test_explicit_mismatch_and_annotations(self):
        line_sample(self.root, 2, 11)
        p = self.root / "KPOINTS"
        k = _path(self.root)[1]
        rows = [f"{x} {y} 0 1" for x, y, _, _ in k]
        p.write_text("G-X|M-G\n33\nReciprocal\n" + "\n".join(rows))
        with self.assertRaisesRegex(ValueError, "解析为 2 段.*识别出 3 段"):
            read_band(self.root)
        rows = [rows[i] + (" ! " + label if label else "")
                for i, label in [(0,"A"),(4,""),(10,"B"),(12,""),(15,""),(21,"C")]]
        p.write_text("explicit\n6\nReciprocal\n" + "\n".join(rows))
        result = _path(self.root)
        self.assertEqual(result[-1], ["A", "B", "C"])
        self.assertEqual(result[3], [slice(0, 3), slice(2, 6)])

    def test_english_fallback(self):
        sample(self.root, "wide")
        data = read_band(self.root)
        data.system = "中文标题"
        with patch("matfigs.band_plot.available_fonts", return_value=(None, "STIXGeneral")), \
                warnings.catch_warnings(), redirect_stderr(StringIO()) as stream:
            warnings.filterwarnings("error", message="Glyph .*")
            for full in (False, True):
                out = self.root / f"english-{full}.png"
                render(data, out, full=full)
                self.assertTrue(out.read_bytes().startswith(b"\x89PNG"))
            self.assertIn("英文标注", stream.getvalue())


if __name__ == "__main__":
    unittest.main()
