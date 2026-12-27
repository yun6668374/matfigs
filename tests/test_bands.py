"""Independent synthetic regression cases for the band reader and figures."""
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import warnings

import numpy as np

from matfigs.band import read_band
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
