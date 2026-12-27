import tempfile
import unittest
from pathlib import Path

import numpy as np

from matfigs.optics import read_optics, figure


class OpticsTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "任意 文件"

    def test_columns(self):
        self.path.write_text("""IMAGINARY DIELECTRIC FUNCTION
 energy ZZ XX
 ----
 0 0 0
 .3 4 0
 2 4 0

 REAL DIELECTRIC FUNCTION
 energy XX ZZ
 ----
 0 1 3
 .3 1 3
 2 -4 3
 """)
        d = read_optics(self.path)
        self.assertEqual(list(d.alpha), ["xx", "zz"])
        np.testing.assert_allclose(d.alpha["zz"], np.array([0, .3, 2])*101354.6143)
        np.testing.assert_allclose(d.alpha["xx"], [0, 0, 405418.4572])
        for paper in (True, False):
            ax = figure(d, paper, False).axes[0]
            np.testing.assert_equal(ax.lines[1].get_xdata(), d.energy)
            self.assertIn("eV", ax.get_xlabel())
            np.testing.assert_allclose(ax.lines[1].get_ydata(), d.alpha["zz"]/1e5)

    def xml(self, energies, loss=4):
        def part(key, value):
            rows = "".join(f"<r>{e} {value} 9</r>" for e in energies)
            return (f"<{key}><array><field>energy</field><field>yy</field><field>xy</field>"
                    f"<set>{rows}</set></array></{key}>")
        return ('<dielectricfunction comment="density-density">' + part("real", 3)
                + part("imag", loss) + "</dielectricfunction>")

    def test_selection(self):
        import gzip
        doc = "<root>" + self.xml([0, 1]) + self.xml([1, 5, 8], 0) + "</root>"
        self.path.write_bytes(gzip.compress(doc.encode()))
        with self.assertRaisesRegex(ValueError, "--block"):
            read_optics(self.path)
        d = read_optics(self.path, 2)
        self.assertIn("density-density", d.source)
        np.testing.assert_array_equal(d.energy, [1, 5, 8])
        np.testing.assert_equal(d.alpha["yy"], np.zeros(3))
        self.assertEqual(d.epsilon["xy"][0], 9+9j)
        for choice in (["xy"], ["xx"], ["yy", "yy"]):
            with self.assertRaises(ValueError):
                read_optics(self.path, 1, choice)

    def test_errors(self):
        doc = self.xml([0, 1])
        for bad in (doc[:-3], doc.replace("1 4", "2 4"), doc.replace("1 4", "1 nan"),
                    doc.replace("<field>energy", '<field unit="Ry">energy'),
                    doc.replace("imag", "missing"), self.xml([1, 1]), "<root/>"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.path.write_text(bad)
                read_optics(self.path)
        with self.assertRaises(ValueError):
            read_optics(self.path.parent)

    def test_dense_and_signed(self):
        self.path.write_text(self.xml(range(10001), "-1D-12"))
        d = read_optics(self.path)
        self.assertLess(d.alpha["yy"][-1], 0)
        self.assertEqual(len(d.energy), 10001)
        self.assertIn(figure(d, False, False).axes[0].lines[0].get_marker(), (None, "None", ""))

    def test_english_fallback(self):
        from unittest.mock import patch
        from matfigs.optics import render_optics
        self.path.write_text(" " * 200000 + self.xml([0, 2], 0))
        d = read_optics(self.path)
        with patch("matfigs.optics.available_fonts", return_value=(None, None)):
            with patch("matfigs.optics.sys.stderr") as log:
                render_optics(d, self.path.with_suffix(".pdf"), "ppt")
                self.assertIn("英文", str(log.write.call_args_list))
