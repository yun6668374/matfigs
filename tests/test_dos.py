import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

from matfigs.dos import read_dos
from matfigs.dos_plot import figure, render_dos


class DosTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "单 通道"
        self.root.mkdir()
        self.file = self.root / "DOSCAR"
        self.file.write_text("1 1 0 0\nvolume\ntime\nCAR\nSi\n4 -1 4 1D0 1\n"
                             "-1 1 0\n0 2 1\n2 3 4\n4 0 6\n")

    def test_metal(self):
        d = read_dos(self.root)
        self.assertIsNone(d.gap)
        self.assertEqual(d.zero, 1)
        self.assertEqual(d.density.shape, (4, 1))
        self.assertEqual(d.counts.tolist(), [2.5])
        ax = figure(d, False, False).axes[0]
        self.assertEqual(len(ax.collections), 1)
        self.assertEqual(ax.get_ylim()[0], 0)
        with patch("matfigs.dos_plot.available_fonts", return_value=(None, None)):
            render_dos(d, self.root / "图.png", "ppt")

    def test_grid(self):
        header = "3\na\nb\nc\nX\n8 -3 5 0 1\n"
        body = "-3 0 3 0 0\n-1 0 0 2 1\n0 0 0 2 1\n1 1D-7 0 2 1\n8 5 0 3 1\n"
        self.file.write_text(header+body+"projection ignored")
        d = read_dos(self.file)
        self.assertEqual(d.edges, (-3, 1))
        self.assertEqual(read_dos(self.file, threshold=1e-6).gap, 11)
        ax = figure(d, True, False).axes[0]
        self.assertEqual(ax.lines[2].get_ydata()[0], -3)
        self.assertEqual(d.density[0, 1], 3)
        self.assertIn("VBM", ax.get_xlabel())
        self.assertRaises(ValueError, figure, d, False, False, [4, 2])
        for bad in [body[:-10], body.replace("8 5", "1 5"), body.replace("8 5", "8 nan")]:
            self.file.write_text(header+bad)
            self.assertRaises(ValueError, read_dos, self.file)

    def test_xml(self):
        xml = self.root / "vasprun.xml"
        spin = '<set comment="spin 1"><r>1 -2</r><r>0 0</r><r>1 3</r></set>'
        eig = '<eigenvalues><array><set><r>-.1 2</r><r>.05 0</r></set></array></eigenvalues>'
        dos = ('<dos><i name="efermi">0</i><total><array><field>total</field>'
               '<field>energy</field><set>'+spin+'</set></array></total></dos>')
        def sample(s):
            xml.write_text('<modeling><calculation>'+eig+dos+'</calculation>'
                           '<calculation>'+s+'</calculation></modeling>')
            return read_dos(self.root)
        d = sample(eig+dos)
        self.assertAlmostEqual(d.gap, .15)
        self.assertIn("eigenvalues", d.criterion)
        self.assertIsNone(d.counts)
        self.assertIsNone(sample(eig.replace(".1 2", ".1 .7")+dos).gap)
        crossing = ("<eigenvalues><array><set><set>"
                    "<set><r>-1 1</r><r>2 0</r></set>"
                    "<set><r>-2 1</r><r>-.2 1</r></set>"
                    "</set></set></array></eigenvalues>")
        self.assertIsNone(sample(crossing+dos).gap)
        self.assertEqual(sample(dos).gap, 5)
        self.assertEqual(sample(dos.replace('name="efermi"', 'name="other"')).reference, "")
        two = dos.replace(spin, spin.replace("spin 1", "spin 2").replace("1 -2", "4 -2")+spin)
        self.assertEqual(sample(two).density[0].tolist(), [1, 4])
        self.assertRaises(ValueError, sample, two.replace("4 -2", "4 -1"))
        xml.write_text("<modeling>")
        self.assertRaises(ValueError, read_dos, self.root)
        self.assertEqual(read_dos(self.file).zero, 1)

    def test_flat_dense(self):
        self.file.write_text("2\na\nb\nc\n" + "Long"*60 + "\n5000 -5000 10001 0 1\n"
                             + "".join(f"{i} 0 0\n" for i in range(-5000, 5001)))
        d = read_dos(self.file)
        self.assertIsNone(d.gap)
        self.assertEqual(figure(d, False, False).axes[0].get_ylim()[1], 1.1)
