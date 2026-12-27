import unittest
from contextlib import redirect_stderr
from io import StringIO
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from matfigs.combo import read_combo, figure, render_combo
from matfigs.conv import read_conv, render_conv


class ComboTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.b = b = Path(tmp.name)
        self.d = d = b / "独立 DOS"
        d.mkdir()
        cell = "NaCl\n2\n1 0 0\n0 1 0\n0 0 1\n"
        (b/"POSCAR").write_text(cell+"Na Cl\n1 1\nDirect\n0 0 0\n.5 .5 .5\n")
        (d/"POSCAR").write_text(cell+"Cl Na\n1 1\nSelective dynamics\nCartesian\n.5 .5 .5 T T T\n1 0 0 F F F\n")
        (b/"KPOINTS").write_text("test\n2\nLine-mode\nReciprocal\n0 0 0 ! A\n.5 0 0 ! Z\n")
        (b/"EIGENVAL").write_text("2 2 1 1\n1\n1\nCAR\nDemo\n2 2 2\n"
                                  "\n0 0 0 1\n1 4 2\n2 8 0\n\n.5 0 0 1\n1 3 2\n2 7 0\n")
        (d/"DOSCAR").write_text("2 2 0 0\n1\n1\nCAR\nDemo\n1 -8 5 -4 1\n"
                                 "-8 1 0\n-5 2 1\n-4 0 2\n-3 0 2\n1 4 3\n")

    def test_grid(self):
        with self.assertRaisesRegex(ValueError, "VBM"):
            read_combo(self.b, self.d)
        c = read_combo(self.b, self.d, dos_vbm=-5)
        self.assertGreater(c.limits[0], -4)
        self.assertLess(c.limits[1], 7)
        for paper in (False, True):
            a, d = figure(c, paper, False).axes
            self.assertTrue(a.get_shared_y_axes().joined(a, d))
            np.testing.assert_allclose(d.lines[0].get_ydata(), [-3, 0, 1, 2, 6])
            np.testing.assert_allclose(c.band.relative[0], [[0, 4], [-1, 3]])

    def test_font_warnings(self):
        path = self.b / "OSZICAR"
        path.write_text("DAV: 1 4\nDAV: 2 -1\n")
        for module, render, data in (
            ("conv", render_conv, read_conv(path)),
            ("combo", render_combo, read_combo(self.b, self.d, dos_vbm=-5)),
        ):
            with patch(f"matfigs.{module}.available_fonts", return_value=(None, None)), \
                    redirect_stderr(StringIO()) as err:
                render(data, self.b / (module + ".png"), "ppt")
            self.assertIn("英文标注", err.getvalue())

    def test_reference(self):
        with self.assertRaisesRegex(ValueError, "fermi"):
            read_combo(self.b, self.d, reference="fermi")
        c = read_combo(self.b, self.d, reference="fermi", dos_vbm=-5)
        self.assertEqual(c.band.relative[0, 0, 0], -1)
        self.assertEqual(c.y[2], 0)

    def test_sites(self):
        p = self.d/"POSCAR"
        p.write_text(p.read_text().replace(".5 .5 .5", ".5 .5 .4"))
        with self.assertRaisesRegex(ValueError, "Cl"):
            read_combo(self.b, self.d, dos_vbm=-5)

    def test_metal(self):
        p = self.b/"EIGENVAL"
        p.write_text(p.read_text().replace("4 2", "4 1.5"))
        (self.b/"OUTCAR").write_text("E-fermi : 999")
        with self.assertRaisesRegex(ValueError, "路径无可靠"):
            read_combo(self.b, self.d)
        c = read_combo(self.b, self.d, reference="fermi", dos_shift=9)
        self.assertEqual(c.band.relative[0, 0, 0], -1)
        self.assertIsNone(c.band_edges)
        self.assertIsNone(c.dos_edges)
        self.assertEqual(c.y[2], 0)

    def test_xml_last_dos_step(self):
        p = self.d/"vasprun.xml"
        step = ('<calculation><eigenvalues><array><set><set><set>'
                '<r>9 2</r><r>11 0</r></set></set></set></array></eigenvalues>'
                '<dos><total><array><set><r>6 2 0</r><r>9 1 2</r><r>11 1 3</r>'
                '</set></array></total></dos></calculation>')
        xml = '<modeling>'+step.replace('9 2','8 2')+step+'<calculation/></modeling>'
        p.write_text(xml)
        c = read_combo(self.b, self.d)
        self.assertEqual(c.dos_edges, (0, 2))
        self.assertEqual(c.band_edges, (0, 3))
        np.testing.assert_equal(c.y, [-3, 0, 2])
        with self.assertRaisesRegex(ValueError, "缺 DOS 同步 EF"):
            read_combo(self.b, self.d, reference="fermi")
        p.write_text(xml.replace('9 2</r>', '9 1.5</r>'))
        with self.assertRaisesRegex(ValueError, "部分占据"):
            read_combo(self.b, self.d)

    def test_conflicts(self):
        for kw in (dict(dos_shift=1, dos_vbm=-5), dict(dos_shift=float('nan')),
                   dict(dos_vbm=-5, window=(7, 8)), dict(structure=self.d/"missing")):
            with self.assertRaises(ValueError):
                read_combo(self.b, self.d, **kw)
        (self.b/"INCAR").write_text("GGA = PE")
        (self.d/"INCAR").write_text("GGA = PS")
        with self.assertRaisesRegex(ValueError, "GGA"):
            read_combo(self.b, self.d, dos_vbm=-5)
        (self.d/"INCAR").write_text("GGA = PE; LHFCALC = .TRUE.")
        with self.assertRaisesRegex(ValueError, "LHFCALC"):
            read_combo(self.b, self.d, dos_vbm=-5)

    def quad_xml(self):
        structure = ('<structure><crystal><varray name="basis"><v>2 0 0</v><v>0 2 0</v>'
                     '<v>0 0 2</v></varray></crystal><varray name="positions">'
                     '<v>0 0 0</v><v>.5 .5 .5</v></varray></structure>')
        header = ('<modeling><atominfo><array name="atoms"><field>element</field><set>'
                  '<rc><c>Na</c></rc><rc><c>Cl</c></rc></set></array></atominfo>'
                  '<parameters><i name="NELECT">2</i></parameters>')
        part = '<set><r>1 -8</r><r>0 -5</r><r>2 1</r></set>'
        dos = ('<dos><total><array><set><r>-8 4 0</r><r>-5 0 2</r><r>1 5 3</r></set>'
               '</array></total><partial><array><field>p</field><field>energy</field>'
               f'<set>{part}{part}</set></array></partial></dos>')
        optical = '<dielectricfunction>' + ''.join(
            f'<{key}><array><field>energy</field><field>zz</field><set>'
            f'<r>0 {value}</r><r>3 {value}</r></set></array></{key}>'
            for key, value in [('real', 3), ('imag', 4)]) + '</dielectricfunction>'
        xml = header + '<calculation>' + structure + optical + dos + '</calculation></modeling>'
        (self.d/"vasprun.xml").write_text(xml)
        return header, structure, xml

    def test_quad(self):
        from matfigs.quad import absorption, quad_figure
        self.quad_xml()
        c = read_combo(self.b, self.d, quad=True, dos_vbm=-5)
        spec = absorption(c, self.b, self.d)
        self.assertEqual(list(c.dos.orbitals), ["Na", "Cl"])
        for paper in (False, True):
            fig = quad_figure(c, spec, paper, False)
            a, b, t, p, q = fig.axes
            np.testing.assert_equal(a.lines[0].get_xdata(), [0, 3])
            np.testing.assert_allclose(a.lines[0].get_ydata(), [0, 304063.84], rtol=1e-6)
            self.assertTrue(b.get_shared_y_axes().joined(b, q))
            self.assertEqual(t.get_xlim(), p.get_ylim())
            np.testing.assert_equal(p.lines[1].get_ydata(), [-3, 0, 6])
            np.testing.assert_equal(q.lines[2].get_xdata(), [1, 0, 2])
            fig.canvas.draw()

    def test_quad_conflicts(self):
        from matfigs.quad import absorption
        _, structure, xml = self.quad_xml()
        c = read_combo(self.b, self.d, quad=True, dos_vbm=-5)
        path = self.d/"vasprun.xml"
        path.write_text(xml.replace('<dos>', '</calculation><calculation>'+structure+'<dos>'))
        with self.assertRaisesRegex(ValueError, "步骤"):
            absorption(c, self.b, self.d)
        path.write_text(xml.replace('2 0 0', '3 0 0'))
        with self.assertRaisesRegex(ValueError, "晶格"):
            absorption(c, self.b, self.d)
        path.write_text(xml.replace("partial", "missing"))
        with self.assertRaisesRegex(ValueError, "轨道"):
            read_combo(self.b, self.d, quad=True, dos_vbm=-5)

    def test_xml_path(self):
        header, structure, _ = self.quad_xml()
        folder = self.b/"path"
        folder.mkdir()
        for name in ("POSCAR", "KPOINTS"):
            (folder/name).write_bytes((self.b/name).read_bytes())
        spin = '<set><set><r>1 4</r><r>0 8</r></set><set><r>1 3</r><r>0 7</r></set></set>'
        xml = (header+'<kpoints><varray name="kpointlist"><v>0 0 0</v><v>.5 0 0</v></varray>'
               '</kpoints><calculation>'+structure+'<eigenvalues><array><field>occ</field>'
               f'<field>eigene</field><set>{spin}{spin}</set></array></eigenvalues>'
               '</calculation></modeling>')
        path = folder/"vasprun.xml"
        path.write_text(xml)
        with self.assertRaisesRegex(ValueError, "通道"):
            read_combo(folder, self.d, quad=True, dos_vbm=-5)
        c = read_combo(folder, self.d, quad=True, dos_vbm=-5, compare_spins=True)
        self.assertEqual(c.band.gap, 3)
        self.assertEqual(c.dos.channels, 1)
        path.write_text(xml.replace('.5 0 0', '.6 0 0'))
        with self.assertRaisesRegex(ValueError, "KPOINTS"):
            read_combo(folder, self.d, quad=True, dos_vbm=-5)
