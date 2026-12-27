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

    def test_site_order(self):
        for labels in ("Cl Na Cl", "Na Cl Na", "C C C"):
            atoms = "".join(f"<rc><c>{s}</c></rc>" for s in labels.split())
            ions = "".join(
                f'<set comment="ion {i}"><set comment="spin 1">'
                f'<r>{i} -1 2</r><r>3 1 {i}</r></set></set>' for i in (3, 1, 2))
            xml = (f'<modeling><atominfo><array name="atoms"><field>element</field>'
                   f'<set>{atoms}</set></array></atominfo><calculation><dos>'
                   '<total><array><set><r>-1 20 0</r><r>1 30 4</r></set></array></total>'
                   '<partial><array><field>p</field><field>energy</field><field>s</field>'
                   f'<set>{ions}</set></array></partial></dos></calculation></modeling>')
            self.file.write_text(xml)
            d = read_dos(self.file, pdos=True)
            self.assertEqual(list(d.projected), list(dict.fromkeys(labels.split())))
            self.assertEqual(d.projected[labels.split()[0]].ravel().tolist(),
                             [12, 15] if labels.startswith("C ") else [8, 10])
            self.assertIsNone(d.fermi)
            for bad in (xml.replace("ion 3", "ion 2"), xml.replace("3 -1", "3 -2"),
                        xml.replace("ion 1", "ion 4"), xml.replace("3 -1", "nan -1")):
                self.file.write_text(bad)
                with self.assertRaises(ValueError):
                    read_dos(self.file, pdos=True)
                self.assertIsNone(read_dos(self.file).projected)

    def test_partial_only(self):
        prefix = ('<modeling><atominfo><array name="atomtypes"><field>atomspertype</field>'
                  '<field>element</field><set><rc><c>1</c><c>Si</c></rc></set></array></atominfo>')
        for spins in [(2, 1), (4, 1, 3, 2)]:
            parts = "".join(f'<set comment="spin {i}"><r>0 {i} 9</r><r>2 {i} 9</r></set>'
                            for i in spins)
            step = ('<calculation><dos><i name="efermi">1</i><partial><array>'
                    '<field>energy</field><field>s</field><field>tot</field>'
                    f'<set><set>{parts}</set></set></array></partial></dos></calculation>')
            self.file.write_text(prefix+step+"</modeling>")
            d = read_dos(self.file, pdos=True)
            self.assertEqual(d.projected["Si"][0].tolist(), [1, 2] if len(spins) == 2 else [1])
            self.assertIsNone(d.density)
            self.assertIsNone(d.gap)
            self.assertEqual(d.zero, 1)
            self.assertEqual(len(figure(d, True, False).axes[0].collections), 0)
            self.file.write_text(prefix+step+"<calculation><dos/></calculation></modeling>")
            with self.assertRaisesRegex(ValueError, "partial"):
                read_dos(self.file, pdos=True)

    def test_orbital_fields(self):
        def sample(fields):
            tags = "".join(f"<field>{k}</field>" for k in fields.split())
            self.file.write_text(
                '<modeling><atominfo><array name="atoms"><field>element</field>'
                '<set><rc><c>Ce</c></rc></set></array></atominfo><calculation><dos>'
                f'<partial><array>{tags}<set><set><set>'
                '<r>5 -2 3 2 9 99</r><r>7 1 2 1 8 99</r>'
                '</set></set></set></array></partial></dos></calculation></modeling>')
            return read_dos(self.file, orbitals=True)

        d = sample("4f energy p_z px x2-y2 tot")
        self.assertEqual(len(figure(read_dos(self.file, combined=True), True, False,
                                    combined=True).axes), 1)
        g = d.orbitals["Ce"]
        self.assertEqual(list(g), ["p", "d", "4f"])
        self.assertEqual(g["p"].ravel().tolist(), [5, 3])
        self.assertEqual(d.projected["Ce"].ravel().tolist(), [19, 18])
        self.assertEqual(d.reference, "")
        for paper in (False, True):
            ax = figure(d, paper, False).axes[0]
            self.assertEqual(ax.get_xlim() if paper else ax.get_ylim(), (0, (19 if paper else 9)*1.12))
        for bad in ("p px", "py p_y", "d dxz", "spin s", "3d dxy"):
            with self.assertRaises(ValueError):
                sample("4f energy "+bad+" s tot")

    def test_combined(self):
        total = read_dos(self.file, combined=True)
        self.assertIsNone(total.projected)
        self.assertEqual(len(figure(total, False, False, combined=True).axes), 1)
        (self.root / "POSCAR").write_text("test\n1\na\nb\nc\nNa Cl Na\n1 1 1\n")
        head = "3 3 1 0\na\nb\nc\nsalt\n1 -1 3 0 1\n"
        part = "1 -1 3 0 1\n-1 1 2 3\n0 0 0 0\n1 2 1 3\n"
        self.file.write_text(head+"-1 25 0\n0 0 1\n1 20 2\n"+part*3)
        d = read_dos(self.file, combined=True)
        self.assertEqual(d.gap, 2)
        self.assertEqual(d.projected["Na"][0, 0], 12)
        ppt = figure(d, False, False, combined=True)
        self.assertEqual(len(ppt.axes), 3)
        a, b, c = ppt.axes
        self.assertTrue(a.get_shared_x_axes().joined(a, c))
        self.assertEqual(a.get_ylim()[0], 0)
        self.assertEqual(a.get_legend_handles_labels()[0][0].get_ydata()[0], 25)
        self.assertEqual(b.get_legend_handles_labels()[1][0], "Na d")
        paper = figure(d, True, False, combined=True)
        a, b, c = paper.axes
        self.assertTrue(b.get_shared_y_axes().joined(b, c))
        self.assertEqual(a.get_xlim(), b.get_ylim())
        self.assertEqual(a.get_xlim(), (0, 2))
        self.assertEqual(a.get_legend_handles_labels()[0][0].get_ydata()[0], 12)
        self.assertEqual(b.lines[-1].get_ydata()[0], 2)
        self.assertEqual(d.density[0, 0], 25)

    def test_car_components(self):
        pos = self.root / "POSCAR"
        pos.write_text("test\n1\na\nb\nc\nNa Cl Na\n1 1 1\n")
        head = "3 3 1 0\na\nb\nc\nsalt\n1 -1 2 0 1\n"
        def sample(values, dual=False):
            total = "50 60 0 0" if dual else "50 0"
            rows = "-1 {}\n1 {}\n"
            self.file.write_text(head + rows.format(total, total)
                                 + ("1 -1 2 0 1\n" + rows.format(values, values))*3)

        sample("1 10 2 20 3 30", True)
        orbital = read_dos(self.root, orbitals=True)
        self.assertEqual(orbital.orbitals["Na"]["p"][0].tolist(), [4, 40])
        for paper in (False, True):
            axes = figure(orbital, paper, False).axes
            self.assertEqual(len(axes), 2)
            self.assertTrue((axes[0].get_shared_y_axes() if paper else
                             axes[0].get_shared_x_axes()).joined(*axes))
            line = next(line for line in axes[0].lines if line.get_label() in ("p", "Na p"))
            down = axes[0].lines[list(axes[0].lines).index(line)+1]
            self.assertEqual((down.get_xdata() if paper else down.get_ydata())[0], -40)
        d = read_dos(self.root, pdos=True)
        self.assertEqual(d.projected["Na"][0].tolist(), [12, 120])
        self.assertEqual(d.projected["Cl"][0].tolist(), [6, 60])
        for paper in (False, True):
            ax = figure(d, paper, False).axes[0]
            self.assertEqual([line.get_ydata()[0] for line in ax.lines
                              if line.get_color() == ("#7833AB" if paper else "#7570B3")], [12, -120])
            self.assertEqual(len(ax.collections), 2 if paper else 4)
        self.assertEqual(d.density[0].tolist(), [50, 60])
        sample("1 -5 4 2 2 9 8 7 3 8 -9 6")
        self.assertEqual(read_dos(self.file, orbitals=True).orbitals["Cl"]["d"][0].tolist(), [3])
        d = read_dos(self.file, pdos=True)
        self.assertEqual(d.projected["Na"].tolist(), [[12], [12]])
        sample("1 2 3 4 " * 4)
        self.assertEqual(read_dos(self.file, orbitals=True, components=1).orbitals["Cl"]["p"][0, 0], 9)
        self.assertEqual(read_dos(self.file, orbitals=True, components=4).orbitals["Cl"]["f"][0, 0], 1)
        with self.assertRaisesRegex(ValueError, "components"):
            read_dos(self.file, pdos=True)
        for mode, result in [(1, 40), (4, 4)]:
            d = read_dos(self.file, pdos=True, components=mode)
            self.assertEqual(d.projected["Cl"][0, 0], result)
        pos.write_text("test\n1\na\nb\nc\nNa Cl\n1 1\n")
        with self.assertRaisesRegex(ValueError, "原子"):
            read_dos(self.file, pdos=True)

    def test_many_elements(self):
        labels = "H He Li Be B C N O F Ne Na Mg"
        (self.root / "POSCAR").write_text("X\n1\na\nb\nc\n"+labels+"\n"+"1 "*12)
        block = "2 0 3 1 1\n0 1 0\n1 1 0\n2 1 0\n"
        self.file.write_text("12 12 1 0\na\nb\nc\nX\n"+block*13)
        d = read_dos(self.root, pdos=True)
        for style in ("ppt", "paper"):
            orbital = read_dos(self.root, orbitals=True)
            self.assertEqual(len(figure(orbital, style == "paper", False).axes), 12)
            render_dos(d, self.root / (style+".png"), style)
            fig = figure(d, style == "paper", False)
            self.assertEqual([t.get_text() for t in fig.legends[0].texts][-12:], labels.split())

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

    def test_format_by_content(self):
        path = self.root / "谱 data"
        path.write_text("\ufeff" + " " * 5000 + "<modeling><calculation><dos><total><array>"
                        "<field>energy</field><field>total</field><set><set comment='spin 1'>"
                        "<r>-1 2</r><r>3 4</r></set></set></array></total></dos>"
                        "</calculation></modeling>", encoding="utf8")
        d = read_dos(path)
        self.assertEqual(d.energy.tolist(), [-1, 3])
        self.assertEqual(d.density[:, 0].tolist(), [2, 4])
        self.file.write_text("1\na\nb\nc\nX\n3 -1 2 0 1\n-1 2 0\n3 4 12\n")
        car = read_dos(self.file)
        self.assertEqual(car.energy.tolist(), d.energy.tolist())
        self.assertEqual(car.density.tolist(), d.density.tolist())
        self.assertIsNone(d.fermi)
        self.assertEqual(car.fermi, 0)
        path.write_text("1\na\nb\nc\nX\n1 0 1 0 1\n0 2 0\n")
        with self.assertRaisesRegex(ValueError, "NEDOS.*1"):
            read_dos(path)
        path.write_text("")
        with self.assertRaisesRegex(ValueError, "空文件"):
            read_dos(path)

    def test_flat_dense(self):
        self.file.write_text("2\na\nb\nc\n" + "Long"*60 + "\n5000 -5000 10001 0 1\n"
                             + "".join(f"{i} 0 0\n" for i in range(-5000, 5001)))
        d = read_dos(self.file)
        self.assertIsNone(d.gap)
        self.assertEqual(figure(d, False, False).axes[0].get_ylim()[1], 1.1)
