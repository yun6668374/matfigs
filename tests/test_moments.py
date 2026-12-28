import gzip
from pathlib import Path
import tempfile
import unittest

from matfigs.moments import read_moments, moment_figure


def table(axis, a, b):
    return (f" magnetization ({axis})\n # of ion   s    tot   f\n-----\n"
            f" 2  0 {b} 0\n 1  0 {a} 0\n-----\n")


class Moments(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.head = "TITEL = PAW Ni_pv\nTITEL = PAW S\nions per type = 1 1\n"

    def read(self, data, **options):
        with gzip.open(self.path / "OUTCAR.gz", "wt") as stream:
            stream.write(self.head + data + "General timing\n")
        return read_moments({"stripe": self.path}, **options)

    def test_vector(self):
        data = ("LSORBIT = T\nSAXIS = 1 0 0\n" + table("x", 9, 9) +
                "Iteration 2( 1)\n" + table("x", "-1D-5", 0) +
                table("y", 2, -2) + table("z", 3, 4))
        matrix = self.read(data)
        self.assertEqual(matrix.labels, ["Ni 1", "S 2"])
        self.assertEqual(matrix.values, [[-1e-5, 0], [2, -2], [3, 4]])
        for paper in (False, True):
            fig = moment_figure(matrix, paper, False)
            self.assertIn("−2.000", [t.get_text() for t in fig.texts])
            self.assertEqual(len(fig.patches), 11)
        self.assertEqual(self.read(data, sites="2,1", component="z").values, [[4, 3]])

    def test_missing(self):
        for data in (table("x", 1, 1)+"Iteration 2( 1)\n", "LSORBIT=T\n"+table("x", 1, 1),
                     table("x", 0, 0).replace(" 2 ", " 1 "), table("x", 1, "***")):
            with self.assertRaises(ValueError):
                self.read(data)
        with self.assertRaises(ValueError):
            self.read(table("x", 1, 2), component="y")
        self.assertEqual(self.read(table("x", 1, 2), elements="S").values, [[2]])

    def test_no_stale_or_missing_metadata(self):
        with self.assertRaisesRegex(ValueError, "magnetization"):
            self.read(table("x", 1, 2) + table("y", 3, 4) + table("z", 5, 6) +
                      "Iteration 3( 2)\n" + table("x", 7, 8))
        matrix = self.read("LDAU = T\nMAGMOM = 2*1\n"+table("x", 0, -1))
        self.assertTrue(any("1x,2x" in note for note in matrix.rows[0].notes))
        moment_figure(matrix, False, False)

    def test_mapping_and_method(self):
        cases = {}
        for name in ("first", "second"):
            path = self.path / name
            path.mkdir()
            cases[name] = path
            (path / "OUTCAR").write_text("METAGGA = SCAN\nLORBIT = 11\n" +
                                         table("x", 1, -1) + "General timing\n")
            header = "sample\n1\n1 0 0\n0 1 0\n0 0 1\nMn\n2\nDirect\n"
            (path / "POSCAR").write_text(header+"0 0 0\n.5 0 0\n")
        self.assertEqual(read_moments(cases).values, [[1, -1], [1, -1]])
        (path / "POSCAR").write_text(header+".5 0 0\n0 0 0\n")
        with self.assertRaisesRegex(ValueError, "POSCAR"):
            read_moments(cases)
        (path / "POSCAR").write_text(header+"0 0 0\n.5 0 0\n")
        with (path / "OUTCAR").open("a") as f:
            f.write("LORBIT = 10\n")
        with self.assertRaisesRegex(ValueError, "LORBIT"):
            read_moments(cases)

    def test_many_sites(self):
        self.head = "TITEL = PAW Ti\nions per type = 23\n"
        data = "magnetization (x)\n# of ion tot\n" + "".join(
            f"{i} 0\n" for i in range(1, 24))
        matrix = self.read(data)
        matrix.names = ["long-configuration-name"]
        for paper in (False, True):
            fig = moment_figure(matrix, paper, False)
            self.assertEqual(len(fig.patches), 23)
            self.assertIn("Ti 23", [t.get_text() for t in fig.texts])
            self.assertEqual(sum(t.get_text() == "0.000" for t in fig.texts), 23)
        with self.assertRaises(ValueError):
            self.read(data, sites="2-5,3")
