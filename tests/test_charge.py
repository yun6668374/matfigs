import gzip
import unittest
import tempfile
from pathlib import Path

import numpy as np

from matfigs.charge import read, sample, section


class Charge(unittest.TestCase):
    def test_element_means(self):
        from matfigs.bader import means, figure
        groups = means(["S", "Li", "Li", "S"], [-1.4, .8, .6, -.4])
        self.assertEqual(list(groups), ["S", "Li"])
        np.testing.assert_allclose(list(groups.values()), [-.9, .7])
        for style in ("ppt", "paper"):
            ax = figure(groups, "LiS", style).axes[0]
            np.testing.assert_allclose([p.get_height() for p in ax.patches], [-.9, .7])
            self.assertEqual([t.get_text() for t in ax.texts], ["−0.900", "+0.700"])

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "数据 test.gz"
        self.raw = ("cell\n-24\n2 0 0\n1 3 0\n0 0 4\nNa Cl\n1 1\nSelective dynamics\n"
                    "Cartesian\n0 0 0 T T T\n1.5 1.5 2 F F F\n\n2 3 4\n" +
                    " ".join(f"{i}D0" for i in range(24)) + "\n")

    def load(self, raw):
        self.path.write_bytes(gzip.compress(raw.encode()))
        return read(self.path)

    def test_structure_groups(self):
        from argparse import Namespace
        from matfigs.bader import annotate, means
        self.load(self.raw.replace("Na Cl", "Fe Fe"))
        a, atoms, _, counts = read(self.path, groups=True, structure_only=True)
        root = self.path.parent
        args = Namespace(source=self.path, acf=root/"table", zval=None, no_bader=False)
        args.acf.write_text("# X Y Z CHARGE\n1 1.5 1.5 2 13.5\n2 0 0 0 8.25\nNUMBER OF ELECTRONS: 21.75\n")
        out = root/"OUTCAR"
        out.write_text("TITEL = PAW Fe\nTITEL = PAW Fe_pv\nZVAL = 8 14\n")
        _, q = annotate(args, a, atoms, counts, None)
        np.testing.assert_allclose(q, [-.25, .5])
        self.assertEqual(means(["Fe", "Fe"], q), {"Fe": .125})
        out.write_text("ZVAL = 8 14\n")
        with self.assertRaisesRegex(ValueError, "元素顺序"):
            annotate(args, a, atoms, counts, None)

    def test_grid(self):
        for extra in ("", "augmentation occupancies 1 1\n0\n" + "2 3 4\n1\n"*3):
            a, atoms, rho = self.load(self.raw + extra)
            np.testing.assert_allclose(atoms[1][1], [.5]*3)
            self.assertAlmostEqual(rho.mean()*24, 11.5)
            self.assertAlmostEqual(rho[1, 2, 3]*24, 23)
            for x in (-.25, .75, 2.75):
                self.assertAlmostEqual(sample(rho, np.array([x, 5/6, .875]))*24, 11.5)
            x, y, z, labels = section(a, atoms, rho, [0,0,1], [0,0,0],
                                      [1,0,0], [0,1,0], [2,1], .01)
            np.testing.assert_allclose([x,y], [4, np.sqrt(10)])
            self.assertEqual([p[2] for p in labels], ["Na"])
            self.assertLessEqual(z.max()*24, 5.001)

    def test_bader(self):
        from argparse import Namespace
        from matfigs.bader import annotate
        a, atoms, _ = self.load(self.raw)
        root = self.path.parent
        args = Namespace(source=self.path, acf=None, no_bader=False, zval=None)
        acf = root / "ACF.dat"
        out = root / "OUTCAR.gz"
        out.write_bytes(gzip.compress(b"VRHFIN =Na:\nVRHFIN =Cl:\nions per type = 1 1\nZVAL = 1 7\n"))
        raw = ("# X Y Z CHARGE MIN DIST ATOMIC VOL\n"
               "1 2.5 4.5 2 7.25 1 10\n2 -2 0 0 0.5 1 14\n"
               "VACUUM CHARGE: 0.25\nNUMBER OF ELECTRONS: 8\n")
        acf.write_text(raw)
        def charges():
            return annotate(args, a, atoms, [1,1], 8)[1]
        np.testing.assert_allclose(charges(), [.5,-.25])
        args.no_bader = True
        self.assertIsNone(charges())
        args.no_bader = False
        acf.write_text(raw.replace("4.5", "4.6"))
        self.assertIsNone(charges())
        args.acf = root / "other.gz"
        args.zval = ["Cl=7", "Na=1"]
        args.acf.write_bytes(gzip.compress(raw.encode()))
        np.testing.assert_allclose(charges(), [.5,-.25])
        for bad in [raw.replace("7.25","7.15"), raw.replace("4.5","4.6"),
                    raw.replace("-2 0 0","2.5 4.5 2"), raw.replace("CHARGE","SPIN"),
                    raw.replace("ELECTRONS: 8","ELECTRONS: 9")]:
            args.acf.write_bytes(gzip.compress(bad.encode()))
            with self.assertRaises(ValueError):
                charges()
        args.zval = ["Na=1"]
        with self.assertRaisesRegex(ValueError, "Cl"):
            charges()

    def test_charge_labels(self):
        from argparse import Namespace
        from unittest.mock import patch
        from matfigs.charge import draw
        atoms = [("Si", [0]*3), ("Si", [.5,.5,0])]
        labels = [(.2,.2,0), (.5,.5,1), (.8,.8,0)]
        for style in ("ppt", "paper"):
            for charges in (None, [.125, -.125]):
                path = self.path.parent / f"{style}{charges is None}.png"
                args = Namespace(output=path, hkl=[0,0,1])
                with patch("matplotlib.figure.Figure.savefig", autospec=True) as save:
                    draw(args, style, atoms, charges, 4, 5, 1.3, np.ones((4,5)),
                         labels, 0, 2)
                    fig = save.call_args.args[0]
                    texts = [t.get_text() for t in fig.axes[0].texts]
                    self.assertEqual(texts.count("Si"), 3)
                    self.assertEqual(texts.count("+0.125"), 2 if charges else 0)
                    self.assertEqual(texts.count("-0.125"), 1 if charges else 0)
                    self.assertEqual(any("Bader" in t.get_text() for t in fig.texts),
                                     charges is not None)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            self.load(self.raw[:-5])
        a, atoms, rho = self.load(self.raw.replace("Na Cl\n", ""))
        self.assertFalse(atoms)
        with self.assertRaises(ValueError):
            section(a, atoms, rho, [1,0,0], [0]*3, [1,0,0], [0,1,0], [1,1], .2)

    def test_oblique_periods(self):
        from matfigs.charge import directions
        a, atoms, rho = self.load(self.raw)
        for hkl in ([2,-3,5], [0,1,0], [-1,0,2], [0,0,-2]):
            u,v = directions(hkl)
            self.assertEqual(np.dot(u,hkl), 0)
            self.assertEqual(np.dot(v,hkl), 0)
            self.assertTrue(np.any(np.cross(u,v)))
        args = ([1,-1,0], [.25,.25,.75], [1,1,0], [0,0,1], [1,1], .01)
        w,h,z,_ = section(a, atoms, rho, *args)
        self.assertAlmostEqual(w, np.sqrt(18))
        self.assertAlmostEqual(h, 4.)
        expected = sample(rho, np.array([.25,.25,.75]) + (.5/128-.5))
        self.assertAlmostEqual(z[0,0], expected)
        shifted = section(a, atoms, rho, args[0], [1.25,1.25,-.25], *args[2:])
        np.testing.assert_allclose(shifted[2], z)
