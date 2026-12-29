"""Exercise a standalone launcher with synthetic values, from outside the project."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile


def check(root, launcher):
    source = root / "路径 test"
    source.mkdir()
    (source / "POSCAR").write_text("test\n1\n1 0 0\n0 1 0\n0 0 1\n", encoding="utf8")
    k = ["0 0 0 1", "0 0 0 0", ".25 0 0 0", ".5 0 0 0",
         "0 .5 0 0", "0 .25 0 0", "0 0 0 0"]
    (source / "KPOINTS").write_text("test G-X|Y-G\n7\nReciprocal\n" + "\n".join(k), encoding="utf8")
    raw = "1 1 1 2\n1\n1\nCAR\nTest\n2 7 2\n"
    for point, v, c in zip(k, [1, -1, 0, -1, -2, -1, -1], [2, 4, 5, 3, 4, 5, 4]):
        raw += f"\n{point}\n1 {v} {v} 1 1\n2 {c} {c} 0 0\n"
    eig = source / "EIGENVAL"
    eig.write_text(raw, encoding="utf8")

    def run(*args, ok=True):
        result = subprocess.run([sys.executable, launcher, *args], cwd=root,
                                capture_output=True, text=True, encoding="utf8")
        assert (result.returncode == 0) == ok, (args, result.stdout, result.stderr)
        assert "Traceback" not in result.stderr and "Glyph " not in result.stderr, result.stderr
        return result.stdout if ok else result.stderr

    run("--help")
    assert "matplotlib" in run("doctor")
    for cmd in ("band", "dos", "combo", "conv", "optics", "mag", "energy"):
        help_text = run(cmd, "--help")
        assert "示例" in help_text and "--style" in help_text
        assert "PNG" in help_text and "PDF" in help_text
    assert "bad.svg" in run("dos", source, "-o", "bad.svg", ok=False)
    assert "不存在" in run("band", "不存在", "-o", "bad.png", ok=False)
    assert "间接带隙 3.000000" in run("band", source.name, "-o", "default.png")
    assert {p.name for p in root.iterdir()} == {source.name, "default.png"}
    run("band", eig, "--style", "ppt", "-o", "ppt.png")
    assert (root / "ppt.png").read_bytes() == (root / "default.png").read_bytes()
    run("band", source, "--style", "paper", "-o", root / "论文 图.pdf")
    assert (root / "论文 图.pdf").read_bytes().startswith(b"%PDF")
    assert len(list(root.iterdir())) == 4
    # A split outside the ordinary window must still be reported in full mode.
    deep = raw.replace("1 -1 -1 1 1", "1 -40 -40.25 1 1")
    eig.write_text(deep, encoding="utf8")
    info = run("band", source, "--full", "-o", "all.png")
    assert "-40.250000" in info and "0.250000 eV" in info
    run("band", source, "--full", "--style", "ppt", "-o", "all-ppt.png")
    assert (root / "all.png").read_bytes() == (root / "all-ppt.png").read_bytes()
    run("band", eig, "--full", "--style", "paper", "-o", "all-paper.pdf")
    assert (root / "all-paper.pdf").read_bytes().startswith(b"%PDF")
    assert len(list(root.iterdir())) == 7
    eig.write_text(raw, encoding="utf8")
    assert "ppt.png" in run("band", source, "-o", "ppt.png", ok=False)
    for styles in [("both",), ("ppt", "--style", "paper"), ("ppt", "--style", "ppt")]:
        run("band", source, "--style", *styles, "-o", "bad.png", ok=False)
    if os.name == "posix" and os.getuid() != 0:
        assert "权限" in run("band", source, "-o", "/root/denied.png", ok=False)
    eig.write_text(raw.replace("1 1\n2 4", "0.5 1\n2 4"), encoding="utf8")
    metal = run("band", source, "--fermi", "1.5", "-o", "metal.png")
    assert "费米能级 1.500000" in metal and "带隙" not in metal
    single = raw.replace("1 1 1 2\n", "1 1 1 1\n")
    import re
    single = re.sub(r"(?m)^1 (-?\d+) \1 1 1$", r"1 \1 2", single)
    single = re.sub(r"(?m)^2 (\d+) \1 0 0$", r"2 \1 0", single)
    eig.write_text(single, encoding="utf8")
    info = run("band", source, "--full", "-o", "single.png")
    assert "间接带隙 3.000000" in info and "单通道" in info and "自旋" not in info
    eig.write_text(raw[:-20], encoding="utf8")
    run("band", source, "-o", "bad.png", ok=False)
    assert "POSCAR" in run("band", root, "-o", "bad.png", ok=False)
    assert not (root / "bad.png").exists()
    (source / "DOSCAR").write_text("1\na\nb\nc\nX\n3 -1 3 0 1\n-1 1 0\n0 0 1\n3 1 2\n")
    assert "DOS 带隙 4.000000" in run("dos", source, "-o", "dos.png")
    run("dos", source, "--style", "ppt", "-o", "dos-ppt.png")
    assert (root / "dos.png").read_bytes() == (root / "dos-ppt.png").read_bytes()
    run("dos", source, "--style", "paper", "-o", "dos.pdf")
    assert (root / "dos.pdf").read_bytes().startswith(b"%PDF")
    run("dos", source, "--style", "ppt", "--style", "paper", "-o", "bad.png", ok=False)
    run("dos", source, "-o", "dos.png", ok=False)
    run("dos", source, "--pdos", "-o", "bad.png", ok=False)
    (source / "POSCAR").write_text("C\n1\n1 0 0\n0 1 0\n0 0 1\nC\n1\nDirect\n0 0 0\n")
    with (source / "DOSCAR").open("a") as stream:
        stream.write("3 -1 3 0 1\n-1 1 0 0\n0 0 0 0\n3 0 0 1\n")
    assert "C 位点 1" in run("dos", source, "--pdos", "-o", "pdos.png")
    run("dos", source, "--pdos", "--style", "ppt", "-o", "pdos-ppt.png")
    assert (root / "pdos.png").read_bytes() == (root / "pdos-ppt.png").read_bytes()
    run("dos", source, "--pdos", "--style", "paper", "-o", "pdos.pdf")
    assert "C 位点 1" in run("dos", source, "--orbitals", "-o", "orb.png")
    run("dos", source, "--orbitals", "--style", "ppt", "-o", "orb-ppt.png")
    assert (root / "orb.png").read_bytes() == (root / "orb-ppt.png").read_bytes()
    run("dos", source, "--orbitals", "--style", "paper", "-o", "orb.pdf")
    run("dos", source, "--orbitals", "--pdos", "-o", "bad.png", ok=False)
    assert "C 位点 1" in run("dos", source, "--combined", "-o", "combined.png")
    run("dos", source, "--combined", "--style", "ppt", "-o", "combined-ppt.png")
    assert (root / "combined.png").read_bytes() == (root / "combined-ppt.png").read_bytes()
    run("dos", source, "--combined", "--style", "paper", "-o", "combined.pdf")
    run("dos", source, "--combined", "--orbitals", "-o", "bad.png", ok=False)
    pair = ["combo", "--band-dir", source, "--dos-dir", source]
    eig.write_text(raw, encoding="utf8")
    assert "通道" in run(*pair, "-o", "bad.png", ok=False)
    eig.write_text(single, encoding="utf8")
    assert "VBM" in run(*pair, "-o", "bad.png", ok=False)
    pair += ["--dos-vbm", "-1"]
    run(*pair, "-o", "pair.png")
    run(*pair, "--style", "ppt", "-o", "pair-ppt.png")
    assert (root / "pair.png").read_bytes() == (root / "pair-ppt.png").read_bytes()
    run(*pair, "--style", "paper", "-o", "pair.pdf")
    run(*pair, "--style", "paper", "--style", "ppt", "-o", "bad.png", ok=False)
    run(*pair, "-o", "pair.png", ok=False)
    (source / "OSZICAR").write_text("DAV: 1 8\nDAV: 2 -3\n1 F=-3 E0=-2.8\n")
    run("conv", source, "-o", "conv.png")
    run("conv", source, "--style", "ppt", "-o", "conv-ppt.png")
    assert (root / "conv.png").read_bytes() == (root / "conv-ppt.png").read_bytes()
    run("conv", source, "--style", "paper", "-o", "conv.pdf")
    run("conv", source, "--steps", "ionic", "--style", "paper", "-o", "ionic.pdf")
    run("conv", source, "--style", "paper", "--style", "ppt", "-o", "bad.png", ok=False)
    run("conv", source, "-o", "conv.png", ok=False)
    optic = source / "光谱 sample"
    optic.write_text("IMAGINARY DIELECTRIC FUNCTION\nenergy XX\n0 0\n1 4\n\n"
                     "REAL DIELECTRIC FUNCTION\nenergy XX\n0 1\n1 3\n")
    assert "101354" in run("optics", optic, "-o", "alpha.png")
    quad = [*pair, "--layout", "quad"]
    assert "介电" in run(*quad, "-o", "bad.png", ok=False)
    quad += ["--optics", optic, "--components", "xx"]
    assert "101354" in run(*quad, "-o", "quad.png")
    run(*quad, "--style", "ppt", "-o", "quad-ppt.png")
    assert (root / "quad.png").read_bytes() == (root / "quad-ppt.png").read_bytes()
    run(*quad, "--style", "paper", "-o", "quad.pdf")
    assert (root / "quad.pdf").read_bytes().startswith(b"%PDF")
    run("optics", optic, "--style", "ppt", "-o", "alpha-ppt.png")
    assert (root / "alpha.png").read_bytes() == (root / "alpha-ppt.png").read_bytes()
    run("optics", optic, "--style", "paper", "-o", "alpha.pdf")
    run("optics", optic, "--style", "paper", "--style", "ppt", "-o", "bad.png", ok=False)
    run("optics", optic, "-o", "alpha.png", ok=False)
    reflection = ("optics", optic, "--reflectance", "--normal", "z", "--n0", "1", "--angle", "0")
    assert "0 至 0.2" in run(*reflection, "-o", "R.png")
    run(*reflection, "--style", "ppt", "-o", "R-ppt.png")
    assert (root / "R.png").read_bytes() == (root / "R-ppt.png").read_bytes()
    run(*reflection, "--style", "paper", "-o", "R.pdf")
    run("optics", optic, "--reflectance", "-o", "bad.png", ok=False)
    for label, energy in (("FM", "-4"), ("AFM", "-4.25")):
        path = root / label
        path.mkdir()
        (path / "OSZICAR").write_text(f"1 F= -5 E0= {energy}\n")
        (path / "POSCAR").write_text("test\n1\n1 0 0\n0 1 0\n0 0 1\nCo\n2\n")
    mag = ["mag", "--case", "FM=FM", "--case", "AFM=AFM"]
    relax = [*mag, "--plots", "relax"]
    assert "2 f.u./cell" in run(*relax, "--check")
    run(*relax, "-o", "relax.png")
    run(*relax, "--style", "ppt", "-o", "relax-ppt.png")
    assert (root / "relax.png").read_bytes() == (root / "relax-ppt.png").read_bytes()
    run(*relax, "--style", "paper", "-o", "relax.pdf")
    assert (root / "relax.pdf").read_bytes().startswith(b"%PDF")
    assert "125 meV/f.u." in run(*mag, "--check")
    assert "-125 meV/f.u." in run(*mag, "--reference", "FM", "--check")
    run(*mag, "-o", "mag.png")
    run(*mag, "--style", "ppt", "-o", "mag-ppt.png")
    assert (root / "mag.png").read_bytes() == (root / "mag-ppt.png").read_bytes()
    run(*mag, "--style", "paper", "-o", "mag.pdf")
    assert (root / "mag.pdf").read_bytes().startswith(b"%PDF")
    run(*mag, "--reference", "missing", "-o", "bad.png", ok=False)
    moments = [*mag, "--plots", "moments"]
    run(*moments, "--check", ok=False)
    for name, val in (("FM", 1), ("AFM", -1)):
        (root / name / "OUTCAR").write_text(
            f"magnetization (x)\n# of ion s tot\n1 0 1.125\n2 0 {val}\nGeneral timing\n")
    assert "Co 2=-1" in run(*moments, "--check")
    run(*moments, "-o", "moments.png")
    run(*moments, "--style", "ppt", "-o", "moments-ppt.png")
    assert (root / "moments.png").read_bytes() == (root / "moments-ppt.png").read_bytes()
    run(*moments, "--style", "paper", "-o", "moments.pdf")
    assert (root / "moments.pdf").read_bytes().startswith(b"%PDF")
    volume = [*mag, "--plots", "volume"]
    run(*volume, "--check", ok=False)
    for name in ("FM", "AFM"):
        (root / name / "CONTCAR").write_text("test\n2\n1 0 0\n0 1 0\n0 0 1\nCo\n2\nDirect\n0 0 0\n.5 .5 .5\n")
    assert "4 Å³/f.u." in run(*volume, "--check")
    run(*volume, "-o", "cell.png")
    run(*volume, "--style", "ppt", "-o", "cell-ppt.png")
    assert (root / "cell.png").read_bytes() == (root / "cell-ppt.png").read_bytes()
    run(*volume, "--volume-unit", "fu", "--style", "paper", "-o", "fu.pdf")
    assert (root / "fu.pdf").read_bytes().startswith(b"%PDF")
    bonds = [*mag, "--plots", "bonds", "--center", "Co", "--nearest", "8"]
    assert "CN 8" in run(*bonds, "--check")
    run(*bonds, "-o", "bonds.png")
    run(*bonds, "--style", "ppt", "-o", "bonds-ppt.png")
    assert (root / "bonds.png").read_bytes() == (root / "bonds-ppt.png").read_bytes()
    run(*bonds, "--style", "paper", "-o", "bonds.pdf")
    assert (root / "bonds.pdf").read_bytes().startswith(b"%PDF")
    spins = [*mag, "--plots", "spins"]
    assert "8/8" in run(*spins, "--check")
    run(*spins, "-o", "spins.png")
    run(*mag, "--plots", "moments,spins", "--style", "ppt", "--outdir", "set")
    assert (root / "spins.png").read_bytes() == (root / "set/spins-ppt.png").read_bytes()
    run(*mag, "--all", "--style", "paper", "--outdir", "partial", "--format", "pdf", ok=False)
    assert {p.stem for p in (root / "partial").iterdir()} == {
        k+"-paper" for k in ("moments", "bonds", "volume", "spins")}
    run(*mag, "--plots", "spins,spins", "--check", ok=False)
    run(*mag, "--plots", "volume", "--all", "--check", ok=False)
    for name in ("FM", "AFM"):
        with (root / name / "OUTCAR").open("a") as stream:
            stream.write("FREE ENERGIE OF THE ION-ELECTRON SYSTEM\nenergy(sigma->0) = -4\nGeneral timing\n")
    assert run(*mag, "--all", "--check").count("检查通过") == 6
    run(*mag, "--plots", "spins,volume", "--outdir", "批量 test", "--format", "both")
    assert len(list((root / "批量 test").iterdir())) == 4
    run(*mag, "--plots", "spins,volume", "--outdir", "批量 test", ok=False)
    table = source / "energy data.csv"
    table.write_text("formula,energy,unit\nNaCl,-5,eV/fu\nNa2Cl,-6,eV/fu\n", encoding="utf8")
    opts = ("energy", table, "--mu", "Na=-1", "--mu", "Cl=-3", "--norm", "atom")
    assert "formation eV/atom" in run(*opts, "-o", "bars.png")
    run(*opts, "--style", "ppt", "-o", "bars-ppt.png")
    assert (root / "bars.png").read_bytes() == (root / "bars-ppt.png").read_bytes()
    run(*opts, "--style", "paper", "-o", "bars.pdf")
    run(*opts, "--style", "paper", "--style", "ppt", "--check", ok=False)
    table.write_text("formula,energy,unit\nLi,-2,eV/fu\nF2,-4,eV/fu\nLiF,-5,eV/fu\n", encoding="utf8")
    assert "-1 eV/f.u." in run("energy", table, "--plot", "levels", "-o", "levels.png")
    run("energy", table, "--plot", "balance", "--style", "paper", "-o", "balance.pdf")
    magnetic = root / "mag test"
    for name, value in (("stripe", "-5"), ("spiral", "-5.1")):
        case = magnetic / name
        case.mkdir(parents=True)
        (case / "POSCAR").write_text("test\n1\n1 0 0\n0 1 0\n0 0 1\nLi F\n1 1\n")
        (case / "OSZICAR").write_text(f"1 F= -5 E0= {value}\n")
    overlay = ("energy", table, "--mag-dir", magnetic, "--mag-reference", "stripe")
    assert "-1.1 eV/f.u." in run(*overlay, "--check")
    run(*overlay, "--style", "ppt", "-o", "aligned.png")
    run(*overlay, "--style", "paper", "-o", "aligned.pdf")
    run(*overlay, "--plot", "balance", "--check", ok=False)
    run("energy", table, "--mag-dir", magnetic, "--check", ok=False)
    table.write_text("formula,energy,unit\nNa,-1,eV/atom\nO2,-4,eV/fu\nK,-2,eV/atom\n"
                     "NaKO,-8,eV/fu\nK2O,-8,eV/fu\n", encoding="utf8")
    compare = ("energy", table, "--product", "NaKO", "--compare-product", "K2O")
    assert "-2 eV/f.u." in run(*compare, "--style", "ppt", "-o", "products.png")
    run(*compare, "--style", "paper", "-o", "products.pdf")
    run(*compare, "--plot", "bars", "--check", ok=False)
    polar = root / "测试 polar"
    for name, d in [("m010", -.3), ("zero", 0), ("p025", .6)]:
        folder = polar / name
        folder.mkdir(parents=True)
        (folder / "OUTCAR").write_text(
            "direct lattice vectors\n2 0 0\n0 3 0\n0 0 4\n"
            f"p[ion]=(0 0 0)\np[elc]=(0 0 {d})\n"
            f"ions per type = 2 4\nenergy(sigma->0) = {d*d}\n")
        (folder / "EIGENVAL").write_text(
            f"6 6 1 1\na\nb\nc\nX\n2 1 2\n0 0 0 1\n1 0 2\n2 {1+d} 0\n")
    opts = ("polar", polar, "--axis", "0", "0", "1")
    assert "40.054415850" in run(*opts, "-o", "polar.png")
    run(*opts, "--style", "paper", "-o", "polar.pdf")
    assert "180.000000000" in run(*opts, "--plot", "energy", "-o", "relation.png")
    run(*opts, "--plot", "energy", "--style", "paper", "-o", "relation.pdf")
    run(*opts, "--style", "ppt", "--style", "paper", "--check", ok=False)
    assert "Eg=0.700000" in run(*opts, "--all", "--style", "ppt", "--outdir", "set")
    run("polar", polar, "--plot", "gap", "--style", "paper", "-o", "gap.pdf")
    grid = source / "CHGCAR"
    grid.write_text("grid\n1\n2 0 0\n1 2 0\n0 0 3\nC\n1\nDirect\n0 0 0\n\n2 2 1\n1 2 3 4\n")
    opts = ("charge", source, "--hkl", "0", "0", "1")
    assert "N=2.50000000" in run(*opts, "-o", "slice.png")
    run(*opts, "--style", "paper", "-o", "slice.pdf")
    run(*opts, "--style", "ppt", "--style", "paper", "--check", ok=False)
    run(*opts, "--with-bars", "--check", ok=False)
    acf = source / "ACF.dat"
    acf.write_text("# X Y Z CHARGE MIN DIST ATOMIC VOL\n1 0 0 0 2.5 1 12\n")
    assert "Q(e)=[1.5]" in run(*opts, "--acf", acf, "--zval", "C=4", "-o", "q.png")
    assert "Q(e)=[1.5]" in run(*opts, "--zval", "C=4", "--style", "paper", "-o", "q.pdf")
    assert "Q(e)" not in run(*opts, "--no-bader", "--check")
    bars = ("bader", source, "--zval", "C=4")
    assert "C n=1 mean=+1.50000000" in run(*bars, "-o", "net-bars.png")
    run(*bars, "--style", "paper", "-o", "net-bars.pdf")
    run(*bars, "--style", "ppt", "--style", "paper", "--check", ok=False)
    pair = (*opts, "--with-bars", "--zval", "C=4")
    assert "C n=1 mean=+1.50000000" in run(*pair, "-o", "bader-pair.png")
    run(*pair, "--style", "paper", "-o", "bader-pair.pdf")
    run(*opts, "--with-bars", "--no-bader", "--check", ok=False)
    print("Smoke tests passed")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        check(Path(folder), Path(sys.argv[1]).resolve())
