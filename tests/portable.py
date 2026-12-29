"""Build from the explicit manifest or check an independently downloaded archive."""
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

FILES = ("LICENSE", "README.md", "requirements.txt", "matfigs.py",
         "matfigs/__init__.py", "matfigs/cli.py", "matfigs/__main__.py",
         "matfigs/band.py", "matfigs/band_plot.py",
         "matfigs/dos.py", "matfigs/dos_plot.py", "matfigs/combo.py", "matfigs/conv.py",
         "matfigs/optics.py", "matfigs/quad.py", "matfigs/mag.py", "matfigs/mag_plot.py",
         "matfigs/moments.py", "matfigs/volume.py", "matfigs/bonds.py", "matfigs/relax.py",
         "matfigs/spins.py", "matfigs/mag_levels.py", "matfigs/reaction.py", "matfigs/reaction_plot.py", "matfigs/energy.py",
         "matfigs/bader.py", "matfigs/charge.py", "matfigs/polar.py", "matfigs/polar_plot.py")
mode, tag = sys.argv[1:]
base = f"matfigs-{tag}-portable"
archive = Path(base + ".zip")
checksum = Path(archive.name + ".sha256")
names = [base + "/" + path for path in FILES]
if mode == "build":
    with ZipFile(archive, "x", compression=ZIP_DEFLATED) as package:
        for path, name in zip(FILES, names):
            assert Path(path).is_file() and not Path(path).is_symlink()
            package.write(path, name)
with ZipFile(archive) as package:
    assert package.namelist() == names and package.testzip() is None
    assert f'__version__ = "{tag[1:]}"' in package.read(names[4]).decode()
digest = sha256(archive.read_bytes()).hexdigest()
line = f"{digest}  {archive.name}\n"
if mode == "build":
    checksum.write_bytes(line.encode())
else:
    assert mode == "verify" and checksum.read_bytes() == line.encode()
print(digest)
