"""Fixed-cell Berry polarization paths. Dipoles in e Å, polarization in µC/cm²."""
from dataclasses import dataclass
import gzip
import math
from pathlib import Path
import re

import numpy as np


@dataclass
class PathData:
    x: np.ndarray
    files: list
    cell: np.ndarray
    axis: np.ndarray
    ref: int
    dipoles: np.ndarray
    raw: np.ndarray
    quantum: float
    shift: np.ndarray
    y: np.ndarray
    largest_step: float
    transverse: float


NUMBER = r"(?:\d+(?:\.\d*)?|\.\d+)"


def distortion(folder, explicit=False):
    name = folder.name.lower()
    values = []
    if not explicit and re.fullmatch(r"(?:\d+[_-])?zero", name):
        values.append(0.)
    match = re.fullmatch(r"(?:\d+_)?([mp+-]?)("+NUMBER+r")%?", name)
    if match and not explicit:
        values.append(float(match[2]) * (-1 if match[1] in ("m", "-") else 1))
    pos = folder / "POSCAR"
    if pos.is_file():
        with pos.open(errors="replace") as stream:
            match = re.search(r"(?:distortion|畸变)\s*[:=]?\s*([+-]?"+NUMBER+r")\s*%",
                              stream.readline(), re.I)
            if match:
                values.append(float(match[1]))
    if len(set(values)) > 1:
        raise ValueError(f"{folder} 目录与 POSCAR 畸变冲突 {values}")
    return values[0] if values else None


def vector(line):
    parts = line.replace("D", "E").replace("d", "e").split()
    if len(parts) < 3:
        raise ValueError("缺少三维向量")
    v = np.array(parts[:3], float)
    if not np.isfinite(v).all():
        raise ValueError("向量含非有限值")
    return v


def read_point(file, metadata_only=False):
    cell = ion = elc = None
    info = {}
    species = []
    opener = gzip.open if file.suffix == ".gz" else open
    with opener(file, "rt", errors="replace") as stream:
        for line in stream:
            if not metadata_only and "direct lattice vectors" in line:
                new = np.array([vector(stream.readline()) for _ in range(3)])
                if cell is not None and not np.allclose(cell, new, atol=1e-6, rtol=1e-6):
                    raise ValueError("晶格在计算中变化，请选择固定晶胞的极化结果")
                cell = new
            if "TITEL" in line and "=" in line:
                species.append(line.split("=")[1].strip())
            if "=" in line:
                key, value = line.split("=", 1)
                if key.strip() in ("ions per type", "LDAUU", "LDAUJ", "LDAUL"):
                    info[key.strip()] = " ".join(value.split())
                if key.strip() in ("GGA", "LHFCALC", "LDAU", "METAGGA", "LSORBIT", "LDAUTYPE", "ISPIN", "LNONCOLLINEAR"):
                    info[key.strip()] = value.split()[0].strip(".") if value.strip() else ""
            if not metadata_only and "p[" in line:
                m = re.search(r"p\[(ion|elc)\]\s*=\s*\(([^)]*)\)", line)
                if not m:
                    if "p[ion]" in line or "p[elc]" in line:
                        raise ValueError("p[ion] 或 p[elc] 截断")
                    continue
                if m[1] == "ion":
                    ion, elc = vector(m[2]), None
                else:
                    if ion is None or elc is not None:
                        raise ValueError("p[elc] 缺对应 p[ion]")
                    elc = vector(m[2])
    if species:
        info["TITEL"] = species
    if metadata_only:
        return info
    if cell is None or abs(np.linalg.det(cell)) < 1e-10:
        raise ValueError("缺少有效晶格 direct lattice vectors")
    if ion is None or elc is None:
        raise ValueError("缺少完整 Berry 偶极矩 p[ion] 和 p[elc]")
    return cell, ion + elc, info


def path_entries(root, reference, points, expect, source):
    if points:
        entries = [(float(x), Path(root) / name) for x, name in points]
    else:
        entries = []
        for f in Path(root).iterdir():
            if not f.is_dir():
                continue
            x = distortion(f)
            if x is None:
                if any((f / n).exists() for n in (source, source+".gz", "OUTCAR", "OUTCAR.gz")):
                    raise ValueError(f"{f} 畸变未知，请用 --point 列出各点")
                continue
            entries.append((x, f))
    entries.sort(key=lambda item: item[0])
    x = np.array([v for v, _ in entries])
    if not np.isfinite(x).all() or len(set(x)) != len(x):
        raise ValueError(f"畸变重复或无效 {x}")
    missing = set(expect or []) - set(x)
    if missing:
        raise ValueError(f"缺少预期畸变点 {sorted(missing)}")
    if reference not in x or len(x) < 2:
        raise ValueError(f"至少需要两点且需包含参考态 {reference}% ，已找到 {x}")
    ref = list(x).index(reference)
    return entries, x, ref


def analyze(root, axis, reference=0, points=None, expect=None):
    axis = np.asarray(axis, dtype=int)
    divisor = math.gcd(*axis.tolist())
    if not divisor:
        raise ValueError("晶轴不能为零")
    axis = axis // divisor
    entries, x, ref = path_entries(root, reference, points, expect, "OUTCAR")
    files, data, known = [], [], {}
    cell = None
    for v, folder in entries:
        if points and distortion(folder, explicit=True) not in (None, v):
            raise ValueError(f"{folder} 畸变与 --point {v} 冲突")
        file = folder if folder.is_file() else folder / "OUTCAR"
        if folder.is_dir() and file.exists() and file.with_suffix(".gz").exists():
            raise ValueError(f"{folder} 有两个 OUTCAR 候选，请用 --point 指定文件")
        if not file.exists() and file.with_suffix(".gz").exists():
            file = file.with_suffix(".gz")
        if not file.is_file():
            raise ValueError(f"{v}% 缺少 {file}")
        if file.resolve() in files:
            raise ValueError(f"重复使用 {file}")
        try:
            a, d, meta = read_point(file)
        except ValueError as exc:
            raise ValueError(f"{file} {exc}") from exc
        if cell is None:
            cell = a
        if not np.allclose(cell, a, rtol=1e-6, atol=1e-6):
            raise ValueError(f"{file} 晶格与 {files[0]} 不同，无法共用极化量子")
        for key, val in meta.items():
            if key in known and known[key] != val:
                raise ValueError(f"{file} {key} 冲突 {known[key]} 与 {val}")
            known[key] = val
        data.append(d)
        files.append(file.resolve())

    dipoles = np.array(data)
    direction = axis @ cell
    length = np.linalg.norm(direction)
    scale = 1602.176634 / abs(np.linalg.det(cell))
    projection = direction / length * scale
    raw = dipoles @ projection
    # Follow the nearest image in each reduced lattice coordinate.
    steps = np.linalg.solve(cell.T, np.diff(dipoles, axis=0).T).T
    jumps = np.rint(steps)
    size = np.abs(steps - jumps)
    if size.max() >= .49999:
        i, j = np.unravel_index(size.argmax(), size.shape)
        raise ValueError(f"{x[i]}% 到 {x[i+1]}% 晶格分量 {j+1} 接近半量子，分支不明，请提供中间点")
    shift = np.vstack([np.zeros(3), -jumps.cumsum(axis=0)]).astype(int)
    shift -= shift[ref].copy()
    delta = (dipoles - dipoles[ref] + shift @ cell) * scale
    unit = direction / length
    y = delta @ unit
    transverse = np.linalg.norm(delta - y[:, None]*unit, axis=1).max()
    return PathData(x, files, cell, axis, ref, dipoles, raw, length*scale,
                    shift, y, size.max(), transverse)


def report(p):
    print("晶格 Å", p.cell, "晶轴", p.axis, "参考 %", p.x[p.ref])
    print(f"轴向量子 {p.quantum:.9g} μC/cm²，最大相邻约化步长 {p.largest_step:.6g}")
    print(f"垂直于指定轴的最大极化变化 {p.transverse:.6g} μC/cm²，图中只显示轴向投影")
    print("假定各晶格分量真实步长均小于半量子，请确认采样完整、路径绝缘及轴向。")
    print("畸变%  总偶极矩(eÅ)  原始P  原始ΔP  修正整数(a,b,c)  连续ΔP(μC/cm²)  来源")
    for i, v in enumerate(p.x):
        print(f"{v:g} {p.dipoles[i]} {p.raw[i]:.9f} {p.raw[i]-p.raw[p.ref]:.9f} "
              f"{p.shift[i]} {p.y[i]:.9f} {p.files[i]}")


def point_energy(file):
    """Keep only the last ionic step, excluding electronic iteration energies."""
    opener = gzip.open if file.suffix == ".gz" else open
    counts = None
    energies = {}
    berry = False
    with opener(file, "rt", errors="replace") as stream:
        for line in stream:
            if "ions per type" in line and "=" in line:
                counts = list(map(int, line.split("=")[1].split()))
            if "Iteration" in line and re.search(r"Iteration\s+\d+\(\s*1\s*\)", line):
                berry = False
                energies.clear()
            if "p[ion]" in line:
                berry = True
                energies.clear()
            if "FREE ENERGIE OF THE ION-ELECTRON" in line:
                energies.clear()
            if not berry or "=" not in line:
                continue
            if re.search(r"free\s+energy\s+TOTEN\s*=", line):
                energies.clear()
            for key, pattern in (("free", r"free\s+energy\s+TOTEN"),
                                 ("sigma", r"energy\s*\(sigma->0\)"),
                                 ("without", r"energy\s+without\s+entropy")):
                match = re.search(pattern + r"\s*=\s*(\S+)", line)
                if match:
                    try:
                        value = float(match[1].upper().replace("D", "E"))
                    except ValueError:
                        continue
                    if math.isfinite(value):
                        energies[key] = value
    return energies, counts


def energy_path(p, kind, units, reference):
    rows = [point_energy(file) for file in p.files]
    if kind is None:
        kind = next((k for k in ("sigma", "without", "free")
                     if all(k in row for row, _ in rows)), None)
    for file, (row, counts) in zip(p.files, rows):
        if kind not in row:
            raise ValueError(f"{file} 最后 Berry 步缺少路径共用能量 {kind}，检测到 {list(row)}，请检查 OUTCAR")
        if units is None and (not counts or min(counts) <= 0):
            raise ValueError(f"{file} 缺少有效 ions per type，请指定 --formula-units")
    n = units if units is not None else math.gcd(*rows[0][1])
    if n <= 0 or any(c and any(v % n for v in c) for _, c in rows):
        raise ValueError("--formula-units 应为正整数且整除各类型离子数")
    raw = np.array([row[kind] for row, _ in rows])
    if reference is not None and reference not in p.x:
        raise ValueError(f"能量参考态 {reference}% 未采样")
    zero = raw.argmin() if reference is None else list(p.x).index(reference)
    y = (raw - raw[zero]) * (1000 / n)
    print(f"{kind} eV/cell，{n} f.u./cell，能量零点 {p.x[zero]:g}%")
    if not np.allclose(p.x + p.x[::-1], 2*p.x[p.ref], rtol=0, atol=1e-9):
        print("相对极化参考态采样不对称，保留原点列")
    print("畸变% ΔP(μC/cm²) E(eV/cell) ΔE(meV/f.u.)")
    for x, pol, e, de in zip(p.x, p.y, raw, y):
        print(f"{x:g} {pol:.9f} {e:.12g} {de:.9f}")
    print(f"末端减首端 {y[-1]-y[0]:.9g} meV/f.u.")
    return y

@dataclass
class GapPath:
    x: np.ndarray
    y: np.ndarray
    ref: int
    sampling: str


def outcar_levels(file, meta):
    opener = gzip.open if file.suffix == ".gz" else open
    blocks = []
    nk = nb = ne = None
    with opener(file, "rt", errors="replace") as stream:
        for line in stream:
            if "NKPTS" in line and "NBANDS" in line:
                nk, nb = map(int, re.findall(r"(?:NKPTS|NBANDS)\s*=\s*(\d+)", line))
            if "NELECT" in line and "=" in line:
                ne = float(line.split("=")[1].split()[0])
            if "E-fermi" in line:
                blocks = []
            if "band No." in line and "occupation" in line and nb:
                block = []
                for i in range(nb):
                    index, energy, occ = next(stream).split()
                    if int(index) != i+1:
                        raise ValueError("带序号异常")
                    block.append([float(energy), float(occ)])
                blocks.append(block)
    spinor = any(meta.get(k) == "T" for k in ("LSORBIT", "LNONCOLLINEAR"))
    channels = 1 if spinor else int(meta.get("ISPIN", 1))
    if not nk or not nb or not ne or len(blocks) != nk*channels:
        raise ValueError("缺少完整末步能级与占据表")
    a = np.array(blocks).reshape(channels, nk, nb, 2).transpose(1, 2, 3, 0)
    if not np.isfinite(a).all():
        raise ValueError("非有限能级或占据")
    return classify(file, a.reshape(nk, nb, -1), ne, None, spinor)


def eigen_gap(file, spinor=False):
    opener = gzip.open if file.suffix == ".gz" else open
    with opener(file, "rt", errors="replace") as stream:
        channels = int(stream.readline().split()[-1])

        for _ in range(4):
            stream.readline()
        electrons, nk, nb = stream.readline().split()
        ne, nk, nb = float(electrons), int(nk), int(nb)
        if channels not in (1, 2) or min(nk, nb) < 1 or not np.isfinite(ne) or ne <= 0:
            raise ValueError("EIGENVAL 头部无效")
        rows = (line.replace("D", "E").split() for line in stream if line.strip())
        weights = []
        raw = np.empty((nk, nb, channels*2))
        for block in raw:
            k = np.asarray(next(rows), float)
            if k.shape != (4,) or not np.isfinite(k).all() or k[3] < 0:
                raise ValueError("k 点或权重无效")
            weights.append(k[3])
            for j, band in enumerate(block, 1):
                row = next(rows)
                if len(row) != 1+2*channels or int(row[0]) != j:
                    raise ValueError(f"第 {j} 带缺能量或占据")
                band[:] = row[1:]
        if next(rows, None) or not np.isfinite(raw).all():
            raise ValueError("多余数据或非有限值")
    return classify(file, raw, ne, weights, spinor)


def classify(file, raw, ne, weights, spinor):
    nk, nb, width = raw.shape
    channels = width // 2
    energy, occ = np.split(raw, 2, axis=2)
    counts = occ.sum(axis=(1, 2))
    mean = np.average(counts, weights=weights) if weights and sum(weights) else counts.mean()
    tol = max(.0001, nb*channels*1e-6)
    cap = 1
    if weights is None:
        cap = 1 if channels == 2 or spinor else 2
    elif abs(mean-ne) > tol:
        if spinor or channels != 1 or abs(2*mean-ne) > tol:
            raise ValueError(f"加权占据 {mean:g} 与电子数 {ne:g} 不符")
    elif channels == 1 and not spinor:
        cap = 2
    filled = abs(occ-cap) <= 1e-6
    empty = abs(occ) <= 1e-6
    if weights is None and (filled | empty).all() and np.ptp(counts) == 0 and abs(mean-ne) > tol:
        raise ValueError(f"OUTCAR 占据 {mean:g} 与电子数 {ne:g} 不符")
    if not (filled | empty).all():
        gap, status = np.nan, "部分占据，可能金属或展宽，带隙未定"
    elif np.any(np.ptp(filled.sum(axis=1), axis=0)):
        gap, status = 0., "占据带数变化，金属性"
    elif not filled.any() or not empty.any():
        raise ValueError("缺已占据或未占据能带")
    else:
        v, c = energy[filled].max(), energy[empty].min()
        gap = max(0., c-v)
        status = f"VBM={v:.6f} CBM={c:.6f} eV " + ("有隙" if gap else "接触或重叠")
    print(f"{file} nk={nk} nb={nb} channels={channels} ne={ne:g} "
          f"occ={occ.min():g}..{occ.max():g} {status} Eg={gap:.6f} eV")
    return gap, (ne, channels), nk


def gap_path(root, reference=0, points=None, expect=None):
    entries, x, ref = path_entries(root, reference, points, expect, "EIGENVAL")
    gaps, seen, sizes, known, grids = [], set(), set(), {}, set()
    for v, folder in entries:
        if points and distortion(folder, explicit=True) not in (None, v):
            raise ValueError(f"{folder} 畸变冲突")
        file = folder
        if folder.is_dir():
            candidates = [folder / n for n in ("EIGENVAL", "EIGENVAL.gz") if (folder / n).is_file()]
            if not candidates:
                candidates = [folder / n for n in ("OUTCAR", "OUTCAR.gz") if (folder / n).is_file()]
            if len(candidates) != 1:
                raise ValueError(f"{v}% {folder} 需要唯一 EIGENVAL 或 OUTCAR（可 gzip）")
            file = candidates[0]
        if file.resolve() in seen:
            raise ValueError(f"重复使用 {file}")
        seen.add(file.resolve())
        print(f"{v:g}% ", end="")
        try:
            out = file.parent / "OUTCAR"
            if not out.exists():
                out = out.with_suffix(".gz")
            meta = read_point(out, metadata_only=True) if out.is_file() else {}
            for name, value in meta.items():
                if name in known and known[name] != value:
                    raise ValueError(f"{name} 冲突 {known[name]} 与 {value}")
                known[name] = value
            if file.name in ("OUTCAR", "OUTCAR.gz"):
                gap, key, nk = outcar_levels(file, meta)
            else:
                spinor = any(meta.get(k) == "T" for k in ("LSORBIT", "LNONCOLLINEAR"))
                gap, key, nk = eigen_gap(file, spinor)
            kfile = file.parent / "KPOINTS"
            grid = None
            if kfile.is_file():
                with kfile.open(errors="replace") as stream:
                    lines = [stream.readline().strip() for _ in range(4)]
                if lines[1] == "0" and lines[2].lower().startswith(("g", "m")):
                    dims = lines[3].split()[:3]
                    if len(dims) == 3 and all(d.isdigit() for d in dims):
                        grid = " × ".join(dims)
            grids.add(grid)
        except (IndexError, StopIteration, ValueError, EOFError) as exc:
            raise ValueError(f"{file} 能级表不完整或无效 {exc}") from exc
        if gaps and key != previous:
            raise ValueError(f"{file} 电子数或通道数冲突 {previous} 与 {key}")
        previous = key
        sizes.add(nk)
        gaps.append(gap)
    if not np.isfinite(gaps).any():
        raise ValueError("全部点带隙未定，请检查展宽与占据")
    print("请核对各结构的组成、计算方法、收敛和 k 点采样可比性")
    sampling = f"Nk = {nk}" if len(sizes) == 1 else "k"
    if len(grids) == 1 and grid:
        sampling = grid
    return GapPath(x, np.array(gaps), ref, sampling)
