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


def read_point(file):
    cell = ion = elc = None
    info = {}
    species = []
    opener = gzip.open if file.suffix == ".gz" else open
    with opener(file, "rt", errors="replace") as stream:
        for line in stream:
            if "direct lattice vectors" in line:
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
            if "p[" in line:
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
    if cell is None or abs(np.linalg.det(cell)) < 1e-10:
        raise ValueError("缺少有效晶格 direct lattice vectors")
    if ion is None or elc is None:
        raise ValueError("缺少完整 Berry 偶极矩 p[ion] 和 p[elc]")
    return cell, ion + elc, info


def analyze(root, axis, reference=0, points=None, expect=None):
    axis = np.asarray(axis, dtype=int)
    divisor = math.gcd(*axis.tolist())
    if not divisor:
        raise ValueError("晶轴不能为零")
    axis = axis // divisor
    if points:
        entries = [(float(x), Path(root) / name) for x, name in points]
    else:
        entries = []
        for f in Path(root).iterdir():
            if not f.is_dir():
                continue
            x = distortion(f)
            if x is None:
                if any((f / n).exists() for n in ("OUTCAR", "OUTCAR.gz")):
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
