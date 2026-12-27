"""Path eigenvalues for one or two collinear VASP channels."""
from dataclasses import dataclass
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np


@dataclass
class Bands:
    source: Path
    system: str
    reciprocal: np.ndarray  # rows in inverse angstroms, including 2 pi
    k: np.ndarray
    energy: np.ndarray  # spin, path point, band (eV)
    occupation: np.ndarray
    relative: np.ndarray
    segments: list
    x: np.ndarray
    ticks: np.ndarray
    labels: list
    vbm: float | None
    cbm: float | None
    gap: float | None
    iv: int | None
    ic: int | None
    direct: bool | None
    splitting: float | None
    spin_max: np.ndarray | None
    energy_range: tuple[float, float]
    fermi: float | None
    fermi_source: str | None
    window: tuple[float, float]

    @property
    def reference(self):
        if self.vbm is not None:
            return "VBM"
        return "EF" if self.fermi is not None else None


def _path(folder):
    with (folder / "POSCAR").open(encoding="utf-8") as f:
        next(f)
        scale, = map(float, next(f).split())
        cell = np.array([next(f).split()[:3] for _ in range(3)], float)
    if not np.isfinite(scale) or scale <= 0 or not np.isfinite(cell).all():
        raise ValueError("需要正的单一 POSCAR 缩放系数和有效晶格")
    reciprocal = 2 * np.pi * np.linalg.inv(cell * scale).T
    with (folder / "KPOINTS").open(encoding="utf-8") as f:
        route = next(f).strip().split()[-1]
        count = int(next(f))
        if not next(f).lower().startswith("r"):
            raise ValueError("仅支持显式 Reciprocal 路径")
        points = np.array([next(f).split()[:4] for _ in range(count)], float)
    if points.shape != (count, 4) or not np.isfinite(points).all() or (points[:, 3] < 0).any():
        raise ValueError("请核对 KPOINTS 坐标和权重")
    path = points[:, 3] == 0
    if not path.any() or not path[path.argmax():].all():
        raise ValueError("请将零权重路径点连续放在网格之后")
    if not re.fullmatch(r"[A-Za-zΓ]+\d*(?:[-|][A-Za-zΓ]+\d*)+", route):
        raise ValueError("请在 KPOINTS 首行末尾给出路径，如 G-L-B1|B-Z")
    groups = [part.split("-") for part in route.split("|")]
    edges = [(a, b) for group in groups for a, b in zip(group, group[1:])]
    k = points[path, :3]
    size, rem = divmod(len(k), len(edges))
    if min(map(len, groups)) < 2 or rem or size < 2:
        raise ValueError("路径各段需等点数并包含两端")
    segments, labels, ticks = [], [], [0.]
    x = np.empty(len(k))
    for j, (a, b) in enumerate(edges):
        seg = slice(j * size, (j + 1) * size)
        q = k[seg]
        step = np.diff(q, axis=0)
        if not np.allclose(step, step[0], atol=1e-8, rtol=0) or not step[0].any():
            raise ValueError("路径分段与坐标不符，请核对 KPOINTS")
        if j:
            joined = edges[j - 1][1] == a
            if joined != np.allclose(q[0], k[seg.start - 1], atol=1e-8, rtol=0):
                raise ValueError("路径断点与坐标不符")
            if not joined:
                labels[-1] += "|" + a
        else:
            labels.append(a)
        labels.append(b)
        segments.append(seg)
        x[seg] = ticks[-1] + np.r_[0., np.linalg.norm(step @ reciprocal, axis=1).cumsum()]
        ticks.append(x[seg.stop - 1])
    return reciprocal, points, path, segments, x, np.array(ticks), labels


def _fermi(folder, supplied):
    if supplied is not None:
        return supplied, "--fermi"
    out = folder / "OUTCAR"
    value = None
    if out.is_file():
        with out.open(encoding="utf8", errors="replace") as stream:
            for line in stream:
                match = re.search(r"\bE-fermi\s*:\s*(\S+)", line)
                if match:
                    value = match.group(1)
        if value is not None:
            return float(value), out.name
    xml = folder / "vasprun.xml"
    if xml.is_file():
        try:
            for _, node in ET.iterparse(xml):
                if node.tag == "i" and node.get("name") == "efermi":
                    value = node.text
                node.clear()
        except ET.ParseError:
            raise ValueError("vasprun.xml 不完整，请用 --fermi 提供同次计算的费米能级") from None
        if value is not None:
            return float(value), xml.name
    return None, None


def _read(folder, fermi):
    reciprocal, points, path, segments, x, ticks, labels = _path(folder)
    with (folder / "EIGENVAL").open(encoding="utf-8") as f:
        channels = int(next(f).split()[-1])
        if channels not in (1, 2):
            raise ValueError("EIGENVAL 需为 ISPIN=1 或 2")
        for _ in range(3):
            next(f)
        system = next(f).strip()
        ne, nk, nb = map(int, next(f).split())
        if nk != len(points) or nb < 2:
            raise ValueError("请核对能带数和 KPOINTS 点数")
        raw = np.empty((nk, nb, 2 * channels))
        for i, point in enumerate(points):
            if next(f).strip():
                raise ValueError("EIGENVAL 分隔行异常")
            row = np.array(next(f).split(), float)
            if (row.shape != (4,) or (row[3] == 0) != path[i]
                    or not np.allclose(row[:3], point[:3], atol=1e-7, rtol=0)):
                raise ValueError(f"第 {i+1} 个 k 点不匹配，请使用同次计算文件")
            block = np.array([next(f).split() for _ in range(nb)], float)
            if block.shape != (nb, 1 + 2 * channels) or not np.array_equal(block[:, 0], np.arange(1, nb+1)):
                raise ValueError("EIGENVAL 带序号或自旋列不完整")
            raw[i] = block[:, 1:]
    if not np.isfinite(raw).all():
        raise ValueError("本征值或占据数无效")
    energy, occ = np.split(raw[path].transpose(2, 0, 1), 2)
    k = points[path, :3]
    capacity = 2 if channels == 1 else 1
    if occ.min() < 0 or occ.max() > capacity:
        raise ValueError("占据数超出通道容量，请检查展宽方法和自旋列")
    # Some one-channel exports normalize a filled pair to 1 rather than 2.
    if channels == 1 and np.isin(occ, [0, 1]).all() and np.all(2*occ.sum(axis=(0, 2)) == ne):
        capacity = 1
    partial = not np.isin(occ, [0, capacity]).all()
    metal = partial
    if not partial:
        filled = occ == capacity
        if not filled.any() or filled.all():
            raise ValueError("缺少已占据或未占据能带")
        counts = filled.sum(axis=(0, 2)) * (2 if channels == 1 else 1)
        if counts.min() == counts.max() and counts[0] != ne:
            raise ValueError("占据数与电子数不符，请检查 EIGENVAL")
        v = energy[filled].max()
        c = energy[~filled].min()
        metal = c <= v or counts.min() != counts.max()
    ef = origin = None
    if metal:
        v = c = gap = iv = ic = direct = None
        ef, origin = _fermi(folder, fermi)
        if ef is not None and not np.isfinite(ef):
            raise ValueError("费米能级必须是有限数值（eV）")
        relative = energy - ef if ef is not None else energy.copy()
    else:
        vi = np.flatnonzero((energy == v).any(axis=(0, 2)))
        ci = np.flatnonzero((energy == c).any(axis=(0, 2)))
        delta = k[vi, None] - k[ci]
        direct = bool(np.any(np.all(abs(delta - np.rint(delta)) < 1e-8, axis=-1)))
        iv, ic, gap = vi[0], ci[0], c-v
        relative = energy - v
    window = (-10, max(8, np.ceil(gap + 1))) if gap is not None else (-10, 8)
    if gap is None and ef is None:
        window = (np.floor(relative.min())-1, np.ceil(relative.max())+1)
    split = peaks = None
    if channels == 2:
        visible = ((relative >= window[0]) & (relative <= window[1])).any(axis=0)
        differences = abs(energy[0] - energy[1])
        split = differences[visible].max(initial=0)
        peaks = differences.max(axis=0)
    return Bands(folder, system, reciprocal, k, energy, occ, relative, segments,
                 x, ticks, labels, v, c, gap, iv, ic, direct, split, peaks,
                 (relative.min(), relative.max()), ef, origin, window)


def read_band(directory, *, fermi=None):
    try:
        return _read(Path(directory), fermi)
    except StopIteration:
        raise ValueError("输入文件截断，请核对 POSCAR、KPOINTS 和 EIGENVAL") from None
    except np.linalg.LinAlgError:
        raise ValueError("晶格不可逆，请核对 POSCAR") from None
