"""Ordinary bands from a collinear spin-polarized VASP path calculation."""
from dataclasses import dataclass
from pathlib import Path
import re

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
    vbm: float
    cbm: float
    gap: float
    iv: int
    ic: int
    direct: bool
    splitting: float
    spin_max: np.ndarray  # maximum absolute spin difference per band along the path (eV)
    energy_range: tuple[float, float]  # relative to VBM (eV)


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


def _read(folder):
    reciprocal, points, path, segments, x, ticks, labels = _path(folder)
    with (folder / "EIGENVAL").open(encoding="utf-8") as f:
        if int(next(f).split()[-1]) != 2:
            raise ValueError("当前仅支持双自旋 EIGENVAL")
        for _ in range(3):
            next(f)
        system = next(f).strip()
        ne, nk, nb = map(int, next(f).split())
        if nk != len(points) or nb < 2:
            raise ValueError("请核对能带数和 KPOINTS 点数")
        raw = np.empty((nk, nb, 4))
        for i, point in enumerate(points):
            if next(f).strip():
                raise ValueError("EIGENVAL 分隔行异常")
            row = np.array(next(f).split(), float)
            if (row.shape != (4,) or (row[3] == 0) != path[i]
                    or not np.allclose(row[:3], point[:3], atol=1e-7, rtol=0)):
                raise ValueError(f"第 {i+1} 个 k 点不匹配，请使用同次计算文件")
            block = np.array([next(f).split() for _ in range(nb)], float)
            if block.shape != (nb, 5) or not np.array_equal(block[:, 0], np.arange(1, nb+1)):
                raise ValueError("EIGENVAL 带序号或自旋列不完整")
            raw[i] = block[:, 1:]
    if not np.isfinite(raw).all():
        raise ValueError("本征值或占据数无效")
    energy, occ = np.split(raw[path].transpose(2, 0, 1), 2)
    if not np.isin(occ, [0, 1]).all() or not (occ.sum(axis=(0, 2)) == ne).all():
        raise ValueError("存在部分占据或电子数不符，无法确定 VBM")
    filled = occ.astype(bool)
    if not filled.any() or filled.all():
        raise ValueError("缺少已占据或未占据能带")
    v = energy[filled].max()
    c = energy[~filled].min()
    if c <= v:
        raise ValueError("能带重叠或无正带隙，请核对金属性")
    vi = np.flatnonzero((energy == v).any(axis=(0, 2)))
    ci = np.flatnonzero((energy == c).any(axis=(0, 2)))
    k = points[path, :3]
    delta = k[vi, None] - k[ci]
    direct = np.any(np.all(abs(delta - np.rint(delta)) < 1e-8, axis=-1))
    relative = energy - v
    visible = ((relative >= -10) & (relative <= 8)).any(axis=0)
    differences = abs(energy[0] - energy[1])
    split = differences[visible].max()
    return Bands(folder, system, reciprocal, k, energy, occ, relative, segments,
                 x, ticks, labels, v, c, c-v, vi[0], ci[0], bool(direct), split,
                 differences.max(axis=0), (relative.min(), relative.max()))


def read_band(directory):
    try:
        return _read(Path(directory))
    except StopIteration:
        raise ValueError("输入文件截断，请核对 POSCAR、KPOINTS 和 EIGENVAL") from None
    except np.linalg.LinAlgError:
        raise ValueError("晶格不可逆，请核对 POSCAR") from None
