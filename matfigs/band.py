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


def _lattice(folder):
    with (folder / "POSCAR").open(encoding="utf-8-sig") as f:
        next(f)
        scale = np.array(re.split(r"[!#]", next(f))[0].split(), float)
        cell = np.array([next(f).split()[:3] for _ in range(3)], float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or not np.isfinite(scale).all():
        raise ValueError("POSCAR 晶格或缩放系数无效")
    volume = abs(np.linalg.det(cell))
    if not volume:
        raise ValueError("POSCAR 晶格体积为零")
    if scale.size == 1 and scale[0] < 0:
        scale = np.cbrt(-scale / volume)
    if scale.size not in (1, 3) or np.any(scale <= 0):
        raise ValueError("POSCAR 需单个非零缩放值或三个正缩放值")
    return 2 * np.pi * np.linalg.inv(cell * scale).T, cell


def _rows(stream, width):
    for line in stream:
        body, _, label = line.partition("!")
        parts = body.split()
        if not parts or parts[0].startswith("#"):
            continue
        if len(parts) < width:
            raise ValueError(f"KPOINTS 坐标行至少需要 {width} 列：{body.strip()}")
        values = np.array(parts[:width], float)
        if not np.isfinite(values).all():
            raise ValueError("KPOINTS 包含非有限坐标或权重")
        yield values, label.strip() or " ".join(parts[width:])


def _route(header):
    # Legacy explicit files may end their title with a path, e.g. G-L-B1|B-Z.
    token = header.split()[-1] if header.split() else ""
    if not re.fullmatch(r"[\wΓ']+(?:[-|][\wΓ']+)+", token) or "-" not in token:
        return []
    groups = [part.split("-") for part in token.split("|")]
    if any(len(group) < 2 for group in groups):
        raise ValueError(f"KPOINTS 首行路径 {token} 有孤立标签，请检查断点 |")
    return [(a, b) for group in groups for a, b in zip(group, group[1:])]


def _explicit_segments(k, names, edges):
    # Repeated endpoints delimit segments. A turn without a repeated point
    # shares its vertex. Do not count a jump between two runs as a band.
    step = np.diff(k, axis=0)
    lengths = np.linalg.norm(step, axis=1)
    if len(k) < 2:
        raise ValueError("KPOINTS 路径至少需要两个点")
    spans = []
    start = 0
    for i, length in enumerate(lengths):
        if length < 1e-10:
            if i > start:
                spans.append((start, i))
            start = i + 1
        elif i > start:
            turn = np.linalg.norm(step[i]/length - step[i-1]/lengths[i-1]) > 2e-4
            if turn or names[i]:
                spans.append((start, i))
                start = i
    if start < len(k)-1:
        spans.append((start, len(k)-1))
    if not spans:
        raise ValueError("KPOINTS 路径没有非零长度的线段")
    # Adjacent, independently labelled endpoints may delimit a discontinuity.
    # Only drop a one-step connector when the segmentation supports a break.
    if edges:
        size, rem = divmod(len(k), len(edges))
        if not rem and size >= 2:
            trial = [(i, i+size-1) for i in range(0, len(k), size)]
            def straight(a, b):
                return (np.all(lengths[a:b] > 0) and
                        np.isclose(lengths[a:b].sum(), np.linalg.norm(k[b]-k[a]),
                                   rtol=1e-7, atol=1e-9))
            if all(straight(a, b) for a, b in trial) and all(
                    (edges[i-1][1] == edges[i][0]) == (lengths[a-1] < 1e-10)
                    for i, (a, _) in enumerate(trial) if i):
                return trial
    runs = []
    for i, (a, b) in enumerate(spans):
        if (i and i+1 < len(spans) and b == a+1 and
                spans[i-1][1] == a and spans[i+1][0] == b and
                spans[i-1][0] < a-1 and spans[i+1][1] > b+1):
            if ((edges and len(runs) < len(edges) and
                 edges[len(runs)-1][1] != edges[len(runs)][0]) or
                    (names[a] and names[b] and lengths[a] > 3*max(lengths[a-1], lengths[b]))):
                continue
        runs.append((a, b))
    if edges and len(edges) != len(runs):
        parsed = "、".join(f"{a}→{b}" for a, b in edges)
        raise ValueError(f"KPOINTS 标签解析为 {len(edges)} 段（{parsed}），"
                         f"坐标识别出 {len(runs)} 段（{len(k)} 点）。"
                         "请检查是否漏写中间段；- 表示连接，| 表示断开。")
    if edges:
        for i, (a, _) in enumerate(runs[1:], 1):
            prev = runs[i-1][1]
            if (edges[i-1][1] == edges[i][0]) != np.allclose(k[prev], k[a], atol=1e-8, rtol=0):
                raise ValueError(f"第 {i}、{i+1} 段标签与坐标连接关系不符，请检查 - 或 |")
    return runs


def _path(folder):
    reciprocal, cell = _lattice(folder)
    with (folder / "KPOINTS").open(encoding="utf-8-sig") as f:
        header = next(f).strip()
        count = int(next(f).split()[0])
        mode = next(f).strip().lower()
        if count <= 0:
            raise ValueError("自动网格未指定能带路径，请提供与 EIGENVAL 对应的 Line-mode 或显式路径")
        line_mode = mode.startswith("l")
        coord = next(f).strip().lower() if line_mode else mode
        cartesian = coord.startswith(("c", "k"))
        if line_mode:
            rows = list(_rows(f, 3))
            if count < 2 or not rows or len(rows) % 2:
                raise ValueError(f"Line-mode 读到 {len(rows)} 个端点，每段需要一对端点和至少两个采样点")
            blocks, spans, edges = [], [], []
            for i in range(0, len(rows), 2):
                (p, a), (q, b) = rows[i:i+2]
                start = len(blocks)*count
                blocks.append(np.linspace(p, q, count))
                spans.append((start, start+count-1))
                edges.append((a, b))
            points = np.column_stack((np.vstack(blocks), np.ones(len(blocks)*count)))
            path = np.ones(len(points), bool)
        else:
            stream = _rows(f, 4)
            rows = [next(stream) for _ in range(count)]
            points = np.array([v for v, _ in rows])
            if (points[:, 3] < 0).any():
                raise ValueError("KPOINTS 权重不能为负")
            path = points[:, 3] == 0
            if not path.any():
                path[:] = True
            names = [name for (_, name), keep in zip(rows, path) if keep]
            edges = [] if any(names) else _route(header)
            spans = _explicit_segments(points[path, :3], names, edges)
            if edges:
                edges = [tuple("Γ" if s in ("G", "Gamma") else s for s in pair) for pair in edges]
            else:
                edges = [(names[a], names[b]) for a, b in spans]
    if cartesian:
        points[:, :3] = points[:, :3] @ cell.T
    k = points[path, :3]
    segments, labels, ticks = [], [], [0.]
    x = np.full(len(k), np.nan)
    for j, ((start, end), (a, b)) in enumerate(zip(spans, edges)):
        seg = slice(start, end+1)
        distance = np.linalg.norm(np.diff(k[seg], axis=0) @ reciprocal, axis=1)
        if not distance.sum():
            raise ValueError(f"KPOINTS 第 {j+1} 段起终点重合，无法计算路径长度")
        if j:
            prev = spans[j-1][1]
            same = np.allclose(k[prev], k[start], atol=1e-9, rtol=0)
            if same and (not a or not edges[j-1][1] or labels[-1] == a):
                if a:
                    labels[-1] = a
            else:
                labels[-1] += "|" + (a or _coordinate(k[start]))
        else:
            labels.append(a or _coordinate(k[start]))
        labels.append(b or _coordinate(k[end]))
        segments.append(seg)
        x[seg] = ticks[-1] + np.r_[0., distance.cumsum()]
        ticks.append(x[end])
    if not np.isfinite(x).all():
        raise ValueError("KPOINTS 含无法归入线段的重复点，请核对路径")
    return reciprocal, points, path, segments, x, np.array(ticks), labels


def _coordinate(point):
    return "(" + ",".join(f"{v:.4g}" for v in point) + ")"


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


def _read(folder, fermi, lookup_fermi=True):
    reciprocal, points, path, segments, x, ticks, labels = _path(folder)
    with (folder / "EIGENVAL").open(encoding="utf-8") as f:
        channels = int(next(f).split()[-1])
        if channels not in (1, 2):
            raise ValueError("EIGENVAL 需为 ISPIN=1 或 2")
        for _ in range(3):
            next(f)
        system = next(f).strip()
        ne, nk, nb = map(int, next(f).split())
        if nk != len(points):
            raise ValueError(f"KPOINTS 解析出 {len(segments)} 段、共 {len(points)} 个 k 点，"
                             f"EIGENVAL 有 {nk} 个，请核对每段点数和计算目录")
        if nb < 2:
            raise ValueError("请核对能带数")
        raw = np.empty((nk, nb, 2 * channels))
        for i, point in enumerate(points):
            if next(f).strip():
                raise ValueError("EIGENVAL 分隔行异常")
            row = np.array(next(f).split(), float)
            if (row.shape != (4,) or not np.isfinite(row).all()
                    or not np.allclose(row[:3], point[:3], atol=1e-7, rtol=1e-7)):
                raise ValueError(f"第 {i+1} 个 k 点不匹配，请使用同次计算文件")
            block = np.array([next(f).split() for _ in range(nb)], float)
            if block.shape != (nb, 1 + 2 * channels) or not np.array_equal(block[:, 0], np.arange(1, nb+1)):
                raise ValueError("EIGENVAL 带序号或自旋列不完整")
            raw[i] = block[:, 1:]
    return _analyse(folder, fermi, lookup_fermi, (reciprocal, points, path, segments, x, ticks, labels),
                    raw, ne, system)


def _analyse(folder, fermi, lookup_fermi, route, raw, ne, system):
    reciprocal, points, path, segments, x, ticks, labels = route
    channels = raw.shape[-1] // 2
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
        if lookup_fermi:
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
    window = (-10, max(8, np.ceil(gap + max(1, gap*.35)))) if gap is not None else (-10, 8)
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


def read_band(directory, *, fermi=None, lookup_fermi=True):
    try:
        return _read(Path(directory), fermi, lookup_fermi)
    except StopIteration:
        raise ValueError("输入文件截断，请核对 POSCAR、KPOINTS 和 EIGENVAL") from None
    except np.linalg.LinAlgError:
        raise ValueError("晶格不可逆，请核对 POSCAR") from None
