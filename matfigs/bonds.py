"""Periodic, center-resolved bond geometry from VASP structures."""
from dataclasses import dataclass
from itertools import combinations, product
import math
import textwrap

import numpy as np

from .mag import _open
from .volume import Cell, comparable_structures, lattice, read_volume, vector


class Positions(Cell):
    def __init__(self):
        super().__init__()
        self.cart = self.direct = self.finalpos = None
        self.table = False

    def feed(self, line):
        super().feed(line)
        if "POSITION" in line and "TOTAL-FORCE" in line:
            self.cart = []
            self.table = True
        elif self.table:
            if line.strip().startswith("---") or not line.strip():
                if self.cart:
                    self.table = False
            else:
                self.cart.append(vector(line))

    def xml(self, node):
        super().xml(node)
        if node.tag == "calculation":
            node = node.find("structure")
            self.direct = None
            if node is None:
                return
        coords = [vector(v.text or "") for v in node.findall("varray[@name='positions']/v")]
        if node.get("name") == "finalpos":
            self.finalpos = coords
        else:
            self.direct = coords


class Geometry:
    def __init__(self):
        self.cells = {}
        self.coords = {}

    def cell(self, path):
        self.cells[path.name] = cell = Positions()
        return cell

    def structure(self, path):
        with _open(path) as stream:
            basis, scale = lattice(stream)
            fields = stream.readline().partition("!")[0].split()
            if not fields[0].isdigit():
                fields = stream.readline().partition("!")[0].split()
            count = sum(map(int, fields))
            mode = stream.readline().strip().lower()
            if mode.startswith("s"):
                mode = stream.readline().strip().lower()
            if not mode.startswith(("d", "c", "k")):
                raise ValueError(f"{path.name} 缺 Direct / Cartesian 坐标模式")
            xyz = np.array([vector(stream.readline()) for _ in range(count)])
            if xyz.shape != (count, 3):
                raise ValueError(f"{path.name} 需要 {count} 行三维坐标")
            self.coords[path.name] = xyz if mode.startswith("d") else xyz * scale @ np.linalg.inv(basis)

    def resolve(self, row, basis):
        for name, cell in self.cells.items():
            for suffix, coords in (("/finalpos", cell.finalpos), ("", cell.direct)):
                if coords:
                    self.coords[name + suffix] = coords
            if cell.cart is not None:
                if np.shape(cell.cart) != (sum(row.counts), 3):
                    raise ValueError(f"{name} POSITION 表不完整")
                self.coords[name] = np.asarray(cell.cart) @ np.linalg.inv(basis)
        if not self.coords:
            raise ValueError("缺末步原子坐标，请提供 CONTCAR、XML positions 或 OUTCAR POSITION 表")
        first = None
        for source, xyz in self.coords.items():
            if np.shape(xyz) != (sum(row.counts), 3) or not np.isfinite(xyz).all():
                raise ValueError(f"{source} 坐标应为 {sum(row.counts)} × 3 有限数")
            if first is None:
                first = source
                row.xyz = np.asarray(xyz)
                row.notes.append("坐标 " + source)
            else:
                diff = xyz - row.xyz
                err = np.linalg.norm((diff - np.rint(diff)) @ basis, axis=1)
                row.notes.append(f"{source} 坐标最大差 {max(err):.4g} Å")
                if max(err) > 1e-5:
                    raise ValueError(f"{first} 与 {source} 原子 {err.argmax()+1} 坐标冲突 {max(err)} Å")
        row.basis = basis


def read_structure(name, path):
    return read_volume(name, path, Geometry())


def select(spec, atoms):
    if spec is None:
        return list(range(len(atoms)))
    indices = set()
    for part in spec.split(","):
        key = part.strip()
        if key.isdecimal() and 1 <= int(key) <= len(atoms):
            indices.add(int(key)-1)
        elif key in atoms:
            indices.update(i for i, el in enumerate(atoms) if el == key)
        else:
            raise ValueError(f"未知元素或编号 {key!r}，可选 {sorted(set(atoms))} 或 1–{len(atoms)}")
    return sorted(indices)


def shell(row, center, candidates, nearest, cutoff, reciprocal):
    # |fractional component i| <= radius * norm(column i of inverse lattice).
    # Grow an exact sphere until it contains the requested coordination.
    radius = cutoff or (row.volume / len(candidates))**(1/3) * .7
    delta = row.xyz[candidates] - row.xyz[center]
    shift = np.rint(delta).astype(int)
    delta -= shift
    while True:
        hits = []
        bound = radius * reciprocal + 1e-10
        lower = np.ceil(-bound-delta).astype(int)
        upper = np.floor(bound-delta).astype(int)
        for j in np.flatnonzero(np.all(lower <= upper, axis=1)):
            idx, d = candidates[j], delta[j]
            lo, hi = lower[j], upper[j]
            for t in product(*(range(a, b+1) for a, b in zip(lo, hi))):
                image = t - shift[j]
                if idx == center and not image.any():
                    continue
                vec = (d+t) @ row.basis
                length = float(np.linalg.norm(vec))
                if length < 1e-10:
                    raise ValueError(f"原子 {center+1} 和 {idx+1} 周期重合")
                if length <= radius + 1e-10:
                    hits.append((length, idx, image, vec))
        hits.sort(key=lambda h: h[0])
        if cutoff or (len(hits) >= nearest and hits[nearest-1][0] + 1e-7 < radius):
            if nearest and len(hits) > nearest and hits[nearest][0]-hits[nearest-1][0] < 1e-7:
                raise ValueError(f"原子 {center+1} 第 {nearest} 近邻并列，请扩大配位或用 --cutoff")
            return hits[:nearest]
        radius *= 2


def nearest_distance(row, center, candidates, reciprocal):
    # A growing sphere includes ties and self images, even in skew cells.
    limit = min(min(np.linalg.norm(row.basis, axis=1)),
                (row.volume / len(candidates))**(1/3))
    while not (hits := shell(row, center, candidates, None, limit, reciprocal)):
        limit *= 2
    return hits[0][0]


@dataclass
class Result:
    rows: list
    values: list
    center: str
    neighbor: str
    counts: list
    rule: str


def bonds(runs, center, neighbor=None, nearest=None, cutoff=None, reader=read_structure, auto=False):
    if not auto and (not center or (nearest is None) == (cutoff is None)):
        raise ValueError("请指定 --center 以及 --nearest N 或 --cutoff Å")
    if nearest is not None and nearest < 1 or cutoff is not None and not (0 < cutoff < math.inf):
        raise ValueError("近邻数或半径应为正有限值")
    rows = comparable_structures(runs, reader)
    if len({r.source.name.startswith("POSCAR") for r in rows}) > 1:
        raise ValueError("不可混合 POSCAR 输入结构与末步结构")
    groups, counts, species = [], [], [set(), set()]
    numbered = {}
    for row in rows:
        atoms = [el for el, n in zip(row.elements, row.counts) for _ in range(n)]
        centers, candidates = select(center, atoms), select(neighbor, atoms)
        for spec in (center, neighbor):
            for key in (spec or "").split(","):
                if key.strip().isdecimal():
                    i = int(key)-1
                    if numbered.setdefault(i, atoms[i]) != atoms[i]:
                        raise ValueError(f"{row.name} 原子 {i+1} 元素不同，请核对位点")
        counts.append(len(centers))
        group = []
        reciprocal = np.linalg.norm(np.linalg.inv(row.basis), axis=0)
        for i in centers:
            radius = 1.15*nearest_distance(row, i, candidates, reciprocal) if auto else cutoff
            hits = shell(row, i, candidates, nearest, radius, reciprocal)
            species[0].add(atoms[i])
            species[1].update(atoms[h[1]] for h in hits)
            lengths = [h[0] for h in hits]
            angles = [math.degrees(math.atan2(np.linalg.norm(np.cross(a, b)), a @ b))
                      for (_, _, _, a), (_, _, _, b) in combinations(hits, 2)]
            print(row.name, atoms[i]+str(i+1), "CN", len(hits),
                  *(f"{atoms[k]}{k+1}{t.tolist()}={v:.9f}Å" for v, k, t, _ in hits),
                  "角度(°)", *(f"{v:.8f}" for v in angles))
            group.append((lengths, angles))
        if not any(x for x, _ in group):
            raise ValueError(f"{row.name} 半径 {cutoff} Å 内无指定近邻")
        groups.append(group)
    pair = all(len(x) == 2 for g in groups for x, _ in g)
    values = []
    for row, group in zip(rows, groups):
        lengths, angles = zip(*group)
        data = [list(v) for v in zip(*lengths)] if pair else [[x for vs in lengths for x in vs]]
        data.append([x for vs in angles for x in vs])
        values.append(data)
        for key, vs in zip(["短键 Å", "长键 Å", "键角 °"] if pair else ["键长 Å", "键角 °"], data):
            if vs:
                print(row.name, key, len(vs), "mean/min/max", *(f"{v:.9f}" for v in (np.mean(vs), min(vs), max(vs))))
            else:
                print(row.name, "无可定义键角")
    if not any(v[-1] for v in values):
        for v in values:
            v.pop()
    return Result(rows, values, *("/".join(sorted(s)) for s in species), counts,
                  "r ≤ 1.15 d_min" if auto else f"N={nearest}" if nearest else f"r ≤ {cutoff:g} Å")


def figure(result, paper, cn, page=None):
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator
    from .mag_plot import COLORS, INK, GRAY, _header

    rows, data = result.rows, result.values
    m = len(data[0])
    c, n = result.center, result.neighbor
    bond, angle = f"{n}–{c}", f"{n}–{c}–{n}"
    if max(len(c), len(n)) > 7 or "/" in c+n:
        bond, angle = "", ""
    length = "键长" if cn else "length"
    bend = "键角" if cn else "angle"
    kinds = (["短键", "长键"] if cn else ["short", "long"]) if m == 3 else [length]
    titles = [f"{bond} {k} (Å)" for k in kinds]
    if m > 1:
        titles.append(f"{angle} {bend} (°)")
    long = max(len(r.name) for r in rows) > 6
    labels = [textwrap.fill(r.name, 6 if paper else 7, break_on_hyphens=False) for r in rows]
    per = (3 if long else 4) if m == 3 else (4 if long else 6)
    if m == 1:
        per = 6 if long else 9
    if long and paper:
        per = min(per, 3)
    lines = max(t.count("\n") for t in labels)
    groups = math.ceil(len(rows)/per)
    width = (180 if m > 1 or len(rows) > 4 else 85)/25.4 if paper else 11
    h = 1.8 if paper else 3.2
    step = h + (.68 + lines*.16 if paper else 1.05 + lines*.21)
    height = (0 if paper else 2.15) + step*groups
    fig = Figure(figsize=(width, height))
    if not paper:
        title = (f"{bond} 键长" if cn else f"{bond} bond lengths")
        if m > 1:
            title += (f" 与 {angle} 键角" if cn else f" and {angle} angles")
        count = str(result.counts[0]) if len(set(result.counts)) == 1 else "–".join(
            map(str, (min(result.counts), max(result.counts))))
        if cn:
            note = f"每胞 {count} 个 {c} 中心，按周期边界选取 {n} 近邻（{result.rule}）。"
            if m == 3:
                note += "逐中心区分短键和长键，计算夹角。"
            elif m == 2:
                note += "统计全部键和中心处各近邻对夹角。"
            note += "圆点为均值，竖线连接最小值和最大值。"
        else:
            note = (f"{count} {c} centers per cell, periodic {n} neighbors ({result.rule}). "
                    "Dots show means, lines show ranges.")
        header = _header(rows)
        if rows[0].source.name.startswith("POSCAR"):
            header += "    /    POSCAR"
        fig.text(.065, 1-.365/height, header, va="center", weight="bold",
                 size=min(11, 480/len(header)), color="#008475")
        if page:
            fig.text(.935, 1-.365/height, page, va="center", ha="right", size=10, color=GRAY)
        fig.text(.065, 1-.945/height, title, va="center", weight="bold",
                 size=min(22, 900/len(title)), color=INK)
        fig.text(.065, .35/height, note, va="center", size=min(10.5, 695/len(note)), color=GRAY)

    for col, title in enumerate(titles):
        values = [v[col] for v in data]
        points = [x for vs in values for x in vs]
        low, high = min(points), max(points)
        deg = title.endswith("(°)")
        span = max(high-low, .05 if deg else .005)
        locator = MaxNLocator(9, steps=[1, 2, 2.5, 5, 10])
        ticks = locator.tick_values(low-.18*span, high+.29*span)
        limits = ticks[0], high+.33*span
        digits = 2 if deg else 3
        for g in range(groups):
            start = g*per
            chunk = rows[start:start+per]
            w = (width-(.15 if paper else .49))/m
            left = (.46 if paper else .97) + col*w
            bottom = height - (.34 if paper else 1.95) - h - g*step
            ax = fig.add_axes([left/width, bottom/height,
                               (w-(.51 if paper else .91))/width, h/height])
            ax.set(xlim=(-.61, len(chunk)-.39), ylim=limits)
            ax.set_title(title.strip(), size=min(9 if paper else 13, (165 if paper else 280)/len(title)), weight="bold",
                         pad=7 if paper else 10, color="black" if paper else INK)
            ax.set_yticks(ticks[ticks <= limits[1]])
            ax.set_ylim(limits)
            ax.ticklabel_format(axis="y", useOffset=False)
            ax.set_xticks(range(len(chunk)), labels[start:start+per])
            for label in ax.get_xticklabels():
                label.set_parse_math(False)
            if paper:
                ax.tick_params(direction="in", right=True, length=3, labelsize=7.5)
                ax.tick_params(axis="x", length=0)
                ax.spines[:].set_linewidth(1)
                gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
                ax.imshow(gradient, aspect="auto", extent=(*ax.get_xlim(), *limits), zorder=-1)
            else:
                ax.tick_params(length=0, labelsize=9, pad=5, colors=GRAY)
                ax.tick_params(axis="x", colors=INK)
                ax.spines[:].set_visible(False)
                ax.grid(axis="y", color="#DCE5EA", lw=.7)
                ax.set_axisbelow(True)
            for i, r in enumerate(chunk):
                vs = values[start+i]
                if not vs:
                    ax.text(i, sum(limits)/2, "—", ha="center")
                    continue
                color = COLORS.get(r.name, f"C{(start+i)%10}")
                ax.vlines(i, min(vs), max(vs), color=color, lw=1.5 if paper else 3)
                mean = np.mean(vs)
                ax.plot(i, mean, "o", ms=5 if paper else 8, color=color,
                        mec="white", mew=.7 if paper else 1, zorder=3)
                label = f"{mean:.{digits}f}"
                ax.annotate(label, (i, max(vs)), xytext=(0, 5 if paper else 8),
                            textcoords="offset points", va="bottom", ha="center",
                            size=min(7.5 if paper else 10, (46 if paper else 63)/len(label)),
                            color="black" if paper else color,
                            weight="bold")
    return fig
