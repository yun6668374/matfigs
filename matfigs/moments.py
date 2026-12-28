"""Final VASP site spin projections in OUTCAR ion order."""
from dataclasses import dataclass
import math
import re
import textwrap

from matplotlib.figure import Figure
from matplotlib.patches import FancyArrow, Rectangle

from .combo import _incar
from .mag import (Run, _composition, _file, _float, _open, _outcar, _signature,
                  _tokens, _true)
from .mag_plot import COLORS, GRAY, INK, _header


@dataclass
class Matrix:
    rows: list
    labels: list
    names: list
    values: list
    vector: bool


class Projection:
    """Keep only the last set of tables. Never splice separate steps."""
    def __init__(self):
        self.blocks = {}
        self.active = None
        self.settings = {}
        self.vector = False

    def feed(self, line):
        if "Iteration" in line and re.search(r"Iteration\s+\d+\s*\(", line):
            self.blocks.clear()
            self.active = None
        if "=" in line:
            for key, size in (("SAXIS", 3), ("LORBIT", 1)):
                m = re.search(rf"\b{key}\s*=\s*([^;!#]+)", line)
                if m:
                    self.settings[key] = " ".join(m[1].split()[:size])
        m = re.match(r"\s*magnetization\s*\(\s*([xyz])\s*\)", line, re.I)
        if m:
            axis = m[1].lower()
            self.vector |= axis != "x"
            if axis == "x" or axis in self.blocks:
                self.blocks.clear()
            self.active = self.blocks[axis] = []
        elif self.active is not None:
            cols = line.lower().split()
            if cols and (cols[0].isdigit() or "ion" in cols):
                self.active.append(cols)
            elif self.active and (not cols or cols[0] == "tot" or
                                  (cols[0].startswith("---") and len(self.active) > 1)):
                self.active = None

    def totals(self, axis, count):
        block = self.blocks.get(axis)
        if not block or "tot" not in block[0] or "ion" not in block[0]:
            raise ValueError(f"缺末步 magnetization ({axis}) 的 ion / tot 表，请检查 OUTCAR 和 LORBIT")
        header = block[0][block[0].index("ion"):]
        col = header.index("tot")
        values = {}
        for row in block[1:]:
            if len(row) != len(header) or not row[0].isdigit() or int(row[0]) in values:
                raise ValueError(f"末步 {axis} 列数异常或编号重复 {row}")
            values[int(row[0])] = _float(row[col])
        if values.keys() != set(range(1, count+1)):
            raise ValueError(f"末步 {axis} 位点应为 1–{count}，读到 {list(values)}")
        return values


def _selection(symbols, elements, sites):
    if sites is not None:
        ids = []
        for part in sites.split(","):
            first, sep, last = part.strip().partition("-")
            a, b = int(first), int(last if sep else first)
            if not 1 <= a <= b <= len(symbols):
                raise ValueError(f"位点 {part} 超出 1–{len(symbols)} 或倒序")
            ids.extend(range(a, b+1))
        if len(set(ids)) != len(ids):
            raise ValueError("位点重复")
        return ids
    wanted = set(symbols) if elements is None else {s.strip() for s in elements.split(",")}
    if wanted.difference(symbols):
        raise ValueError(f"未知元素 {wanted.difference(symbols)}，可选 {set(symbols)}")
    return [i for i, s in enumerate(symbols, 1) if s in wanted]


def _coordinates(r):
    path = _file(r.path, "POSCAR")
    if path:
        with _open(path) as stream:
            lines = [stream.readline() for _ in range(6)]
            if not lines[-1].split()[0].isdigit():
                stream.readline()
            mode = stream.readline().strip().lower()
            if mode.startswith("s"):
                mode = stream.readline().strip().lower()
            if mode.startswith("d"):
                coords = [tuple(map(_float, stream.readline().split()[:3])) for _ in range(sum(r.counts))]
                if all(len(v) == 3 for v in coords):
                    return coords


def _read_projection(name, path):
    source = _file(path, "OUTCAR")
    if not source:
        raise ValueError("缺 OUTCAR 或 OUTCAR.gz，不能从总磁矩推算逐位点投影")
    r = Run(name, path, source, params=_incar(path))
    proj = Projection()
    with _open(source) as stream:
        _outcar(r, stream, proj)
    _composition(r, by_site=True)
    for key, val in proj.settings.items():
        if key in r.params and list(map(_float, _tokens(r.params[key]))) != list(map(_float, _tokens(val))):
            raise ValueError(f"{key} 冲突，INCAR {r.params[key]} / OUTCAR {val}")
        r.params[key] = val
    vector = (any(_true(r.params.get(key, "F")) for key in ("LSORBIT", "LNONCOLLINEAR"))
              or proj.vector)
    axes = "xyz" if vector else "x"
    values = {a: proj.totals(a, sum(r.counts)) for a in axes}
    init = _tokens(r.params.get("MAGMOM", ""))
    if len(init) == len(axes)*sum(r.counts):
        changes = []
        for i in range(1, sum(r.counts)+1):
            for j, a in enumerate(axes):
                start = _float(init[(i-1)*len(axes)+j])
                if start and start*values[a][i] <= 0:
                    changes.append(f"{i}{a}")
        r.notes.append("初始非零分量翻转或归零 " + ",".join(changes) if changes else "初始非零分量符号保持")
    else:
        r.notes.append("缺匹配的 MAGMOM，无法核对初始方向")
    # Keep separate potential and Hubbard channels for repeated species.
    if _true(r.params.get("LDAU", "F")) and "LDAUU" not in r.params:
        r.notes.append("缺 LDAUU，请核实 U 值")
    fields = _signature(r, allow_missing_u=True)
    if r.potentials:
        fields["TITEL"] = tuple(r.potentials)
    for key in ("LDAUL", "LDAUU", "LDAUJ"):
        if key in fields:
            fields[key] = tuple(map(_float, _tokens(r.params[key])))
    fields["分量"] = axes
    if vector:
        axis = tuple(map(_float, r.params.get("SAXIS", "0 0 1").split()))
        if len(axis) != 3 or not math.hypot(*axis):
            raise ValueError(f"SAXIS 无效 {axis}")
        fields["SAXIS"] = tuple(round(x/math.hypot(*axis), 9) for x in axis)
        if "SAXIS" not in r.params:
            r.notes.append("未见 SAXIS，按默认 0 0 1，请核实")
    if "LORBIT" in r.params:
        fields["LORBIT"] = int(r.params["LORBIT"])
    for k in ("GGA", "LORBIT", "TITEL"):
        if k not in fields and not (k == "GGA" and "XC" in fields):
            r.notes.append(f"未见 {k}，请核实")
    return r, values, fields


def read_moments(runs, elements=None, sites=None, component=None, reader=_read_projection):
    rows, names, data, errors = [], [], [], []
    known = {}
    for name, path in runs.items():
        try:
            r, values, fields = reader(name, path)
            symbols = [s for s, n in zip(r.elements, r.counts) for _ in range(n)]
            fields["位点顺序"] = tuple(symbols)
            coords = _coordinates(r)
            if not rows:
                first = coords
                ids = _selection(symbols, elements, sites)
                labels = [f"{symbols[i-1]} {i}" for i in ids]
            elif first is None or coords is None:
                r.notes.append("按全局编号对齐，缺 Direct 初始坐标，请确认同元素位点顺序")
            elif len(coords) == len(first) and coords != first:
                lookup = {p: i+1 for i, p in enumerate(first)}
                for i, point in enumerate(coords):
                    if point != first[i] and point in lookup:
                        raise ValueError(f"POSCAR 位点 {i+1} 对应首组 {lookup[point]}，请核对原子顺序")
                r.notes.append("初始坐标不同，按全局编号对齐，请确认位点对应")
            for key, value in fields.items():
                if key in ("EDIFF", "EDIFFG", "ISIF", "KSPACING", "ENCUT", "SIGMA", "ISMEAR"):
                    if key in known and known[key] != value:
                        r.notes.append(f"{key} 不同，请核实")
                elif key in known and known[key] != value:
                    raise ValueError(f"{key} 不同 {known[key]} / {value}")
                known[key] = value
            if component and component not in values:
                raise ValueError(f"缺分量 {component}，已有 {list(values)}")
            vector = len(values) > 1
            print(name, r.source, "末步 tot (μB)", *r.notes)
            print({k: fields[k] for k in ("GGA", "METAGGA", "LDAUU", "LDAUJ", "TITEL",
                                           "LORBIT", "SAXIS") if k in fields})
            for a in component or values:
                names.append(f"{name} · {a}" if vector else name)
                data.append([values[a][i] for i in ids])
                print(a, *[f"{s}={v:+.12g}" for s, v in zip(labels, data[-1])])
            rows.append(r)
        except (ValueError, IndexError, EOFError, OSError) as exc:
            errors.append(f"{name} {path}  {exc}")
    if errors:
        raise ValueError("\n".join(errors))
    return Matrix(rows, labels, names, data, vector)


def _number(v):
    if not v:
        return "0.000"
    fmt = "+.3f" if .0005 <= abs(v) < 100 else "+.2g"
    return format(v, fmt).replace("-", "−")


def moment_figure(matrix, paper, cn, page=None):
    n = len(matrix.labels)
    names = [textwrap.fill(s, 12, break_on_hyphens=False) for s in matrix.names]
    lines = 1 + max(s.count("\n") for s in names)
    longest = max(len(line) for s in names for line in s.splitlines())
    digits = max(len(_number(x)) for row in matrix.values for x in row)
    if paper:
        width = (85 if n <= 4 and longest <= 6 and digits <= 6 else 180)/25.4
        left, right = max(.61, longest*.104+.09), .055
        per = min(n, max(1, int((width-left-right)/(.66 if digits <= 6 else .96))))
        top, bottom, header, gap = .02, .05, .28, .016
        pitch = .286 + (lines-1)*.14
        font, size = 8, 8
    else:
        width = 11
        left, right = max(1.911, longest*.179+.39), .728
        per = min(n, 4 if digits <= 7 else 3)
        top, bottom, header, gap = 1.38, .896, .548, .072
        pitch = .894 + (lines-1)*.26
        font, size = 12, 16
    bands = math.ceil(n/per)
    per = math.ceil(n/bands)
    cell = min((width-left-right)/per, .98 if paper else 2.65)
    left += (width-left-right-per*cell)/2
    panel = header + pitch*len(names)
    height = round(top + bands*panel + bottom, 6)
    fig = Figure(figsize=(width, height))
    trans = fig.dpi_scale_trans

    def label(x, y, s, pt=font, color="black" if paper else INK, align="center", bold=True):
        fig.text(x, height-y, s, transform=trans, va="center", ha=align, fontsize=pt,
                 color=color, weight="bold" if bold else "normal", parse_math=s.startswith("$\\mu"))

    if not paper:
        heading = (_header(matrix.rows) if len(set(matrix.rows[0].elements)) == len(matrix.rows[0].elements)
                   and all("LDAUU" in r.params or not _true(r.params.get("LDAU", "F")) for r in matrix.rows)
                   else " / ".join(matrix.rows[0].elements))
        fig.text(.065, 1-.365/height, heading, va="center", weight="bold",
                 size=min(11, 680/len(heading)), color="#008475")
        if page:
            label(10.285, .365, page, 10, GRAY, "right", False)
        species = {s.split()[0] for s in matrix.labels}
        count = "一二三四五六七八九"[n-1] if n < 10 else str(n)
        el = f" {next(iter(species))} " if len(species) == 1 else ""
        title = f"{count}个{el}位点的局域磁矩" if cn else "Local magnetic moments"
        label(.69, .945, title, 22, INK, "left")
        if matrix.vector:
            note = ("列号为原子编号。末步投影 tot 按自旋基底分量列出，箭头表示各分量的正负。" if cn else
                    "Ion indices. Final tot projections in the spinor basis. Arrows show component signs.")
        else:
            note = ("列号对应 POSCAR 中的原子编号。数值取自末步 magnetization (x) 的 tot 列，正负号表示相对自旋方向。" if cn else
                    "Ion indices. Final magnetization (x), tot column. Signs indicate relative spin direction.")
        label(.715, height-.35, note, 10.5, GRAY, "left", False)

    for band in range(bands):
        y0 = top + panel*band + header
        start = band*per
        block = matrix.labels[start:start+per]
        yhead = y0 - header*.46
        if paper:
            label(left-.08, yhead, r"$\mu_{\rm B}$", 8, align="right", bold=False)
        else:
            label(left+len(block)*cell-.083, yhead, r"$\mu_{\rm B}$", 11, GRAY, "right", False)
        for j, s in enumerate(block):
            label(left+(j+.5)*cell-(.008 if paper else .0415), yhead, s)
        for i, name in enumerate(names):
            y = y0 + (i+.5)*pitch-gap/2
            color = "black" if paper else COLORS.get(matrix.names[i].split(" · ")[0], INK)
            label(left-(.08 if paper else .25), y, name, font, color, "right")
            for j, v in enumerate(matrix.values[i][start:start+per]):
                x = left+j*cell
                w = cell-(.016 if paper else .083)
                h = pitch-gap
                bg, fg = (("#F7EBE9", "#BC4936") if v > 0 else
                          ("#E7EFF6", "#236CAA") if v < 0 else ("#F1F3F5", GRAY))
                fig.patches.append(Rectangle((x, height-y-h/2), w, h, transform=trans,
                                         facecolor=bg, edgecolor="black" if paper else "none",
                                         linewidth=.45, zorder=0))
                if v:
                    length = math.copysign(.14 if paper else .39, v)
                    fig.patches.append(FancyArrow(x+w*(.135 if paper else .214), height-y-length/2,
                                              0, length, width=abs(length)*.13,
                                              head_width=abs(length)*.57, head_length=abs(length)*.34,
                                              length_includes_head=True, transform=trans,
                                              facecolor=fg, edgecolor="none"))
                label(x+w*(.57 if paper else .56), y, _number(v),
                      min(size, w*72*.94/len(_number(v))), fg)
    return fig
