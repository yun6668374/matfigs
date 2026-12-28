"""Independent ionic histories, normalized by reduced formula units."""
from dataclasses import dataclass
import math
import textwrap
import unicodedata

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np

from .combo import _incar
from .conv import read_conv
from .mag import Run, SOURCES, _composition, _file, _open, _outcar, _xml
from .mag_plot import COLORS, GRAY, INK, _header


@dataclass
class Trace:
    run: Run
    field: str
    steps: list
    energy: list

    @property
    def relative(self):
        return (np.asarray(self.energy) - self.energy[-1]) * 1000 / self.run.units


def read_trace(name, path, field=None, source=None):
    for kind in ([source] if source else SOURCES):
        p = _file(path, kind)
        if p:
            break
    else:
        raise ValueError("缺 " + (source or "OUTCAR、vasprun.xml 或 OSZICAR"))
    r = Run(name, path, p, params=_incar(path))
    if kind == "OSZICAR":
        curve = read_conv(p, "ionic", field)
        if curve.incomplete:
            raise ValueError("OSZICAR 末步不完整，请核实离子汇总")
        r.notes.extend(curve.notes)
        r.notes.append("OSZICAR 精度有限，无法独立确认收敛")
        steps, energy, field = curve.steps, curve.energy, curve.field
    else:
        history = []
        with _open(p) as stream:
            reader = _outcar if kind == "OUTCAR" else _xml
            reader(r, stream, history=history)
        if not history:
            raise ValueError(f"{kind} 缺离子步汇总，请核实来源或用 --energy-source 指定")
        start = max((i for i in range(1, len(history))
                     if history[i][0] <= history[i-1][0]), default=0)
        if start:
            r.notes.append("步号重置，仅使用末段")
        rows = history[start:]
        if not field:
            field = "E0"
            if any(d.get("E0") is None for _, d in rows) and all(d.get("F") is not None for _, d in rows):
                field = "F"
                r.notes.append("E0 不完整，整段使用 F")
        if rows[-1][1].get(field) is None:
            raise ValueError(f"{kind} 缺末步 {field}")
        steps, energy = map(list, zip(*[(i, d[field]) for i, d in rows if d.get(field) is not None]))
        if len(rows) != len(steps):
            r.notes.append(f"{len(rows)-len(steps)} 步缺 {field}，已略去")
        if any(b-a > 1 for a, b in zip(steps, steps[1:])):
            r.notes.append("步号跳跃处断线")
    _composition(r, by_site=True)
    totals = {}
    for el, n in zip(r.elements, r.counts):
        totals[el] = totals.get(el, 0) + n
    if len(totals) != len(r.elements):
        for key in ("LDAUU", "LDAUJ", "LDAUL"):
            r.params.pop(key, None)
    r.elements, r.counts = list(totals), list(totals.values())
    return Trace(r, field, steps, energy)


def traces(runs, field=None, source=None):
    result = []
    errors = []
    for name, path in runs.items():
        try:
            t = read_trace(name, path, field, source)
        except (ValueError, OSError, IndexError, EOFError) as exc:
            errors.append(f"{name} ({path}) {exc}")
            continue
        result.append(t)
        r = t.run
        print(f"{name} {r.source} {t.field} {r.units} f.u./cell {len(t.steps)} 步 "
              f"末步 {t.steps[-1]} = {t.energy[-1]:.12g} eV")
        print("step:meV/f.u.", " ".join(f"{i}:{v:.10g}" for i, v in zip(t.steps, t.relative)))
        print("；".join(r.notes + (["结构收敛"] if r.relaxed else [])))
    if errors:
        raise ValueError("\n".join(errors) + "\n可用 --case 单独选择有效目录")
    if len({t.field for t in result}) > 1:
        raise ValueError("各构型 E0 / F 不一致，请用 --field 选择共同字段")
    return result


def _series(ax, t, paper, color):
    x, y = np.asarray(t.steps), t.relative
    gaps = np.flatnonzero(np.diff(x) > 1) + 1
    dense = len(x) > 55
    ax.plot(np.insert(x.astype(float), gaps, np.nan), np.insert(y, gaps, np.nan),
            color=color, lw=.9 if paper else 1.8, marker="o", mew=0,
            ms=(3 if paper else 5.5) * (.38 if dense else 1))
    extent = int(x[-1]-x[0])
    stride = max(1, math.ceil(extent / 5))
    if extent > 30:
        stride = int(MaxNLocator(5, integer=True).tick_values(0, extent)[1])
    ticks = list(range(int(x[0]), int(x[-1])+1, stride))
    if stride > 1 and ticks[-1] != x[-1]:
        if x[-1]-ticks[-1] < .6*stride:
            ticks.pop()
        ticks.append(x[-1])
    ax.set_xticks(ticks)
    pad = extent*.05 or .5
    ax.set_xlim(x[0]-pad, x[-1]+pad)
    span = np.ptp(y) or 1.
    ax.set_ylim(y.min()-.1*span, y.max()+.09*span)
    scale = 10**math.floor(math.log10(span / 5))
    interval = next(v*scale for v in (1, 2, 2.5, 5, 10) if v*scale >= span/5)
    ax.yaxis.set_major_locator(MultipleLocator(interval))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useOffset=False)
    ax.yaxis.get_offset_text().set_size(7 if paper else 9)
    if paper:
        ax.tick_params(direction="in", right=True, top=True, length=3, labelsize=8)
        ax.spines[:].set_linewidth(1)
        grad = np.linspace([255, 245, 138], [255, 255, 246], 256)[:, None, :]/255
        ax.imshow(grad, extent=(*ax.get_xlim(), *ax.get_ylim()), origin="lower", aspect="auto")
    else:
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#DDE6EE")
        ax.tick_params(length=0, labelsize=10, colors=GRAY)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DDE6EE", lw=.8)


def figure(rows, paper, cn, page=None):
    count = len(rows)
    cols = 1 if count == 1 or (count <= 3 and max(len(t.steps) for t in rows) > 80) else 2
    nrows = math.ceil(count/cols)
    width = ((85 if cols == 1 else 180)/25.4 if paper else 11)
    names = [textwrap.fill(t.run.name, 10 if any(unicodedata.east_asian_width(c) in "WF"
                                                for c in t.run.name) else (14 if paper else 16)) for t in rows]
    extra = max(s.count("\n") for s in names) * (.21 if paper else .31)
    h = (1.85 if paper else 1.65) if cols == 2 else (1.95 if paper else 2.65)
    gap = (.74 if paper else .975) + extra
    top = (.53 if paper else 2.10) + extra
    bottom = .52 if paper else 1.125
    height = top + nrows*h + (nrows-1)*gap + bottom
    fig = Figure(figsize=(width, height))
    left = (.65 if paper else 1.10)
    right = .14 if paper else .66
    gutter = .62 if paper else .88
    w = (width-left-right-gutter*(cols-1))/cols
    field = rows[0].field
    if not paper:
        runs = [t.run for t in rows]
        header = "Ionic relaxation"
        if all(r.formula == runs[0].formula for r in runs):
            try:
                header = _header(runs)
            except (ValueError, KeyError, TypeError):
                header = "Ionic relaxation"
            if len(header) > 80:
                header = "Ionic relaxation"
        fig.text(.065, 1-.42/height, header, va="center", size=11, weight="bold", color="#008475")
        if page:
            fig.text(.935, 1-.42/height, page, ha="right", va="center", size=10, color=GRAY)
        title = "结构优化过程中的能量变化" if cn else "Energy during structural relaxation"
        fig.text(.065, 1-1.12/height, title, va="center", weight="bold", size=22, color=INK)
        note = (f"各构型以自身末步 {field} 为零点，单位为 meV/f.u.。各面板纵轴独立，归零不代表已收敛。"
                if cn else f"Each panel uses its own final {field} and vertical scale. Zero does not imply convergence.")
        fig.text(.065, .38/height, note, va="center", color=GRAY, size=10.5)
    mid = (left + width-right)/2/width
    fig.text(mid, (.13 if paper else .72)/height, "离子步" if cn else "Ionic step",
             ha="center", va="center", size=10 if paper else 12, color="black" if paper else INK,
             weight="bold" if paper else "normal")
    ylabel = "相对末步能量" if cn else (("E₀ − final E₀" if field == "E0" else "F − final F") if paper else "Energy relative to final step")
    fig.text((.12 if paper else .27)/width, (height-top+bottom)/2/height,
             ylabel+" (meV/f.u.)", rotation=90, ha="center", va="center",
             size=9 if paper else 12, weight="bold" if paper else "normal", color="black" if paper else INK)
    for i, (t, name) in enumerate(zip(rows, names)):
        row, col = divmod(i, cols)
        last = cols == 2 and count % 2 and i == count-1
        x = left+col*(w+gutter)
        y = height-top-h-row*(h+gap)
        ax = fig.add_axes([x/width, y/height, (width-right-left if last else w)/width, h/height])
        color = COLORS.get(t.run.name, mpl.colormaps["tab10"](i % 10))
        _series(ax, t, paper, color)
        n = len(t.steps)
        label = f"{n} 个离子步" if cn else f"{n} step" + ("s" if n != 1 else "")
        pos = 1 + (.13 if paper else .12)/h
        if 0 < np.ptp(t.relative) < .01 or np.ptp(t.relative) >= 1e4:
            pos += .09/h
        prefix = f"({chr(97+i) if i < 26 else i+1})  " if paper and count > 1 else ""
        ax.text(0, pos, prefix+name, transform=ax.transAxes, va="bottom", parse_math=False,
                size=11 if paper else 14, weight="bold", color="black" if paper else color)
        ax.text(1, pos, label, transform=ax.transAxes, va="bottom", ha="right",
                size=8 if paper else 10.5, color="black" if paper else GRAY)
    return fig
