"""Read one OSZICAR history without joining independent step sequences."""
from dataclasses import dataclass
from pathlib import Path
import gzip
import math
import re
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from .band_plot import available_fonts


_ELECTRON = re.compile(r"^\s*([A-Za-z][\w.+-]*)\s*:\s*(\d+)\s+(.*)")
_ION = re.compile(r"^\s*(\d+)\s+(?=(?:T|E0?|F|ML)\s*=|ML\s+)")
_FIELD = re.compile(r"\b(F|E0)\s*=\s*(\S+)")


def number(token):
    try:
        value = float(token.upper().replace("D", "E"))
        if math.isfinite(value):
            return value
    except ValueError:
        pass
    return None


@dataclass
class Curve:
    source: Path
    field: str
    steps: list
    energy: list
    relative: np.ndarray
    segment: int
    count: int
    notes: list
    summary: dict
    incomplete: bool


def read_conv(source, mode="auto", field=None, segment=None):
    path = Path(source)
    if path.is_dir():
        path /= "OSZICAR"
    ions, cycles, notes = [], [], []
    summaries = {}
    active = None
    interrupted = False
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", errors="replace") as stream:
        for line_no, line in enumerate(stream, 1):
            match = _ELECTRON.match(line)
            if match:
                step = int(match[2])
                if active is None or step <= active[-1][0]:
                    if active is not None:
                        interrupted = True
                    active = []
                    cycles.append(active)
                tokens = match[3].split()
                value = number(tokens[0]) if tokens else None
                active.append((step, {"E": value}))
                if value is None:
                    notes.append(f"第 {line_no} 行电子 E 无效")
                continue
            match = _ION.match(line)
            if match:
                step = int(match[1])
                if not ions or interrupted or step <= ions[-1][-1][0]:
                    ions.append([])
                fields = {k: number(v) for k, v in _FIELD.findall(line)}
                ions[-1].append((step, fields))
                if active:
                    summaries[len(cycles)] = fields
                active = None
                interrupted = False
            elif re.match(r"^\s*[A-Za-z][\w.+-]*\s*:\s*\d+\s*$", line):
                notes.append(f"第 {line_no} 行电子步缺 E")
                interrupted = True

    if mode == "auto":
        if field:
            mode = "electronic" if field == "E" else "ionic"
        else:
            single = ions and len(ions[-1]) == 1 and summaries.get(len(cycles)) is ions[-1][-1][1]
            has_e = cycles and any(d["E"] is not None for _, d in cycles[-1])
            has_ion = ions and any(v is not None for _, d in ions[-1] for v in d.values())
            mode = "electronic" if has_e and (not has_ion or single or active) else "ionic"
            if active and not has_e:
                notes.append("末轮无有效 E，显示离子汇总")
    electronic = mode == "electronic"
    groups = cycles if electronic else ions
    if not groups:
        raise ValueError("OSZICAR 未找到" + ("电子步 E" if electronic else "离子汇总 F / E0"))
    index = len(groups) if segment is None else segment
    if not 1 <= index <= len(groups):
        raise ValueError(f"--segment 需为 1 到 {len(groups)}")
    rows = groups[index-1]
    if not field:
        field = "E" if electronic else "E0"
        if not electronic and (not any(d.get("E0") is not None for _, d in rows)
                               or (rows[-1][1].get("E0") is None and
                                   all(d.get("F") is not None for _, d in rows))):
            field = "F"
            notes.append("本段 E0 缺失或末步无效，整段使用 F")
    if electronic != (field == "E"):
        raise ValueError("电子步仅用 E，离子步请选择 E0 或 F")
    valid = [(i, d[field]) for i, d in rows if d.get(field) is not None]
    if not valid:
        raise ValueError(f"第 {index} 段没有有效 {field}，请核对字段或指定其他 --segment")
    steps, energy = map(list, zip(*valid))
    if len(valid) != len(rows):
        notes.append(f"{len(rows)-len(valid)} 步缺有效 {field}，已略去")
    if any(b-a > 1 for a, b in zip(steps, steps[1:])):
        notes.append("步号跳跃处断线")
    if active or interrupted:
        notes.append("末尾电子记录无对应离子汇总，不能确认计算完成")
    if len(groups) > 1:
        notes.append(f"仅绘制第 {index}/{len(groups)} 段，未拼接")
    incomplete = (electronic and index not in summaries) or steps[-1] != rows[-1][0] or (index == len(groups) and bool(active or interrupted))
    summary = summaries.get(index, {}) if electronic else rows[-1][1]
    relative = (np.asarray(energy) - energy[-1]) * (1 if electronic else 1000)
    return Curve(path, field, steps, energy, relative, index, len(groups), notes,
                 summary, incomplete)


def draw_series(ax, x, y, paper, small=False):
    width = .9 if paper else 1.8
    size = 3 if paper else 5.5
    if small:
        width *= .8
        size *= .75
    gaps = np.flatnonzero(np.diff(x) > 1) + 1
    if len(gaps):
        x = np.insert(x.astype(float), gaps, np.nan)
        y = np.insert(y, gaps, np.nan)
    ax.plot(x, y, "-o", color="#184C87" if paper else "#008475",
            lw=width, ms=min(size, max(1, 220/len(x))), markeredgewidth=0)
    ax.margins(x=.045, y=.15 if small else .12)
    if len(x) == 1:
        ax.set_xlim(x[0]-.5, x[0]+.5)
    ax.yaxis.set_major_locator(MaxNLocator(3 if small else 6))
    slots = max(2, (4 if paper else 7) * 3 // max(3, len(str(int(x[-1])))))
    if small:
        slots = min(slots, 3 if paper else 6)
    if np.ptp(y) == 0:
        ax.set_yticks([0])
    if x[-1]-x[0] <= slots:
        ax.set_xticks(np.arange(x[0], x[-1]+1))
    else:
        stride = math.ceil((x[-1]-x[0]) / slots)
        ticks = np.arange(x[0], x[-1]+1, stride)
        if x[-1]-ticks[-1] >= .7*stride:
            ticks = np.append(ticks, x[-1])
        else:
            ticks[-1] = x[-1]
        ax.set_xticks(ticks)
    ax.tick_params(labelsize=(7 if paper else 10.5) - int(small))
    if paper:
        ax.tick_params(direction="in", top=not small, right=not small, length=2 if small else 3)
        for spine in ax.spines.values():
            spine.set_linewidth(1)
        if not small:
            gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
            ax.imshow(gradient, aspect="auto", extent=(*ax.get_xlim(), *ax.get_ylim()), zorder=-1)
    else:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors="#506579")
        ax.grid(axis="y", color="#DCE5EA", lw=.7)
        ax.set_axisbelow(True)


def figure(data, paper, cn):
    electronic = data.field == "E"
    field = r"$E_0$" if data.field == "E0" else data.field
    unit = "eV" if electronic else "meV"
    step = ("电子步" if electronic else "离子步") if cn else ("Electronic step" if electronic else "Ionic step")
    x, y = np.array(data.steps), data.relative
    fig = Figure(figsize=(85/25.4, 2.52) if paper else (11, 7.5))
    ax = fig.add_axes([.21, .20, .74, .66] if paper else [.155, .175, .78, .545])
    draw_series(ax, x, y, paper)
    ink = "black" if paper else "#182F46"
    label = dict(size=9.5 if paper else 12, color=ink, weight="bold" if paper else "normal")
    ax.set_xlabel(step, **label)
    ax.set_ylabel((f"相对末步能量（{unit}/胞）" if cn else f"Energy − last energy ({unit}/cell)"), **label)
    value = f"{data.energy[-1]:.12g}".replace("-", "−")
    end = ("末次可用" if cn else "Last available") if data.incomplete else ("末步" if cn else "Last")
    caption = f"{end} {field} = {value} eV"
    if paper:
        fig.text(.58, .915, caption, ha="center", size=8)
    else:
        fig.text(.065, .932, "VASP    /    OSZICAR", color="#008475", weight="bold", size=11)
        title = ("电子迭代中的能量变化" if electronic else "离子步的能量变化") if cn else step + " energy history"
        fig.text(.065, .825, title, weight="bold", color=ink, size=22)
        fig.text(.155, .757, caption, color="#008475", weight="bold", size=14)
        count = f"{len(x)} 个{step}" if cn else f"{len(x)} steps"
        fig.text(.935, .757, count, ha="right", color="#506579", size=10.5)
        note = ("以所示序列的最后一个有效能量为零点。能量变化不能判定力是否收敛。" if cn else
                "Zero refers to the last plotted energy. Energy changes alone do not establish force convergence.")
        fig.text(.065, .05, note, size=10.5, color="#506579")
    # Zoom only when the tail is compressed and the inset area is empty.
    if len(x) >= 9 and np.all(np.diff(x) == 1) and np.ptp(y) > 0:
        start = len(x) * 2 // 3
        tail = y[start:]
        right = y[x >= x[0]+.31*(x[-1]-x[0])]
        if 0 < np.ptp(tail) < .02*np.ptp(y) and right.max() < y.min()+.32*np.ptp(y):
            inset = ax.inset_axes([.53, .53, .42, .39])
            draw_series(inset, x[start:], tail, paper, True)
            inset.yaxis.get_offset_text().set_size(6 if paper else 9)
    return fig


def render_conv(data, output, style):
    dest = Path(output)
    fmt = dest.suffix[1:].lower()
    if fmt not in ("png", "pdf"):
        raise ValueError("请指定 PNG 或 PDF 输出文件")
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else (cjk or "DejaVu Sans"),
                         "pdf.fonttype": 42, "mathtext.fontset": "stix" if paper else "dejavusans"}):
        fig = figure(data, paper, not paper and bool(cjk))
        with dest.open("xb") as stream:
            fig.savefig(stream, format=fmt, dpi=300 if paper else 360)
