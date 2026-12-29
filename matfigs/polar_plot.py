"""Relative polarization versus the actual distortion coordinates."""
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from .band_plot import available_fonts

GREEN, INK, GRAY = "#00796F", "#172E42", "#496073"


def figure(p, paper, cn, label=None, energy=None):
    x, y, r = p.x, p.y, p.ref
    from .polar import GapPath
    gap = isinstance(p, GapPath)
    relation = energy is not None
    color = "#50729D" if relation else "#79539A" if gap else GREEN
    if relation:
        x, y = p.y, energy
    axis = p.sampling if gap else "[" + " ".join(map(str, p.axis)) + "]"
    fig = Figure(figsize=(85/25.4, 67/25.4) if paper else (13.2, 7.68), dpi=300)
    ax = fig.add_axes([.21, .2, .75, .73] if paper else [.14, .222, .805, .49])
    span = np.nanmax(y)-np.nanmin(y) or 1.
    margin = (.067 if relation else .045)*(np.ptp(x) or 1.)
    ax.set_xlim(x.min()-margin, x.max()+margin)
    ax.set_ylim(np.nanmin(y)-.14*span, np.nanmax(y)+.2*span)
    if not gap:
        ax.set_ylim(y.min()-.15*span, y.max()+.15*span)
    if relation and not paper:
        ax.set_ylim(y.min()-.075*span, y.max()+.2*span)
    ax.xaxis.set_major_locator(MaxNLocator(6 if paper else (9 if relation else 11), steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(10 if gap and not paper else 6, steps=[1, 2, 2.5, 5, 10]))
    if paper:
        grad = mpl.colors.LinearSegmentedColormap.from_list("panel", ["#FFFFF6", "#FFF58A"])
        ax.imshow(np.arange(256)[:, None], cmap=grad, aspect="auto", origin="upper",
                  extent=(*ax.get_xlim(), *ax.get_ylim()), interpolation="bicubic")
        ax.tick_params(direction="in", top=True, right=True, labelsize=8)
        for spine in ax.spines.values():
            spine.set_linewidth(1)
    else:
        def text(x0, y0, value, size, color, bold=False, align="left"):
            artist = fig.text(x0, y0, value, color=color, weight="bold" if bold else "normal",
                              fontsize=size, va="center", ha=align)
            artist.set_parse_math(False)
            artist.set_fontfamily([mpl.rcParams["font.family"][0], "DejaVu Sans"])

        text(.065, .935, label or ("EIGENVAL" if gap else None) or ("Berry 相位极化" if cn else "Berry-phase polarization"),
             14, GREEN, True)
        text(.94, .935, axis, 13, GRAY, align="right")
        title = ("自发极化随铁电畸变的变化" if cn else
             "Polarization along the distortion path")
        note = (f"以 {x[r]:g}% 结构为零点，沿晶轴 {axis} 追踪连续极化分支。" if cn else
                f"Reference {x[r]:g}%   ·   Continuous branch along {axis}   ·   ")
        if r != len(x)-1:
            note += (f"在 {x[-1]:g}% 处相对极化强度为 " if cn else f"ΔP at {x[-1]:g}% = ")
            note += f"{y[-1]:.4g} μC/cm²"
        if relation:
            title = "相对能量与极化强度的关系" if cn else "Relative energy versus polarization"
            zero = p.x[np.flatnonzero(y == 0)[0]]
            note = (f"固定晶格路径，按畸变顺序连接计算点。连续分支极化以 {p.x[r]:g}% 为参考，"
                    f"能量以 {zero:+g}% 结构为零点。" if cn else
                    f"Fixed cell   ·   Continuous ΔP from {p.x[r]:g}%   ·   Energy relative to {zero:+g}%")
        if gap:
            title = "畸变对带隙的影响" if cn else "Band gap along the distortion path"
            note = ("按各点占据取最低空态与最高占据态之差。" if cn else "Sampled gap from occupations. ")
            if np.all(y > 0):
                note += (f"{len(y)} 个结构均有隙。" if cn else "All samples gapped. ")
            if np.isnan(y).any():
                note += ("叉号表示部分占据，带隙未定。" if cn else "Crosses indicate uncertain gaps. ")
            elif r != len(y)-1:
                note += (f"末点相对参考态变化 {y[-1]-y[r]:+.3f} eV" if cn else
                         f"Final minus reference {y[-1]-y[r]:+.3f} eV")
        text(.065, .838, title, 25, INK, True)
        text(.065, .056, note, 12, GRAY)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#BCCBD3")
        ax.tick_params(length=0, pad=6, labelsize=14, colors=GRAY)
        ax.grid(axis="y", color="#DCE4E8", lw=.75)
        ax.set_axisbelow(True)
        placed = []
        for i in sorted({0, r, len(x)-1}):
            if not relation and i == r and i not in (0, len(x)-1) and min(x[i]-x[0], x[-1]-x[i]) < .14*np.ptp(x):
                continue
            if not np.isfinite(y[i]):
                continue
            above = y[i] <= 0
            value = "0" if y[i] == 0 else (f"{y[i]:+.2f}" if .01 <= abs(y[i]) < 1e4
                                           else f"{y[i]:+.3g}").replace("-", "−")
            if relation or gap:
                above = True
                value = f"{y[i]:.2f}" if i == r and not gap else f"{y[i]:.3f}"
                if abs(y[i]) >= 1e4 or (y[i] and float(value) == 0):
                    value = f"{y[i]:.3g}"
                if any(abs(x[i]-x[j]) < .15*(np.ptp(x) or 1.) and
                       abs(y[i]-y[j]) < .12*span for j in placed):
                    continue
                placed.append(i)
            align = "left" if i == 0 else "right" if i == len(x)-1 else "center"
            if relation:
                align = ("left" if x[i] == x.min() else
                         "right" if x[i] == x.max() else "center")
            if gap:
                align = "center"
            ax.annotate(value, (x[i], y[i]), xytext=(0, 25 if relation else 20 if gap else (20 if above else -20)),
                        textcoords="offset points", va="center", color=color, weight="bold",
                        ha=align, size=14)
    ax.axvline(x[r], color="black" if paper else "#B2C4CE", lw=.6 if paper else 1,
               ls=(0, (3, 3)))
    if not gap:
        ax.axhline(0, color="black" if paper else "#9CAEBA", lw=.6 if paper else 1.1)
    ax.plot(x, y, "-o", color=color, lw=1.3 if paper else 2.5, mec="white",
            mew=.5 if paper else 1, ms=min(4 if paper else 8.5, max(1, (150 if paper else 600)/len(x))))
    opts = dict(fontsize=9 if paper else 15, color="black" if paper else INK,
                labelpad=4 if paper else 10)
    ax.set_xlabel("铁电畸变程度（%）" if cn else "Distortion (%)", **opts)
    ax.set_ylabel("沿极化轴的相对极化强度（μC/cm²）" if cn else
                  f"ΔP along {axis} (μC/cm²)", **opts)
    if relation:
        ax.set_xlabel("沿极化轴的相对极化强度（μC/cm²）" if cn else
                      f"ΔP along {axis} (μC/cm²)", **opts)
        ax.set_ylabel("相对能量（meV/f.u.）" if cn else "ΔE (meV/f.u.)", **opts)
    if gap:
        ax.set_xlabel("畸变程度（%）" if cn else "Distortion (%)", **opts)
        ax.set_ylabel("带隙（eV）" if cn else "Band gap (eV)", **opts)
        unknown = x[np.isnan(y)]
        if len(unknown):
            ax.plot(unknown, [.035]*len(unknown), "x", transform=ax.get_xaxis_transform(),
                    color=GRAY, label="Undetermined" if not cn else "未定")
            if paper:
                ax.legend(fontsize=7)
    return fig


def render(p, output, style, label=None, energy=None):
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("缺少中文字体，PPT 使用英文", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else
                         (cjk or "DejaVu Sans"), "pdf.fonttype": 42}):
        fig = figure(p, paper, not paper and bool(cjk), label, energy)
        with output.open("xb") as stream:
            fig.savefig(stream, format=output.suffix[1:].lower(), dpi=300)
