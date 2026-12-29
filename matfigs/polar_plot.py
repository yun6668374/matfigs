"""Relative polarization versus the actual distortion coordinates."""
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from .band_plot import available_fonts

GREEN, INK, GRAY = "#00796F", "#172E42", "#496073"


def figure(p, paper, cn, label=None):
    x, y, r = p.x, p.y, p.ref
    axis = "[" + " ".join(map(str, p.axis)) + "]"
    fig = Figure(figsize=(85/25.4, 67/25.4) if paper else (13.2, 7.68), dpi=300)
    ax = fig.add_axes([.21, .2, .75, .73] if paper else [.14, .222, .805, .49])
    span = np.ptp(y) or 1.
    ax.set_xlim(x.min()-.045*np.ptp(x), x.max()+.045*np.ptp(x))
    ax.set_ylim(y.min()-.15*span, y.max()+.15*span)
    ax.xaxis.set_major_locator(MaxNLocator(6 if paper else 11, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(6, steps=[1, 2, 2.5, 5, 10]))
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

        text(.065, .935, label or ("Berry 相位极化" if cn else "Berry-phase polarization"),
             14, GREEN, True)
        text(.94, .935, axis, 13, GRAY, align="right")
        text(.065, .838, "自发极化随铁电畸变的变化" if cn else
             "Polarization along the distortion path", 25, INK, True)
        note = (f"以 {x[r]:g}% 结构为零点，沿晶轴 {axis} 追踪连续极化分支。" if cn else
                f"Reference {x[r]:g}%   ·   Continuous branch along {axis}   ·   ")
        if r != len(x)-1:
            note += (f"在 {x[-1]:g}% 处相对极化强度为 " if cn else f"ΔP at {x[-1]:g}% = ")
            note += f"{y[-1]:.4g} μC/cm²"
        text(.065, .056, note, 12, GRAY)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#BCCBD3")
        ax.tick_params(length=0, pad=6, labelsize=14, colors=GRAY)
        ax.grid(axis="y", color="#DCE4E8", lw=.75)
        ax.set_axisbelow(True)
        for i in sorted({0, r, len(x)-1}):
            if i == r and i not in (0, len(x)-1) and min(x[i]-x[0], x[-1]-x[i]) < .14*np.ptp(x):
                continue
            above = y[i] <= 0
            value = "0" if y[i] == 0 else (f"{y[i]:+.2f}" if .01 <= abs(y[i]) < 1e4
                                           else f"{y[i]:+.3g}").replace("-", "−")
            ax.annotate(value, (x[i], y[i]), xytext=(0, 20 if above else -20),
                        textcoords="offset points", va="center", color=GREEN, weight="bold",
                        ha="left" if i == 0 else "right" if i == len(x)-1 else "center", size=14)
    ax.axvline(x[r], color="black" if paper else "#B2C4CE", lw=.6 if paper else 1,
               ls=(0, (3, 3)))
    ax.axhline(0, color="black" if paper else "#9CAEBA", lw=.6 if paper else 1.1)
    ax.plot(x, y, "-o", color=GREEN, lw=1.3 if paper else 2.5, mec="white",
            mew=.5 if paper else 1, ms=min(4 if paper else 8.5, max(1, (150 if paper else 600)/len(x))))
    opts = dict(fontsize=9 if paper else 15, color="black" if paper else INK,
                labelpad=4 if paper else 10)
    ax.set_xlabel("铁电畸变程度（%）" if cn else "Distortion (%)", **opts)
    ax.set_ylabel("沿极化轴的相对极化强度（μC/cm²）" if cn else
                  f"ΔP along {axis} (μC/cm²)", **opts)
    return fig


def render(p, output, style, label=None):
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("缺少中文字体，PPT 使用英文", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else
                         (cjk or "DejaVu Sans"), "pdf.fonttype": 42}):
        fig = figure(p, paper, not paper and bool(cjk), label)
        with output.open("xb") as stream:
            fig.savefig(stream, format=output.suffix[1:].lower(), dpi=300)
