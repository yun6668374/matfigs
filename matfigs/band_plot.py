"""Render one style per call using the path band edges."""
from pathlib import Path
import re

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.font_manager import fontManager
import numpy as np


def _label(label):
    def symbol(token):
        if token in ("G", "Gamma", "Γ"):
            return r"\Gamma"
        return re.sub(r"(\d+)$", r"_{\1}", token)
    return "$" + "|".join(map(symbol, label.split("|"))) + "$"


def _bands(ax, data, limits, width, paper=False, full=False):
    ax.set(xlim=(0, data.x[-1]), ylim=limits)
    ax.set_xticks(data.ticks, [_label(s) for s in data.labels])
    for x, label in zip(data.ticks[1:], data.labels[1:]):
        if paper:
            ax.axvline(x, color="#888888", ls="--", lw=.5)
        else:
            cut = "|" in label
            ax.axvline(x, color="#555555" if cut else "#B3B3B3", lw=1 if cut else .7)
    if full:
        handles = []
        colors = ("black", "#AD2020") if paper else ("#1F77B4", "#D62728")
        for i, spin in enumerate(data.relative):
            for seg in data.segments:
                lines = ax.plot(data.x[seg], spin[seg], zorder=2.2 + i*.1,
                                color=colors[i],
                                lw=width * (.9 if i else 1), alpha=.9 if i else 1,
                                ls=(0, (3.7, 1.7)) if i else "-")
            handles.append(lines[0])
        labels = ("Spin up", "Spin down") if paper else ("自旋向上", "自旋向下")
        ax.legend(handles, labels, loc="center right", bbox_to_anchor=(.98 if paper else .988, .34),
                  frameon=paper, facecolor="#FFF9AE", edgecolor="none", framealpha=.95,
                  fontsize=7.5 if paper else 9.5, handlelength=1.9)
        return
    spins = data.relative[:1] if data.splitting < 1e-4 else data.relative
    for seg in data.segments:
        for i, spin in enumerate(spins):
            ax.plot(data.x[seg], spin[seg], color="black" if paper else "#2B6CB0",
                    lw=width, ls="--" if i else "-", zorder=2.2)


def _gap(ax, data, paper=False):
    xv, xc = data.x[[data.iv, data.ic]]
    gap = data.gap
    x = xc if paper else xc + data.x[-1] * .0055
    if paper:
        pad = .035 * data.x[-1]
        ax.hlines([0, gap], min(xv, xc)-pad, max(xv, xc)+pad,
                  color="red", ls=(0, (3, 2)), lw=.8, zorder=4)
    ax.annotate("", (x, gap), (x, 0), arrowprops=dict(
        arrowstyle="<->", color="red" if paper else "#444444",
        lw=.85 if paper else 1, shrinkA=1 if paper else 2.5,
        shrinkB=1 if paper else 2.5, mutation_scale=8 if paper else 9))
    box = None
    if paper:
        low, high = ax.get_ylim()
        fraction = (high - gap/2) / (high - low)
        box = dict(facecolor=(1, 1-10*fraction/255, (246-108*fraction)/255),
                   edgecolor="none", pad=.4)
    ax.annotate(f"$E_g$ = {gap:.2f} eV", (x, gap/2), xytext=(3 if paper else 1, 0),
                bbox=box,
                textcoords="offset points", va="center", fontsize=8 if paper else 10,
                color="black" if paper else "#222222")


def _title(data):
    title = data.system.removesuffix(" bands")
    parts = title.split()
    if len(parts) == 3:
        formula = re.sub(r"(\d+)", r"$_{\1}$", parts[0])
        title = f"{formula} ({parts[1]}, {parts[2]})"
    return title


def _full_limits(data):
    low, high = data.energy_range
    return np.floor(low)-1, np.ceil(high)+1


def _full_ppt(data):
    fig = Figure(figsize=(2306/300, 1509/300), dpi=300)
    fig.text(.485, 1-60/1509, _title(data) + " 全部能带（自旋极化）",
             ha="center", va="center", size=13)
    ax = fig.add_axes([197/2306, 234/1509, 2064/2306, 1072/1509])
    low, _ = data.energy_range
    deep = "（含深能级）" if low < -10 else ""
    ax.set_title(f"全部 {len(data.spin_max)} 条能带{deep}", loc="left", size=12.5, pad=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter("{x:g}")
    ax.grid(axis="y", color="#EAEAEA", lw=.5)
    ax.axhline(0, color="#888888", lw=.85, dashes=(4, 3.2))
    ax.set_ylabel(r"$E-E_{\mathrm{VBM}}$ (eV)", size=12, labelpad=1)
    ax.tick_params(axis="x", labelsize=12)
    ax.set_xlabel("波矢路径", size=12)
    _bands(ax, data, _full_limits(data), 1, full=True)
    peaks = np.flatnonzero(data.spin_max >= 1e-4)
    if 0 < len(peaks) <= 2:
        indices = "、".join(str(i+1) for i in peaks)
        values = "、".join(f"{data.spin_max[i]:.3f}" for i in peaks)
        note = f"第 {indices} 带的最大自旋能量差为 {values} eV"
    else:
        note = f"全路径最大自旋能量差为 {data.spin_max.max():.6f} eV"
    fig.text(220/2306, 52/1509, f"注：{note}；最低能级相对 VBM 为 {low:.2f} eV。",
             color="#555555", va="center", size=8.5)
    return fig


def _ppt(data):
    fig = Figure(figsize=(2203/300, 2480/300), dpi=300)
    title = _title(data)
    fig.text(1075/2203, 1-62/2480, title + " 能带结构", ha="center", va="center", size=14)
    for zoom, top, height, limits, heading in [
        (False, 193, 1339, (-10, 8), "(a) 能带结构（相对 VBM）"),
        (True, 1627, 570, (-1, 3), "(b) 带隙附近放大"),
    ]:
        ax = fig.add_axes([197/2203, 1-(top+height)/2480, 1961/2203, height/2480])
        ax.set_title(heading, loc="left", size=12.5, pad=6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.set_yticks(np.arange(limits[0], limits[1]+1, 1 if zoom else 2))
        ax.grid(axis="y", color="#EAEAEA", lw=.5)
        ax.axhline(0, color="#888888", lw=.85, dashes=(4, 3.2))
        ax.set_ylabel(r"$E-E_{\mathrm{VBM}}$ (eV)", size=12, labelpad=1)
        ax.tick_params(axis="x", labelbottom=zoom, labelsize=12)
        if zoom:
            ax.set_xlabel("波矢路径", size=12)
        _bands(ax, data, limits, 1.2 if zoom else 1.05)
        _gap(ax, data)
        for j, y, name, color, offset in [
            (data.iv, 0, "VBM", "#D62728", (-3.6, -12.5)),
            (data.ic, data.gap, "CBM", "#2F9E44", (16.3, 13.2)),
        ]:
            ax.plot(data.x[j], y, "*", color=color, ms=11 if zoom else 12, zorder=5)
            if not zoom:
                ax.annotate(name, (data.x[j], y), offset, textcoords="offset points",
                            ha="center", va="center", color=color, size=9.5)
    kind = "直接" if data.direct else "间接"
    spin = (r"该窗口内自旋向上/向下能带简并（< $10^{-4}$ eV）"
            if data.splitting < 1e-4 else "实线为自旋向上，虚线为自旋向下")
    fig.text(197/2203, 52/2480, f"注：能量零点取 VBM；带隙为沿该高对称路径的{kind}带隙；{spin}。",
             color="#555555", va="center", size=8.5)
    return fig


def _paper(data, full=False):
    fig = Figure(figsize=(85/25.4, 65/25.4), dpi=300)
    ax = fig.add_axes([.153, .115, .819, .86])
    limits = _full_limits(data) if full else (-10, 8)
    gradient = np.linspace([255, 255, 246], [255, 245, 138], 512)[:, None, :]/255
    ax.imshow(gradient, origin="upper", aspect="auto", extent=(0, data.x[-1], *limits))
    _bands(ax, data, limits, .65, paper=True, full=full)
    if not full:
        ax.set_yticks(range(-10, 9, 2))
    ax.set_ylabel(r"$E-E_{\mathrm{VBM}}$ (eV)", size=10, weight="bold")
    ax.tick_params(direction="in", labelsize=7.5, length=2.5)
    for spine in ax.spines.values():
        spine.set_linewidth(1.1)
    if not full:
        _gap(ax, data, paper=True)
    return fig


def render(data, output, style="ppt", *, full=False):
    if style not in ("ppt", "paper"):
        raise ValueError("风格只能选择 ppt 或 paper")
    dest = Path(output)
    fmt = dest.suffix[1:].lower()
    if fmt not in ("pdf", "png"):
        raise ValueError("请指定 PNG 或 PDF 输出文件")
    fonts = {font.name for font in fontManager.ttflist}
    candidates = (["Times New Roman", "STIXGeneral"] if style == "paper" else
                  ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC",
                   "Noto Sans CJK JP"])
    family = next((name for name in candidates if name in fonts), None)
    if not family:
        raise ValueError("缺少绘图字体，请安装 " + " 或 ".join(candidates))
    with mpl.rc_context({"font.family": family, "pdf.fonttype": 42,
                         "mathtext.fontset": "stix" if style == "paper" else "dejavusans"}):
        if style == "ppt":
            fig = _full_ppt(data) if full else _ppt(data)
        else:
            fig = _paper(data, full=full)
        with dest.open("xb") as stream:
            fig.savefig(stream, format=fmt, dpi=300)
