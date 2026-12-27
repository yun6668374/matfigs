"""Render one style per call using the path band edges."""
from pathlib import Path
import re
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.font_manager import fontManager
import numpy as np


def _label(label):
    def symbol(token):
        if token in ("Γ", r"\Gamma"):
            return r"\Gamma"
        return re.sub(r"_?(\d+)$", r"_{\1}", token)
    if not all(re.fullmatch(r"[A-Za-z]+_?\d*|Γ|\\Gamma", t) for t in label.split("|")):
        return label.replace("$", r"\$")
    return "$" + "|".join(map(symbol, label.split("|"))) + "$"


def _bands(ax, data, limits, width, paper=False, full=False, english=False):
    pad = _edge_pad(data) if not full else 0
    ax.set(xlim=(-pad, data.x[-1]+pad), ylim=limits)
    texts = [_label(s) for s in data.labels]
    ax.set_xticks(data.ticks, texts)
    # Estimate tick spacing in points so labels remain legible in PNG and PDF.
    positions = np.diff(data.ticks) / (data.x[-1]+2*pad) * ax.bbox.width * 72 / ax.figure.dpi
    widths = np.array([len(s) for s in data.labels]) * (4 if paper else 6)
    if np.any(positions < (widths[:-1]+widths[1:])/2 + 2) or max(widths) > (32 if paper else 45):
        ax.tick_params(axis="x", labelsize=6.5 if paper else 9, labelrotation=45)
        for tick in ax.get_xticklabels():
            tick.set_ha("right")
            tick.set_rotation_mode("anchor")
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
        if len(handles) == 1:
            return
        labels = ("Spin up", "Spin down") if paper or english else ("自旋向上", "自旋向下")
        ax.legend(handles, labels, loc="center right", bbox_to_anchor=(.98 if paper else .988, .34),
                  frameon=paper, facecolor="#FFF9AE", edgecolor="none", framealpha=.95,
                  fontsize=7.5 if paper else 9.5, handlelength=1.9)
        return
    spins = data.relative[:1] if data.splitting is None or data.splitting < 1e-4 else data.relative
    for seg in data.segments:
        for i, spin in enumerate(spins):
            ax.plot(data.x[seg], spin[seg], color="black" if paper else "#2B6CB0",
                    lw=width, ls="--" if i else "-", zorder=2.2)


def _edge_pad(data):
    if data.gap is None:
        return 0
    ratios = data.x[[data.iv, data.ic]] / data.x[-1]
    return .025*data.x[-1] if np.any((ratios < .04) | (ratios > .96)) else 0


def _gap(ax, data, paper=False):
    xv, xc = data.x[[data.iv, data.ic]]
    gap = data.gap
    low, high = ax.get_ylim()
    crowded = gap / (high-low) < (.12 if paper else .065)
    left = xc > .70 * data.x[-1]
    x = xc if paper else xc + data.x[-1] * (-.0055 if left else .0055)
    if paper:
        pad = .035 * data.x[-1]
        ax.hlines([0, gap], min(xv, xc)-pad, max(xv, xc)+pad,
                  color="red", ls=(0, (3, 2)), lw=.8, zorder=4)
    if not crowded:
        ax.annotate("", (x, gap), (x, 0), arrowprops=dict(
            arrowstyle="<->", color="red" if paper else "#444444",
            lw=.85 if paper else 1, shrinkA=1 if paper else 2.5,
            shrinkB=1 if paper else 2.5, mutation_scale=8 if paper else 9))
    box = None
    if paper:
        fraction = (high - gap/2) / (high - low)
        box = dict(facecolor=(1, 1-10*fraction/255, (246-108*fraction)/255),
                   edgecolor="none", pad=.4)
    offset = (3 if paper else 1) * (-1 if left else 1)
    if crowded or _edge_pad(data):
        if crowded:
            ax.set_title(f"$E_g$ = {gap:.2f} eV", loc="right", size=8 if paper else 10,
                         pad=4 if paper else 6)
        else:
            ax.text(data.x[-1]*.5, gap/2, f"$E_g$ = {gap:.2f} eV", va="center",
                    ha="center", size=8 if paper else 10, zorder=6, bbox=box)
        return
    ax.annotate(f"$E_g$ = {gap:.2f} eV", (x, gap/2), xytext=(offset, 0),
                ha="right" if left else "left",
                bbox=box,
                textcoords="offset points", va="center", fontsize=8 if paper else 10,
                color="black" if paper else "#222222")


def _title(data, english=False):
    title = data.system.removesuffix(" bands")
    if english and not title.isascii():
        return ""
    parts = title.split()
    if len(parts) == 3:
        formula = re.sub(r"(\d+)", r"$_{\1}$", parts[0])
        title = f"{formula} ({parts[1]}, {parts[2]})"
    return title


def _full_limits(data):
    low, high = data.energy_range
    return np.floor(low)-1, np.ceil(high)+1


def _axis_label(data):
    return {"VBM": r"$E-E_{\mathrm{VBM}}$ (eV)", "EF": r"$E-E_{\mathrm{F}}$ (eV)",
            None: r"$E$ (eV)"}[data.reference]


def _fermi_line(ax):
    ax.axhline(0, color="#BA2525", lw=.9, ls="--", zorder=3)
    ax.annotate(r"$E_{\mathrm{F}}$", (.98, 0), xycoords=("axes fraction", "data"),
                xytext=(0, 2), textcoords="offset points", ha="right", va="bottom",
                size=8, color="#BA2525", bbox=dict(fc="white", ec="none", alpha=.85, pad=.4))


def _full_note(data, english):
    low, _ = data.energy_range
    if data.reference is None:
        return ("Raw eigenvalues. Fermi energy unavailable." if english else
                "注：未提供费米能级，显示原始本征值。")
    if data.fermi is not None:
        return (f"Fermi energy = {data.fermi:.4f} eV. Dashed line at zero." if english else
                f"注：费米能级为 {data.fermi:.4f} eV，红色水平虚线为能量零点。")
    if english:
        note = f"Minimum energy relative to VBM: {low:.2f} eV."
        if data.spin_max is not None:
            note += f" Maximum spin difference: {data.spin_max.max():.6f} eV."
        return note
    if data.spin_max is None:
        return f"注：最低能级相对 VBM 为 {low:.2f} eV。"
    peaks = np.flatnonzero(data.spin_max >= 1e-4)
    if 0 < len(peaks) <= 2:
        indices = "、".join(str(i+1) for i in peaks)
        values = "、".join(f"{data.spin_max[i]:.3f}" for i in peaks)
        note = f"第 {indices} 带的最大自旋能量差为 {values} eV"
    else:
        note = f"全路径最大自旋能量差为 {data.spin_max.max():.6f} eV"
    return f"注：{note}；最低能级相对 VBM 为 {low:.2f} eV。"


def _full_ppt(data, english=False):
    fig = Figure(figsize=(2306/300, 1509/300), dpi=300)
    suffix = " All bands" if english else " 全部能带"
    if data.spin_max is not None:
        suffix += " (spin polarized)" if english else "（自旋极化）"
    fig.text(.485, 1-60/1509, _title(data, english) + suffix,
             ha="center", va="center", size=13)
    ax = fig.add_axes([197/2306, 234/1509, 2064/2306, 1072/1509])
    low, _ = data.energy_range
    deep = "（含深能级）" if low < -10 and data.reference else ""
    nb = data.energy.shape[-1]
    heading = f"All {nb} bands" if english else f"全部 {nb} 条能带{deep}"
    ax.set_title(heading, loc="left", size=12.5, pad=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter("{x:g}")
    ax.grid(axis="y", color="#EAEAEA", lw=.5)
    if data.fermi is not None:
        _fermi_line(ax)
    elif data.vbm is not None:
        ax.axhline(0, color="#888888", lw=.85, dashes=(4, 3.2))
    ax.set_ylabel(_axis_label(data), size=12, labelpad=1)
    ax.tick_params(axis="x", labelsize=12)
    ax.set_xlabel("Wave vector" if english else "波矢路径", size=12)
    _bands(ax, data, _full_limits(data), 1, full=True, english=english)
    fig.text(220/2306, 52/1509, _full_note(data, english),
             color="#555555", va="center", size=8.5)
    return fig


def _edge_stars(ax, data, zoom, edge=None):
    tiny = data.gap < 1
    if tiny and not zoom:
        # At this scale two markers at the same k point can cover each other.
        # Mark the exact extrema once in the enlarged panel instead.
        return
    if tiny:
        for x, label, color in [(.62, "VBM", "#D62728"), (.76, "CBM", "#2F9E44")]:
            ax.annotate("★ " + label, (x, 1), xycoords="axes fraction", xytext=(0, 6),
                        textcoords="offset points", color=color, ha="center", size=9.5,
                        fontfamily="DejaVu Sans")
    for j, y, name, color, offset in [
        (data.iv, 0, "VBM", "#D62728", (-3.6, -12.5)),
        (data.ic, data.gap, "CBM", "#2F9E44", (16.3, 13.2)),
    ]:
        if edge and edge != name:
            continue
        compact = _edge_pad(data) or tiny
        kwargs = dict(markeredgecolor="white", markeredgewidth=.6) if compact else {}
        ax.plot(data.x[j], y, "*", color=color, ms=11 if zoom else 12,
                zorder=5, clip_on=False, **kwargs)
        if not zoom:
            if compact:
                dx = 20 if data.x[j] < .5*data.x[-1] else -20
                offset = (dx, 8 if name == "VBM" else -8)
            ax.annotate(name, (data.x[j], y), offset, textcoords="offset points",
                        ha="center", va="center", color=color, size=9.5)


def _edge_zoom(fig, data, english):
    # Two linear scales with an explicit break, both in eV relative to VBM.
    for upper, center in [(True, data.gap), (False, 0)]:
        top = 1627 if upper else 1937
        ax = fig.add_axes([197/2203, 1-(top+260)/2480, 1961/2203, 260/2480])
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines["bottom"].set_visible(not upper)
        ax.tick_params(axis="x", bottom=not upper, labelbottom=not upper, labelsize=12)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#EAEAEA", lw=.5)
        if upper:
            ax.set_title("(b) Band edges" if english else "(b) 带边放大", loc="left", size=12.5, pad=6)
            limits = (center-.35, center+2.1)
        else:
            ax.set_xlabel("Wave vector" if english else "波矢路径", size=12)
            limits = (-2.1, .35)
        ax.set_yticks(np.arange(np.ceil(limits[0]), limits[1], 1))
        ax.axhline(center, color="#888888", lw=.85, dashes=(4, 3.2))
        _bands(ax, data, limits, 1.2)
        _edge_stars(ax, data, True, "CBM" if upper else "VBM")
        y = 0 if upper else 1
        ax.plot([-.007, .007], [y-.03, y+.03], color="black", lw=.8,
                transform=ax.transAxes, clip_on=False)
    fig.text(35/2203, 1-1912/2480, _axis_label(data), rotation=90, ha="center", va="center", size=12)


def _ppt(data, english=False):
    if data.reference is None:
        return _full_ppt(data, english)
    fig = Figure(figsize=(2203/300, 2480/300), dpi=300)
    title = _title(data, english) + (" Band structure" if english else " 能带结构")
    fig.text(1075/2203, 1-62/2480, title, ha="center", va="center", size=14)
    metal = data.fermi is not None
    zoom_limits = (-2, 2) if metal else (-1, max(3, np.ceil(data.gap + .5)))
    if not metal and data.gap < 1:
        margin = data.gap
        zoom_limits = (-margin, data.gap + margin)
    left = 282 if not metal and data.gap < .1 else 197
    overview = "(a) Band structure" if english else f"(a) 能带结构（相对 {data.reference}）"
    detail = "(b) Near the Fermi level" if metal else "(b) Band edges"
    if not english:
        detail = "(b) 费米能级附近放大" if metal else "(b) 带隙附近放大"
    for zoom, top, height, limits, heading in [
        (False, 193, 1339, data.window, overview),
        (True, 1627, 570, zoom_limits, detail),
    ]:
        if zoom and not metal and data.gap >= 8:
            _edge_zoom(fig, data, english)
            continue
        ax = fig.add_axes([left/2203, 1-(top+height)/2480, (2158-left)/2203, height/2480])
        ax.set_title(heading, loc="left", size=12.5, pad=6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        if limits[1] <= 8 and limits[0] <= -1:
            ax.set_yticks(np.arange(limits[0], limits[1]+1, 1 if zoom else 2))
        ax.grid(axis="y", color="#EAEAEA", lw=.5)
        if metal:
            _fermi_line(ax)
        else:
            ax.axhline(0, color="#888888", lw=.85, dashes=(4, 3.2))
        ax.set_ylabel(_axis_label(data), size=12, labelpad=1)
        ax.tick_params(axis="x", labelbottom=zoom, labelsize=12)
        if zoom:
            ax.set_xlabel("Wave vector" if english else "波矢路径", size=12)
        _bands(ax, data, limits, 1.2 if zoom else 1.05)
        if metal:
            continue
        _gap(ax, data)
        _edge_stars(ax, data, zoom)
    if metal:
        note = _full_note(data, english)
    elif english:
        kind = "Direct" if data.direct else "Indirect"
        note = f"{kind} gap along the path. Zero energy at VBM."
    else:
        kind = "直接" if data.direct else "间接"
        note = f"注：能量零点取 VBM；带隙为沿该高对称路径的{kind}带隙"
        if data.splitting is not None and data.splitting < 1e-4:
            note += r"；该窗口内自旋向上/向下能带简并（< $10^{-4}$ eV）"
        note += "。"
    if data.splitting is not None and data.splitting >= 1e-4:
        note += " Solid: spin up. Dashed: spin down." if english else "实线为自旋向上，虚线为自旋向下。"
    fig.text(left/2203, 52/2480, note,
             color="#555555", va="center", size=8.5)
    return fig


def _paper(data, full=False):
    fig = Figure(figsize=(85/25.4, 65/25.4), dpi=300)
    limits = _full_limits(data) if full else data.window
    header = not full and data.gap is not None and data.gap / (limits[1]-limits[0]) < .12
    ax = fig.add_axes([.153, .115, .819, .79 if header else .86])
    gradient = np.linspace([255, 255, 246], [255, 245, 138], 512)[:, None, :]/255
    pad = 0 if full else _edge_pad(data)
    ax.imshow(gradient, origin="upper", aspect="auto", extent=(-pad, data.x[-1]+pad, *limits))
    _bands(ax, data, limits, .65, paper=True, full=full)
    if not full and limits == (-10, 8):
        ax.set_yticks(range(-10, 9, 2))
    ax.set_ylabel(_axis_label(data), size=10, weight="bold")
    ax.tick_params(direction="in", labelsize=7.5, length=2.5)
    for spine in ax.spines.values():
        spine.set_linewidth(1.1)
    if data.fermi is not None:
        _fermi_line(ax)
    elif not full and data.gap is not None:
        _gap(ax, data, paper=True)
    return fig


def available_fonts():
    fonts = {font.name for font in fontManager.ttflist if Path(font.fname).is_file()}
    cjk = ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "Noto Sans CJK JP")
    serif = ("Times New Roman", "STIXGeneral", "DejaVu Serif")
    return (next((s for s in cjk if s in fonts), None),
            next((s for s in serif if s in fonts), None))


def render(data, output, style="ppt", *, full=False):
    if style not in ("ppt", "paper"):
        raise ValueError("风格只能选择 ppt 或 paper")
    dest = Path(output)
    fmt = dest.suffix[1:].lower()
    if fmt not in ("pdf", "png"):
        raise ValueError("请指定 PNG 或 PDF 输出文件")
    cjk, serif = available_fonts()
    family = (serif or "DejaVu Serif") if style == "paper" else (cjk or "DejaVu Sans")
    if style == "ppt" and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    with mpl.rc_context({"font.family": family, "pdf.fonttype": 42,
                         "mathtext.fontset": "stix" if style == "paper" else "dejavusans"}):
        if style == "ppt":
            fig = _full_ppt(data, not cjk) if full else _ppt(data, not cjk)
        else:
            fig = _paper(data, full=full)
        with dest.open("xb") as stream:
            rotated = any(t.get_rotation() for ax in fig.axes for t in ax.get_xticklabels())
            if rotated and style == "ppt":
                # Reserve space for long coordinate labels above the footnote.
                for ax in fig.axes:
                    pos = ax.get_position()
                    fraction = .08 if full else .055
                    ax.set_position([pos.x0, pos.y0 + fraction*(1-pos.y0),
                                     pos.width, pos.height*(1-fraction)])
            fig.savefig(stream, format=fmt, dpi=300, bbox_inches="tight" if rotated else None)
