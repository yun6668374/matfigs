"""Single-style total, element and orbital DOS plots."""
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
import numpy as np

from .band_plot import available_fonts


def _limits(data, window):
    x = data.energy - data.zero
    if window is None:
        lo, hi = max(x[0], -10), min(x[-1], max(8, (data.gap or 0)+3))
        signals = data.projected.values() if data.projected else [data.density]
        if not data.reference or lo >= hi or not any(v[(x >= lo) & (x <= hi)].any() for v in signals):
            lo, hi = x[0], x[-1]
    else:
        lo, hi = window
        if not np.isfinite(window).all() or not lo < hi or hi <= x[0] or lo >= x[-1]:
            raise ValueError(f"窗口须递增并与 {x[0]:g} 至 {x[-1]:g} eV 相交")
    for key, value in (("VBM", 0 if data.edges else None), ("CBM", data.gap),
                       ("EF", None if data.fermi is None else data.fermi-data.zero)):
        if value is not None and not lo <= value <= hi:
            print(f"警告：{key} 在窗口外", file=sys.stderr)
    return x, lo, hi


def _notes(fig, ax, d, cn, lo, hi):
    title = d.title if cn or d.title.isascii() else ""
    if len(title) > 28:
        title = title[:27] + "…"
    kind = " 总态密度" if cn else " Total DOS"
    if d.projected:
        kind = " 元素分波态密度" if cn else " Element PDOS"
    if d.orbitals:
        kind = " 轨道分波态密度" if cn else " Orbital PDOS"
    h = fig.get_figheight() * 300
    fig.text(.5, 1-50/h, title + kind, size=16,
             va="center", ha="center", parse_math=False)
    sub = " · ".join(filter(None, [d.method, f"NEDOS = {len(d.energy)}"]))
    if len(sub) > 77:
        sub = sub[:54] + "… · NEDOS = " + str(len(d.energy))
    fig.text(.5, 1-(150 if d.orbitals else 117)/h, sub, size=11, color="#666666",
             va="center", ha="center", parse_math=False)
    for panel in fig.axes if d.orbitals else [ax]:
        _markers(panel, d, cn, lo, hi, .89 if d.orbitals else .933)
    first = ("原始能量" if cn else "Original energy") if d.fermi is None else f"$E_F$ = {d.fermi:.6g} eV"
    if d.edges:
        first = f"VBM = {d.zero:.4f} eV    ·    " + first + f"    ·    DOS $E_g$ ≈ {d.gap:.5g} eV"
    _footer(fig, d, cn, lo, hi, first, h)


def _markers(ax, d, cn, lo, hi, y):
    purple = "#6421A6"
    if d.fermi is not None:
        pos = d.fermi-d.zero
        if lo <= pos <= hi:
            ax.axvline(pos, color=purple, lw=1.8, dashes=(8/1.8, 4/1.8))
            side = -1 if pos-lo >= .32*(hi-lo) else 1
            if d.orbitals and side < 0 and hi-pos >= .32*(hi-lo):
                # Keep the annotation clear of peaks close to the Fermi level.
                top = ax.get_ylim()[1]
                for line in ax.lines:
                    xx, yy = map(np.asarray, line.get_data())
                    if len(xx) != len(d.energy):
                        continue
                    region = (xx > pos-.28*(hi-lo)) & (xx < pos)
                    if np.any(yy[region] > .72*top):
                        side = 1
                        break
            label = ("费米能级" if cn else "Fermi level") + f"   {pos:+.4f} eV"
            ax.plot(pos, y, "o", ms=4, transform=ax.get_xaxis_transform(), color=purple)
            ax.annotate(label, (pos, y), xycoords=ax.get_xaxis_transform(),
                        xytext=(side*25, 0), textcoords="offset points", va="center",
                        ha="right" if side < 0 else "left", color=purple, weight="bold", size=10.5,
                        bbox=dict(fc="white", ec="none", pad=1),
                        arrowprops=dict(arrowstyle="-", color=purple, shrinkB=0))
    if d.edges:
        if lo <= 0 and d.gap <= hi:
            ax.axvspan(0, d.gap, color="#FBF0C6", zorder=-1)
            if d.gap > .035*(hi-lo) and (d.fermi == d.zero or
                    abs(d.fermi-d.zero-d.gap/2) > .016*(hi-lo)):
                text = ("带隙" if cn else "Gap") + f" ≈ {d.gap:.3g} eV"
                ax.text(d.gap/2, .5, text, transform=ax.get_xaxis_transform(), rotation=90,
                        ha="center", va="center", color="#8A6D00", size=10)


def _footer(fig, d, cn, lo, hi, first, h):
    second = []
    if d.orbitals:
        second.append("按元素汇总已提供的轨道分量" if cn else "Sum of supplied components per element")
        if lo > d.energy[0]-d.zero or hi < d.energy[-1]-d.zero:
            second.append("窗口外能级未显示" if cn else "Levels outside window omitted")
    elif d.projected:
        counts = "、" if cn else ", "
        counts = counts.join(f"{el} × {d.sites.count(el)}" for el in d.projected)
        if len(counts) > 45:
            counts = f"{len(d.sites)} " + ("个位点" if cn else "sites")
        second.append(("各元素全部位点与轨道的投影和" if cn else "Sum over sites and orbitals")
                      + f" ({counts})")
    if d.channels == 2:
        second.append("自旋向上取正，向下取负" if cn else "Up (+), down (−)")
    if d.counts is not None and not d.projected:
        parts = " + ".join(f"{v:.6g}" for v in d.counts)
        if len(d.counts) > 1:
            parts += f" = {sum(d.counts):.6g}"
        second.append(("费米处积分 " if cn else "Integrated at EF  ") + parts + " e")
    if not d.projected and d.edges and lo <= 0 and d.gap <= hi:
        second.append("黄色区域为带隙" if cn else "Yellow indicates gap")
    for y, line in zip((117/h, 51/h), (first, "    ·    ".join(second))):
        fig.text(.5, y, line, ha="center", va="center", color="#595959", size=9)


def _elements(ax, x, curves, paper, cn):
    palette = (["#7833AB", "#1956C5", "#53A839", "#D52636"] if paper else
               ["#7570B3", "#D95F02", "#1B9E77", "#E7298A"])
    for i, (el, values) in enumerate(curves.items()):
        color = palette[i] if i < 4 else mpl.colormaps["tab20"]((i-4) % 20)
        suffix = "（全部轨道）" if cn else " (all orbitals)"
        label = el if paper or len(curves) > 6 else el + suffix
        for j, col in enumerate(values.T):
            if not paper:
                ax.fill_between(x, col, color=color, alpha=.25)
            ax.plot(x, col, color=color, lw=.75 if paper else 1.2,
                    ls=("-", "--", ":", "-.")[(i//24) % 4], label=label if not j else None)


def _orbital_figure(d, paper, cn, x, lo, hi):
    n = len(d.orbitals)
    height = 262 + 706*n + 156*(n-1) + 290
    ref = d.reference
    energy = (r"$E-E_{\mathrm{" + ref + "}}$" if ref else "$E$") + " (eV)"
    density = ("分波态密度" if cn else "PDOS") + " (states/eV)"
    dual = d.channels == 2
    signs = [1, -1] if dual else [1]
    visible = (x >= lo) & (x <= hi)
    keys = list(dict.fromkeys(k for group in d.orbitals.values() for k, v in group.items() if v.any()))
    width = max(60, 19+22*n, 20+12*len(keys))
    size = (width/25.4, 74/25.4) if paper else (3166/300, height/300)
    fig = Figure(figsize=size)
    colors = dict(zip("spdfgh", ["#FF0080", "#00A000", "#0000FF", "#AB5100", "#803CAA", "#00888A"]))
    palette = (("#7570B3", "#E6AB02", "#3788A6"), ("#66A61E", "#A6761D", "#D95F02"),
               ("#E7298A", "#1B9E77", "#4564A2"))
    legend = {}
    first = None
    for i, (el, group) in enumerate(d.orbitals.items()):
        if paper:
            step = (width-18)/n
            ax = fig.add_axes([(15+i*step)/width, .17, (step-1)/width, .67], sharey=first)
            ax.set_ylim(lo, hi)
            ax.tick_params(labelleft=i == 0)
            ax.set_title(el, size=9, pad=3, weight="bold", parse_math=False)
            if not i:
                ax.set_ylabel(energy, size=9, weight="bold")
            axis = ax.xaxis
        else:
            ax = fig.add_axes([422/3166, (290+(n-i-1)*862)/height, 2587/3166, 706/height],
                              sharex=first)
            ax.set_xlim(lo, hi)
            ax.tick_params(labelbottom=i == n-1)
            panel = chr(97+i) if i < 26 else str(i+1)
            ax.set_title(f"({panel}) {el}", loc="left", size=12, pad=4, parse_math=False)
            ax.set_ylabel(density, size=12)
            if i == n-1:
                ax.set_xlabel(energy, size=13)
            ax.set_axisbelow(True)
            ax.grid(color="#E4E4E4", lw=.6)
            axis = ax.yaxis
        first = first or ax
        curves = {k: v*signs for k, v in group.items() if v.any()}
        if paper:
            curves = {"Sum": d.projected[el]*signs, **curves}
        peak = 0
        low = 0
        for k, values in curves.items():
            for col in values.T:
                segment = np.r_[col[visible], np.interp([lo, hi], x, col)]
                peak = max(peak, abs(segment).max())
                low = min(low, segment.min())
        bound = (peak or 1)*1.12
        limits = (-bound if dual else low*1.12, bound)
        if paper:
            ax.set_xlim(*limits)
            cmap = mpl.colors.LinearSegmentedColormap.from_list("paper", ["#FFF58A", "#FFFFF6"])
            ax.imshow(np.linspace(0, 1, 256)[:, None], extent=(*limits, lo, hi),
                      cmap=cmap, aspect="auto", origin="lower", zorder=-2)
            ax.axvline(0, color="black", lw=.5)
            if ref:
                ax.axhline(0, color="black", ls="--", lw=.6, zorder=4)
        else:
            ax.set_ylim(*limits)
            ax.axhline(0, color="#222222", lw=.7)
        for k, values in curves.items():
            if k == "Sum":
                for col in values.T:
                    ax.fill_betweenx(x, col, color="#BDBDBD")
                legend[k] = mpl.patches.Patch(color="#BDBDBD", label=k)
                continue
            j = keys.index(k)
            color = colors[k[-1]]
            if not paper and k[-1] in "spd":
                color = palette[i % 3]["spd".index(k[-1])]
            style = ("-", "--", ":", "-.")[sum(a[-1] == k[-1] for a in keys[:j]) % 4]
            for spin, col in enumerate(values.T):
                if not paper:
                    ax.fill_between(x, col, color=color, alpha=.25)
                coords = (col, x) if paper else (x, col)
                line, = ax.plot(*coords, lw=.75 if paper else 1.1, color=color, ls=style,
                                label=None if spin else (k if paper else f"{el} {k}"))
                if not spin:
                    legend[k] = line
        if not peak:
            ax.text(.5, .68, "Zero PDOS", transform=ax.transAxes, ha="center", size=7)
        if paper and peak and (peak < .01 or peak >= 1000):
            exponent = int(np.floor(np.log10(peak)))
            axis.set_major_formatter(mpl.ticker.FuncFormatter(
                lambda v, _, scale=10.**exponent: f"{v/scale:g}"))
            ax.set_xlabel(r"$\times 10^{" + str(exponent) + "}$", size=7, labelpad=0)
        if not paper and curves:
            ax.legend(loc="best", fontsize=10, framealpha=1, edgecolor="none",
                      ncol=(len(curves)+3)//4)
        axis.set_major_locator(MaxNLocator(3 if paper else 7, steps=[1, 2, 5, 10], prune="both" if paper else None))
        axis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=7 if paper else 11)
        for spine in ax.spines.values():
            spine.set_linewidth(1.1 if paper else 1)
    shared = first.yaxis if paper else first.xaxis
    shared.set_major_locator(MaxNLocator(9 if paper else 10, steps=[1, 2, 5, 10]))
    shared.set_minor_locator(AutoMinorLocator(2))
    if paper:
        fig.legend(handles=list(legend.values()), loc="upper center", ncol=len(legend),
                   frameon=False, fontsize=7, handlelength=1, columnspacing=.8, handletextpad=.4)
        fig.text(.5, .03, density, ha="center", size=9, weight="bold")
    else:
        _notes(fig, first, d, cn, lo, hi)
    return fig


def figure(data, paper, cn, window=None):
    x, lo, hi = _limits(data, window)
    if data.orbitals:
        return _orbital_figure(data, paper, cn, x, lo, hi)
    fig = Figure(figsize=(85/25.4, 65/25.4) if paper else (2776/300, 1740/300))
    ax = fig.add_axes([.176, .19, .788, .765] if paper else [182/2776, 331/1740, 2563/2776, 1179/1740])
    ax.set_xlim(lo, hi)
    dual = data.channels == 2
    visible = (x >= lo) & (x <= hi)
    signs = [1, -1] if dual else [1]
    show_total = data.density is not None and (paper or not data.projected)
    total = data.density * signs if show_total else None
    curves = {el: v * signs for el, v in (data.projected or {}).items()}
    y = np.column_stack(list(curves.values()) + ([total] if show_total else []))
    bounds = np.array([np.interp([lo, hi], x, col) for col in y.T])
    peak = max(abs(y[visible]).max(initial=0), abs(bounds).max()) or 1.
    bottom = -peak if dual else min(0., y[visible].min(initial=0), bounds.min())
    ax.set_ylim(bottom*1.1, peak*1.1)
    if paper:
        gradient = mpl.colors.LinearSegmentedColormap.from_list("paper", ["#FFF58A", "#FFFFF6"])
        ax.imshow(np.linspace(0, 1, 256)[:, None], extent=(lo, hi, *ax.get_ylim()),
                  cmap=gradient, aspect="auto", origin="lower", zorder=-2)
        if data.reference:
            ax.axvline(0, color="black", lw=.6, ls="--", zorder=3)
    else:
        ax.set_axisbelow(True)
        ax.grid(color="#E4E4E4", lw=.6)
        _notes(fig, ax, data, cn, lo, hi)
    labels = ("自旋向上 ↑", "自旋向下 ↓") if cn else ("Spin up", "Spin down")
    if not dual:
        labels = ("总态密度" if cn else "Total DOS",)
    for i, col in enumerate(total.T if show_total else ()):
        color = "#666666" if paper else ("#2166AC", "#B2182B")[i]
        ax.fill_between(x, col, color="#B0B0B0" if paper else color, alpha=.87 if paper else .22)
        if paper:
            ax.plot(x, col, color=color, lw=.65)
        else:
            ax.plot(x, col, color=color, lw=1.2, label=labels[i])
    _elements(ax, x, curves, paper, cn)
    ax.axhline(0, color="#222222", lw=.6 if paper else .8)
    if curves:
        handles = ax.get_legend_handles_labels()[0]
        if show_total:
            handles.insert(0, mpl.patches.Patch(color="#AAAAAA", label="Total"))
        options = dict(handles=handles, frameon=not paper, framealpha=1, edgecolor="none",
                       fontsize=7 if paper else 10, handlelength=1 if paper else 2,
                       handletextpad=.5 if paper else .8, labelspacing=.25 if paper else .5)
        right = visible & (x >= hi-.21*(hi-lo))
        crowded = paper and (y[right].max(initial=0) > peak*(1-.14*len(handles))
                             or (data.reference and hi-.21*(hi-lo) < 0 < hi))
        if len(handles) > 6 or crowded:
            cols = 4 if paper else 8
            extra = .23*((len(handles)+cols-1)//cols)
            h = fig.get_figheight()
            fig.set_figheight(h+extra)
            box = ax.get_position()
            ax.set_position([box.x0, (box.y0*h+extra)/(h+extra), box.width, box.height*h/(h+extra)])
            for note in fig.texts:
                note.set_y((note.get_position()[1]*h+extra)/(h+extra))
            fig.legend(loc="lower center", ncol=cols, columnspacing=.8, **options)
        else:
            ax.legend(loc="upper right" if paper else "best", **options)
    elif paper:
        ax.legend(handles=[mpl.patches.Patch(color="#AAAAAA", label="Total DOS")],
                  frameon=False, fontsize=7.5, handlelength=1.2)
    else:
        ax.legend(loc="best", framealpha=1, edgecolor="none", fontsize=10, borderaxespad=.65)
    axis = dict(size=9 if paper else 13, weight="bold" if paper else "normal")
    ref = data.reference
    ax.set_xlabel((r"$E-E_{\mathrm{" + ref + "}}$" if ref else "$E$") + " (eV)", **axis)
    ylabel = ("分波态密度" if cn else "PDOS") if not show_total else ("态密度" if cn else "DOS")
    ax.set_ylabel(ylabel + " (states/eV)", **axis)
    ax.xaxis.set_major_locator(MaxNLocator(6 if paper else 10, steps=[1, 2, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(7 if curves else 6, steps=[1, 2, 5, 10]))
    for axis_obj in (ax.xaxis, ax.yaxis):
        axis_obj.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=7.5 if paper else 11)
    ax.tick_params(which="minor", length=2, width=.6)
    for spine in ax.spines.values():
        spine.set_linewidth(1.1 if paper else 1)
    return fig


def render_dos(data, output, style, window=None):
    path = Path(output)
    fmt = path.suffix[1:].lower()
    if fmt not in ("png", "pdf"):
        raise ValueError("请指定 PNG 或 PDF 文件")
    paper = style == "paper"
    cjk, serif = available_fonts()
    if not paper and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else (cjk or "DejaVu Sans"),
                         "mathtext.fontset": "stix" if paper else "dejavusans", "pdf.fonttype": 42,
                         "path.simplify": False, "text.parse_math": True}):
        fig = figure(data, paper, bool(cjk and not paper), window)
        with path.open("xb") as stream:
            fig.savefig(stream, format=fmt, dpi=300)
