"""Single-style comparison of normalized energies."""
import math
import sys
import textwrap

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from .band_plot import available_fonts
from .mag import _true, _signature

COLORS = {"FM": "#57739A", "A-AFM": "#AF6224", "C-AFM": "#7959A2", "G-AFM": "#008475"}
INK, GRAY = "#182F46", "#506579"


def _header(rows):
    formula = "".join(k + (str(n) if n > 1 else "") for k, n in rows[0].formula.items())
    formula = formula.translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))
    methods = []
    for r in rows:
        p = r.params
        method = next((p[k] for k in ("XC", "METAGGA", "GGA")
                       if k in p and p[k].upper() not in ("--", "F", "NONE", "T")), "")
        if method.upper() == "PE":
            method = "PBE"
        if _true(p.get("LHFCALC", "F")):
            method = "Hybrid"
        if _true(p.get("LDAU", "F")):
            method = (method or "DFT") + " + U"
            fields = _signature(r)
            if fields["LDAUTYPE"] == (2,) and "LDAUJ" in fields and "LDAUU" in fields:
                u = [v-fields["LDAUJ"][el] for el, v in fields["LDAUU"].items()
                     if fields.get("LDAUL", {}).get(el, -1) >= 0]
                if len(u) == 1:
                    method += rf"     ·     $U_{{\rm eff}}$ = {u[0]:g} eV"
        methods.append(method)
    return formula + ("    /    " + methods[0] if methods[0] and len(set(methods)) == 1 else "")


def _number(x):
    return f"{x:.2f}" if x == 0 or .01 <= abs(x) < 10000 else f"{x:.3g}"


def figure(rows, paper, cn, reference=None, page=None):
    ref = reference or next(r.name for r in rows if r.delta == 0)
    n = len(rows)
    vals = [r.delta for r in rows]
    low, high = min(vals), max(vals)
    span = high-low or 1
    limits = (low-.18*span if low else 0, high+.176*span if high or not low else .16*span)
    per = min(n, 8 if paper else 7)
    labels = [textwrap.fill(r.name, 12, break_on_hyphens=False) for r in rows]
    lines = max(s.count("\n")+1 for s in labels)
    if max(map(len, labels)) > 8 or max(len(_number(x)) for x in vals) > 7:
        per = min(per, 4)
    panels = math.ceil(n/per)
    width = (85 if n <= 4 and max(map(len, labels)) <= 6 and max(len(_number(x)) for x in vals) <= 6 else 180)/25.4 if paper else 11
    panel = (2.36 if paper else 4.5) + (lines-1)*(.15 if paper else .29)
    top = .26 if paper else 1.28
    bottom = .07 if paper else .62
    height = top + panels*panel + bottom
    fig = Figure(figsize=(width, height))
    if not paper:
        relaxed = all(r.relaxed for r in rows)
        title = (("磁构型弛豫后的相对能量" if relaxed else "磁构型相对能量") if cn else
                 ("Relative energies after relaxation" if relaxed else "Relative energies of magnetic configurations"))
        if cn and 1 < n < 10:
            title = "一二三四五六七八九"[n-1] + "种" + title
        note = f"以 {ref} 为零点。" if cn else f"Reference: {ref}. "
        if relaxed:
            note += "各构型分别弛豫，" if cn else "Individually relaxed. "
        note += "取末步 E₀。" if cn else "Final E₀. "
        if len({r.units for r in rows}) == 1:
            atoms, units = sum(rows[0].counts), rows[0].units
            note += (f"每个 {atoms} 原子胞含 {units} 个化学式单元。" if cn else
                     f"{atoms} atoms and {units} f.u. per cell.")
        else:
            note += "按各胞化学式单元数归一化。" if cn else "Normalized by formula units per cell."
        fig.text(.065, 1-.365/height, _header(rows), va="center", weight="bold", size=11, color="#008475")
        if page:
            fig.text(.935, 1-.365/height, page, va="center", ha="right", size=10, color=GRAY)
        fig.text(.065, 1-.945/height, title, va="center", weight="bold", size=22, color=INK)
        fig.text(.065, .35/height, note, va="center", size=min(10.5, 600/len(note)), color=GRAY, parse_math=False)
    for j in range(panels):
        start = j*per
        group = rows[start:start+per]
        count = len(group)
        h = 1.88 if paper else 3.61
        y = 1-(top+j*panel+h+(0 if paper else .294))/height
        left = (.19 if width < 4 else .10) if paper else .135
        if span < 1 or max(abs(low), abs(high)) >= 10000:
            left += .24 / width
        ax = fig.add_axes([left, y, (.97 if paper else .945)-left, h/height])
        ax.set(xlim=(-.6, count-.4), ylim=limits)
        ax.set_ylabel(("相对能量" if cn else "Relative energy") + " (meV/f.u.)",
                      size=9 if paper else 12, weight="bold" if paper else "normal",
                      color="black" if paper else INK, labelpad=4 if paper else 10)
        ax.yaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 2.5, 5, 10]))
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useOffset=False)
        ax.yaxis.get_offset_text().set_size(7 if paper else 10)
        ax.set_xticks(range(count), labels[start:start+count])
        for label in ax.get_xticklabels():
            label.set_parse_math(False)
        if paper:
            ax.tick_params(direction="in", right=True, length=3, labelsize=7.5)
            ax.tick_params(axis="x", length=0)
            ax.spines[:].set_linewidth(1)
            gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
            ax.imshow(gradient, aspect="auto", extent=(*ax.get_xlim(), *limits), zorder=-1)
            ax.text(1, 1.035, "Ref. " + ref, transform=ax.transAxes, ha="right", va="bottom",
                    size=min(7, 135/(len(ref)+5)), parse_math=False)
        else:
            ax.tick_params(length=0, labelsize=12, pad=8, colors=GRAY)
            ax.tick_params(axis="x", colors=INK)
            ax.spines[:].set_visible(False)
            ax.grid(axis="y", color="#DCE5EA", lw=.7)
            ax.set_axisbelow(True)
        if low:
            ax.axhline(0, color="black" if paper else GRAY, lw=.65, ls="--")
        for i, r in enumerate(group):
            color = COLORS.get(r.name, mpl.colormaps["tab20"](((start+i)*2 % 20)/20))
            v = r.delta
            if v:
                ax.bar(i, v, width=.54, color=color)
            else:
                ax.plot([i-.27, i+.27], [0, 0], lw=2 if paper else 4, color=color,
                        solid_capstyle="butt", clip_on=False, zorder=4)
            offset = 3 if paper else 4
            ax.annotate(_number(v), (i, v), xytext=(0, offset if v >= 0 else -offset),
                        textcoords="offset points", va="bottom" if v >= 0 else "top",
                        ha="center", color="black" if paper else color,
                        size=8 if paper else (16 if per <= 4 else 12), weight="bold")
    return fig


def render_mag(rows, output, style, reference=None, page=None, draw=figure):
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    fonts = [serif or "DejaVu Serif"] if paper else []
    fonts.append("DejaVu Sans")
    if cjk:
        fonts.append(cjk)
    with mpl.rc_context({"font.family": fonts, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans"}):
        fig = draw(rows, paper, bool(cjk) and not paper, page=page, **({"reference": reference} if reference else {}))
        with output.open("xb") as stream:
            fig.savefig(stream, format=output.suffix[1:], dpi=300 if paper else 360)
