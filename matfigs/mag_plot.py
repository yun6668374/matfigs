"""Single-style comparison of energies and volumes."""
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
            fields = _signature(r, allow_missing_u=True)
            if fields["LDAUTYPE"] == (2,) and "LDAUJ" in fields and "LDAUU" in fields:
                u = [v-fields["LDAUJ"][el] for el, v in fields["LDAUU"].items()
                     if fields.get("LDAUL", {}).get(el, -1) >= 0]
                if len(u) == 1:
                    method += rf"     ·     $U_{{\rm eff}}$ = {u[0]:g} eV"
        methods.append(method)
    return formula + ("    /    " + methods[0] if methods[0] and len(set(methods)) == 1 else "")


def _number(x):
    return f"{x:.2f}" if x == 0 or .01 <= abs(x) < 10000 else f"{x:.3g}"


def _volume_caption(rows, ref, cn, relaxed):
    fu = rows[0].normalized
    axis = ("每化学式单元体积" if fu else "超胞体积") if cn else ("Volume per formula unit" if fu else "Cell volume")
    unit = "Å³/f.u." if fu else "Å³"
    title = (("弛豫后的" if relaxed else "末步") + axis if cn else
             axis + (" after relaxation" if relaxed else " at final step"))
    atoms = sum(rows[0].counts)
    if fu:
        note = "按各胞化学式单元数归一化。" if cn else "Normalized per formula unit. "
    else:
        note = f"每个超胞含 {atoms} 个原子。" if cn else f"{atoms} atoms per cell. "
    a = next(r for r in rows if r.name == ref)
    b = rows[-1] if rows[-1] != a else rows[0]
    if len(rows) > 1 and len(a.name) + len(b.name) < 48:
        d = 0 if math.isclose(b.value, a.value, rel_tol=1e-12) else b.value - a.value
        diff = f"{_number(abs(d))} {unit}"
        pct = f"{_number(abs(d/a.value)*100)}%"
        if cn:
            note += (f"{b.name} 的体积比 {a.name} {'小' if d < 0 else '大'} {diff}，差幅为 {pct}。"
                     if d else f"{b.name} 与 {a.name} 体积相同。")
        else:
            sign = "−" if d < 0 else "+"
            note += f"{b.name} vs {a.name}: {sign}{diff} ({sign}{pct})."
    return title, note


def figure(rows, paper, cn, reference=None, page=None):
    from .volume import Volume
    from .energy import Bar
    table = isinstance(rows[0], Bar)
    volume = isinstance(rows[0], Volume)
    if table:
        first = rows[0]
        quantity = {"relative": ("相对能量", "Relative energy"), "total": ("总能量", "Total energy"),
                    "formation": ("形成能", "Formation energy")}[first.kind][not cn]
        reference = first.ref or ("原始总能，未扣除参考能" if cn else "As supplied")
        formulas = {r.formula for r in rows}
        formula = first.formula if len(formulas) == 1 else ""
        if "." not in formula:
            formula = formula.translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))
        header = "    /    ".join(filter(None, (formula, first.method)))
        caption = (("参考  " if cn else "Ref. ") if first.ref else "") + reference
    ref = reference or (rows[0].name if volume else next(r.name for r in rows if r.delta == 0))
    n = len(rows)
    vals = [r.value if volume else r.delta for r in rows]
    low, high = min(vals), max(vals)
    if table:
        low, high = min(0, low), max(0, high)
    mixed = table and low < 0 < high
    span = high-low or 1
    limits = (low-.18*span if low else 0, high+.176*span if high or not low else .16*span)
    if volume:
        span = max(high-low, high * .0001)
        if high-low < high * 1e-10:
            span = high * .08
        limits = (low-.19*span, high+.215*span)
    numbers = [_number(v) for v in vals]
    if volume and len(set(numbers)) < len(set(vals)) and high-low > high * 1e-10:
        for precision in range(3, 10):
            numbers = [f"{v:.{precision}f}" if .01 <= v < 10000 else f"{v:.{precision}g}" for v in vals]
            if len(set(numbers)) == len(set(vals)):
                break
    if table:
        for p in range(3 if mixed else 2, 17):
            numbers = [format(v, ("+" if mixed and v else "") + f".{p}" +
                              ("g" if v and (abs(v) < .01 or abs(v) >= 10000) else "f")) for v in vals]
            if len(set(numbers)) == len(set(vals)):
                break
    per = min(n, 8 if paper else 7)
    labels = [textwrap.fill(r.name, 12, break_on_hyphens=False) for r in rows]
    if table and len(formulas) > 1:
        labels = [s + ("\n" + textwrap.fill(r.formula, 12) if r.formula and r.name != r.formula else "")
                  for s, r in zip(labels, rows)]
    lines = max(s.count("\n")+1 for s in labels)
    if max(map(len, labels)) > 8 or max(map(len, numbers)) > 7:
        per = min(per, 4)
    if (volume or table) and max(map(len, numbers)) > 10:
        per = min(per, 3)
    if table and max(map(len, numbers)) > 13:
        per = min(per, 2)
    panels = math.ceil(n/per)
    width = (85 if n <= 4 and max(map(len, labels)) <= 6 and max(map(len, numbers)) <= 6 else 180)/25.4 if paper else 11
    panel = (2.36 if paper else 4.5) + (lines-1)*(.15 if paper else .29)
    top = .26 if paper else 1.28
    if table:
        if paper and (len(caption) + len(header) > 26 or max(map(len, labels)) > 6):
            width = 180/25.4
        wrap = 58 if paper else 62
        banner = textwrap.fill("    /    ".join(filter(None, (header, caption))), wrap)
        if paper:
            top += .14 * banner.count("\n")
        else:
            header = textwrap.fill(header, wrap)
            caption = textwrap.fill(caption, wrap)
            top += .23 * header.count("\n")
    bottom = .07 if paper else .62
    if table and not paper:
        bottom += .22 * caption.count("\n")
    height = top + panels*panel + bottom
    fig = Figure(figsize=(width, height))
    if table:
        if paper:
            fig.text(.97, 1-.045/height, banner, ha="right", va="top", size=7, parse_math=False)
        else:
            fig.text(.065, 1-.29/height, header, va="top", size=11, color="#008475", weight="bold", parse_math=False)
            fig.text(.065, 1-(top-.335)/height, quantity, va="center", weight="bold", size=22, color=INK)
            fig.text(.065, .22/height, caption, va="bottom", size=10.5, color=GRAY, parse_math=False)
    elif not paper:
        relaxed = all(r.relaxed for r in rows)
        if volume:
            title, note = _volume_caption(rows, ref, cn, relaxed)
        else:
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
        ylabel = ("相对能量" if cn else "Relative energy") + " (meV/f.u.)"
        if volume:
            ylabel = (("体积" if cn else "Volume") + " (Å³/f.u.)" if rows[0].normalized else
                      ("超胞体积" if cn else "Cell volume") + " (Å³)")
        if table:
            ylabel = f"{quantity} ({first.unit})"
        ax.set_ylabel(ylabel,
                      size=9 if paper else 12, weight="bold" if paper else "normal",
                      color="black" if paper else INK, labelpad=4 if paper else 10)
        ax.yaxis.set_major_locator(MaxNLocator(7 if table else 6 if volume else 5, steps=[1, 2, 2.5, 5, 10]))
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
            if not volume and not table:
                ax.text(1, 1.035, "Ref. " + ref, transform=ax.transAxes, ha="right", va="bottom",
                        size=min(7, 135/(len(ref)+5)), parse_math=False)
        else:
            ax.tick_params(length=0, labelsize=12, pad=8, colors=GRAY)
            ax.tick_params(axis="x", colors=INK)
            ax.spines[:].set_visible(False)
            ax.grid(axis="y", color="#DCE5EA", lw=.7)
            ax.set_axisbelow(True)
            if volume:
                ax.spines["bottom"].set_visible(True)
                ax.spines["bottom"].set_color("#DCE5EA")
        if low and not volume:
            ax.axhline(0, color="black" if paper else GRAY, lw=1 if mixed and not paper else .65, ls="-" if mixed and not paper else "--")
        for i, r in enumerate(group):
            color = COLORS.get(r.name, mpl.colormaps["tab20"](((start+i)*2 % 20)/20))
            if volume:
                ax.plot(i, r.value, "o", ms=7 if paper else 13.5, color=color, mew=0)
                ax.annotate(numbers[start+i], (i, r.value), xytext=(0, 6 if paper else 11),
                            textcoords="offset points", va="bottom", ha="center",
                            size=8 if paper else (15 if per <= 4 else 12),
                            color="black" if paper else color, weight="bold")
                continue
            v = r.delta
            if table:
                color = ("#BE5129" if v > 0 else "#126A96") if mixed else list(COLORS.values())[(start+i) % 4]
                if not v:
                    color = "#008475"
            if v:
                ax.bar(i, v, width=.54, color=color)
            else:
                ax.plot([i-.27, i+.27], [0, 0], lw=2 if paper else 4, color=color,
                        solid_capstyle="butt", clip_on=False, zorder=4)
            offset = 3 if paper else (7 if table else 4)
            ax.annotate(numbers[start+i], (i, v), xytext=(0, offset if v >= 0 else -offset),
                        textcoords="offset points", va="bottom" if v >= 0 else "top",
                        ha="center", color="black" if paper else (INK if mixed else color),
                        size=8 if paper else (16 if per <= 4 else 12), weight="bold")
    return fig


def render_mag(rows, output, style, reference=None, page=None, draw=figure, *, overwrite=False):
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
        with output.open("wb" if overwrite else "xb") as stream:
            fig.savefig(stream, format=output.suffix[1:], dpi=300 if paper else 360)
