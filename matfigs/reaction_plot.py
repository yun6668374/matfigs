"""Energy levels and stoichiometric totals for one product unit."""
import re
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np

from .mag_plot import INK, GRAY

BLUE, GREEN = "#315E90", "#007D72"
COLORS = [BLUE, "#844D44", "#496779", "#694E86", "#925627", "#345E4B"]


def chem(formula, c=1, phase=False):
    if not phase:
        formula = formula.split("(")[0]
    prefix = ""
    if c != 1:
        prefix = str(c) if c.denominator == 1 else rf"\frac{{{c.numerator}}}{{{c.denominator}}}"
    return prefix + r"\mathrm{" + re.sub(r"(\d+(?:\.\d+)?|\.\d+)", r"_{\1}", formula) + "}"


def num(v):
    return (f"{v:.4f}" if v == 0 or .0001 <= abs(v) < 10000 else f"{v:.5g}").replace("-", "−")


def figure(result, paper, cn, page=None, *, plot):
    levels = plot == "levels"
    d, total, product = result.change, result.total, result.product.delta
    parts = result.parts
    pos = sum(max(x, 0) for x in parts)
    neg = sum(min(x, 0) for x in parts)
    lo, hi = (min(d, 0), max(d, 0)) if levels else (min(product, neg), max(product, pos))
    span = hi-lo or 1
    pairs = list(zip(result.reactants, result.coeff))
    left = [chem(r.formula, c) for r, c in pairs]
    right = chem(result.product.formula)
    equation = " + ".join(chem(r.formula, c, True) for r, c in pairs)
    equation += r" \longrightarrow " + chem(result.product.formula, phase=True)
    mixed = neg < 0 < pos
    dense = not levels and (any(abs(x) < .1*span for x in parts) or mixed or
                            any(len(x) > 26 for x in left))
    entries = ["$"+x+"$    "+num(v) for x, v in zip(left, parts)]
    width = 180/25.4 if paper else 10
    top, frame, bottom = (.66, 2.92, .58) if paper else (1.41, 4.13, 1.05)
    step = .22 if paper else .31
    extra = not levels and (abs(d) < .18*span or mixed)
    bottom += step*((len(parts) if dense else 0) + extra)
    height = top+frame+bottom
    fig = Figure(figsize=(width, height))
    dark = "black" if paper else INK
    small, normal, large = (8, 9, 12) if paper else (12, 15, 20)
    ax = fig.add_axes([.135, bottom/height, .82, frame/height])
    ax.set_xlim(0, 1)
    ax.set_ylim(lo-(.21 if levels else .15)*span, hi+(.17 if levels or hi or not lo else 0)*span)
    if levels and not d:
        ax.set_ylim(-.65, .35)
    ax.set_ylabel(("Relative energy" if levels else "Total energy") + " (eV / f.u.)",
                  color=dark, size=9 if paper else 13, weight="bold" if paper else "normal")
    ax.yaxis.set_major_locator(MaxNLocator(7 if levels else 8, steps=[1, 2, 2.5, 5, 10]))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useOffset=False)
    ax.tick_params(axis="y", labelsize=small, colors=dark if paper else GRAY,
                   direction="in", length=3 if paper else 0, right=paper, pad=6)
    ax.tick_params(axis="x", length=0, pad=8, labelsize=normal, colors=dark)
    ax.set_xticks([])
    if paper:
        ax.spines[:].set_linewidth(1)
        gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
        ax.imshow(gradient, aspect="auto", extent=(0, 1, *ax.get_ylim()), zorder=-2)
    else:
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DFE6EB", lw=.75)
        title = (("相对于组成单质的形成能" if result.formation else "每化学式单元的反应能")
                 if levels else "生成一个化学式单元的总能量对比")
        if not cn:
            title = (("Formation energy from elements" if result.formation else "Reaction energy")
                     if levels else "Total energies per product formula unit")
        if levels and cn and result.formation:
            title = result.name + title
        heading = fig.text(.054, 1-.51/height, title, size=large, weight="bold",
                           color=INK, va="center", parse_math=False)
        fig.add_artist(Line2D([.054, .955], [.52/height]*2, transform=fig.transFigure, lw=.8, color="#D6DFE3"))
    eq = fig.text(.5 if paper else .054, 1-(.29 if paper else .99)/height, "$"+equation+"$",
                  va="center", ha="center" if paper else "left", size=normal+1, color=dark if paper else GRAY)
    footer = "未对参考能作额外修正" if cn else "No additional reference correction"
    yfoot = (.14 if paper else .265)/height
    note = fig.text(.054, yfoot, result.method, size=small-1, va="center", color=GRAY, parse_math=False)
    fig.text(.955, yfoot, footer, size=small-1, va="center", ha="right", color=GRAY)
    fit = [(eq, .90), (note, .52)]
    if not paper:
        fit.append((heading, .9))
    if dense:
        for i, entry in enumerate(entries):
            y = (bottom-(.50 if paper else .64)-(i+extra)*step)/height
            fit.append((fig.text(.14, y, f"{i+1}.  "+entry, size=small, color=COLORS[i % len(COLORS)]), .8))

    def at(x, y, label, offset=0, size=normal, color=dark, align="center", bold=False, limit=.29):
        text = ax.annotate(label, (x, y), xytext=(0, offset), textcoords="offset points",
                           va="bottom" if offset > 0 else "top" if offset < 0 else "center",
                           ha=align, size=size, color=color, weight="bold" if bold else "normal")
        if not paper and offset and color != "white":
            text.set_bbox(dict(facecolor="white", edgecolor="none", pad=.3))
        fit.append((text, limit))

    def dim(y1, y2, a, b, both):
        ax.plot([a, .5], [y1, y1], "--", color=GRAY, lw=1)
        ax.plot([.5, b], [y2, y2], "--", color=GRAY, lw=1)
        if y1 != y2:
            ax.annotate("", (.5, y2), (.5, y1), arrowprops={
                "arrowstyle": ("<->" if both else "-|>") if abs(y2-y1) > .05*span else "-",
                "color": dark, "lw": 1.4 if paper else 2, "mutation_scale": large,
                "shrinkA": 1, "shrinkB": 1})

    if levels:
        dim(0, d, .4, .6, False)
        for x, y, label, color in [(.21, 0, " + ".join(left), BLUE), (.79, d, right, GREEN)]:
            ax.plot([x-.19, x+.19], [y, y], lw=3 if paper else 4, color=color, solid_capstyle="round")
            at(x, y, "$"+label+"$", 7, normal+2, color, limit=.33)
            at(x, y, num(y), -7, normal, color, bold=True)
        if d:
            at(.21, 0, "反应物组合为能量零点" if cn else "Reactants at zero", -normal-12, small-1, GRAY)
        symbol = r"$E_{\mathrm{f}}$" if result.formation else r"$\Delta E$"
        y = d/2 if d else -.39*span
        at(.532 if d else .32, y, symbol+" = "+num(d), 3, large, GREEN, "left", True, .34)
        at(.532 if d else .32, y, num(result.per_atom)+" eV/atom", -5, small+1, GRAY, "left")
    else:
        ax.axhline(0, color=GRAY, lw=1)
        categories = ["反应物合计", "产物"] if cn else ["Reactants", "Product"]
        base = {True: 0., False: 0.}
        for i, value in enumerate(parts):
            start = base[value >= 0]
            ax.bar(.24, value, bottom=start, width=.34, color=COLORS[i % len(COLORS)],
                   edgecolor="white", linewidth=.7)
            base[value >= 0] += value
            if not dense or abs(value) > .08*span:
                at(.24, start+value/2, str(i+1) if dense else entries[i], color="white", limit=.26)
        ax.bar(.76, product, width=.34, color=GREEN)
        if abs(product) > .12*span:
            at(.76, product/2, "$"+right+"$", size=large, color="white", limit=.26)
        else:
            categories[1] = "$"+right+"$"
        ax.set_xticks([.24, .76], categories)
        for label in ax.get_xticklabels():
            label.set_weight("bold")
        for x, v in [(.24, total), (.76, product)]:
            if v == 0 or (x == .24 and mixed):
                ax.plot([x-.17, x+.17], [v, v], color=dark, lw=2, clip_on=False)
            anchor = neg if x == .24 and mixed else v
            at(x, anchor, num(v), 5 if anchor > 0 else -5, normal, bold=True)
        dim(total, product, .41, .59, True)
        if extra:
            ax.set_xlabel("ΔE = "+num(d)+" eV", size=normal, color=GREEN, weight="bold")
        else:
            x = .475 if abs(total) < abs(product) else .525
            at(x, (total+product)/2, num(d)+" eV", size=normal+1, color=GREEN,
               align="right" if x < .5 else "left", bold=True)
    renderer = FigureCanvasAgg(fig).get_renderer()
    for text, fraction in fit:
        length = text.get_window_extent(renderer).width
        if length > fraction*width*fig.dpi:
            text.set_fontsize(text.get_fontsize()*fraction*width*fig.dpi/length)
    return fig
