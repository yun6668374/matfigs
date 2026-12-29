"""Energy levels and stoichiometric totals for one product unit."""
import re
import textwrap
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


def use_break(energies):
    lo, hi = min(energies), max(energies)
    return lo != hi and not lo <= 0 <= hi and min(abs(lo), abs(hi)) >= 3*(hi-lo)


def magnetic_scale(ax, energies, paper):
    """Compress only an empty interval between the zero and the product range."""
    if not use_break(energies):
        return None
    lo, hi = min(energies), max(energies)
    spread = hi-lo

    # Work in increasing distance from the zero, for either sign of formation energy.
    sign = 1 if lo > 0 else -1
    near, far = sorted((abs(lo), abs(hi)))
    start, stop = .29*spread, near-.22*spread
    gap = .10*spread
    omitted = stop-start-gap

    def forward(y):
        return y - sign*omitted*np.clip((sign*y-start)/(stop-start), 0, 1)

    def inverse(y):
        return y + sign*omitted*np.clip((sign*y-start)/gap, 0, 1)

    ax.set_yscale("function", functions=(forward, inverse))
    ax.set_ylim(*sorted((-sign*.26*spread, sign*(far+.16*spread))))
    ticks = MaxNLocator(5, steps=[1, 2, 2.5, 5, 10]).tick_values(lo, hi)
    ticks = [v for v in ticks if lo-.13*spread <= v <= hi+.13*spread]
    digits = 2
    while digits < 12 and len({round(v, digits) for v in ticks+[0.]}) != len(ticks)+1:
        digits += 1
    labels = [f"{v:.{digits}f}".replace("-", "−") for v in ticks]
    ax.set_yticks([0, *ticks], ["0", *labels])
    # The slash marks interrupt both the axis and the energy arrow.
    # Compute the mark in axes coordinates, independent of the sign of the jump.
    ymin, ymax = forward(np.asarray(ax.get_ylim()))
    mid = (forward(sign*(start+stop)/2)-ymin)/(ymax-ymin)
    for x in ([0, .5, 1] if paper else [0, .5]):
        ax.plot([x, x], [mid-.018, mid+.018], color="white", lw=5, transform=ax.transAxes,
                clip_on=False, zorder=7, solid_capstyle="butt")
        for offset in (-.009, .009):
            ax.plot([x-.01, x+.01], [mid+offset-.007, mid+offset+.007],
                    color="black" if paper else INK, lw=1.15, transform=ax.transAxes,
                    clip_on=False, zorder=8, gid="break")
    return (lo, hi, spread)


def figure(result, paper, cn, page=None, *, plot):
    levels = plot == "levels"
    d, total, product = result.change, result.total, result.product.delta
    parts = result.parts
    pos = sum(max(x, 0) for x in parts)
    neg = sum(min(x, 0) for x in parts)
    lo, hi = (min(d, 0), max(d, 0)) if levels else (min(product, neg), max(product, pos))
    overlay = result.overlay if levels else None
    if overlay:
        energies = [v.energy for v in overlay.levels]
        lo, hi = min(lo, *energies), max(hi, *energies)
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
    if overlay:
        lines = max(len(textwrap.wrap(v.name, 14, break_on_hyphens=False)) if not v.formula else 1
                    for v in overlay.levels)
        pitch = (.25 if paper else .37) + (lines-1)*(.15 if paper else .23)
        frame = max(frame, len(energies)*pitch + .55)
        if any(v.delta is not None for v in overlay.levels) and use_break(energies):
            frame = max(frame, len(energies)*pitch*1.72)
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
    if levels and not d and (not overlay or not hi and not lo):
        ax.set_ylim(-.65, .35)
    ax.set_ylabel(("Relative energy" if levels else "Total energy") + " (eV / f.u.)",
                  color=dark, size=9 if paper else 13, weight="bold" if paper else "normal")
    ax.yaxis.set_major_locator(MaxNLocator(7 if levels else 8, steps=[1, 2, 2.5, 5, 10]))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useOffset=False)
    ax.tick_params(axis="y", labelsize=small, colors=dark if paper else GRAY,
                   direction="in", length=3 if paper else 0, right=paper, pad=6)
    ax.tick_params(axis="x", length=0, pad=8, labelsize=normal, colors=dark)
    ax.set_xticks([])
    broken = None
    if overlay and any(v.delta is not None for v in overlay.levels):
        broken = magnetic_scale(ax, energies, paper)
    if paper:
        ax.spines[:].set_linewidth(1)
        gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
        if broken:
            ax.imshow(gradient, aspect="auto", extent=(0, 1, 0, 1), transform=ax.transAxes, zorder=-2)
        else:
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

    if overlay:
        dim(0, d, .40, .55, False)
        ax.plot([.02, .40], [0, 0], lw=3 if paper else 4, color=BLUE, solid_capstyle="round")
        at(.21, 0, "$"+" + ".join(left)+"$", 7, normal+2, BLUE, limit=.33)
        at(.21, 0, num(0), -7, normal, BLUE, bold=True)
        compounds = any(v.formula for v in overlay.levels)
        magnetic = any(v.delta is not None for v in overlay.levels)
        zero = ("各自单质组合为零点" if cn else "Elemental references at zero") if compounds else (
            "反应物组合为能量零点" if cn else "Reactants at zero")
        at(.21, 0, zero, -normal-12, small-1, GRAY)
        center = d/2 if abs(d) > .55*span else (hi if hi > -lo else lo)*.6
        if not hi and not lo:
            center = -.39
        crowded = any(abs(v.energy-center) < .16*span for v in overlay.levels)
        if broken:
            center = (broken[0]+broken[1])/2
            crowded = True
        x, side = (.466, "right") if crowded else (.532, "left")
        symbol = r"$E_{\mathrm{f}}$" if result.formation else r"$\Delta E$"
        at(x, center, symbol+" = "+num(d), 3, large, GREEN, side, True, .31)
        at(x, center, num(result.per_atom)+" eV/atom", -5, small+1, GRAY, side)
        if magnetic:
            desc = ("磁构型对齐至 " if cn else "Magnetic levels aligned to ") + overlay.reference
            fit.append((fig.text(.955, 1-(.29 if paper else .99)/height, desc, ha="right",
                                 va="center", size=small, color=GREEN, parse_math=False), .30))
            eq.set_ha("left")
            eq.set_x(.054)
            fit[0] = (eq, .56)
        if not compounds:
            at(.645, max(energies), "$"+right+"$", 7, normal+1, GREEN, limit=.19)
        draw_levels(ax, overlay, paper, frame, pitch, fit, right, broken)
    elif levels:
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


def draw_levels(ax, overlay, paper, frame, pitch, fit, product, broken):
    """Keep data coordinates fixed. Separate nearby labels in display space."""
    rows = sorted(overlay.levels, key=lambda v: -v.energy)
    low, high = ax.get_ylim()
    scale_span = high-low
    if broken:
        a, b, spread = broken
        low, high = a-.14*spread, b+.14*spread
        scale_span = np.ptp(ax.yaxis.get_transform().transform(ax.get_ylim()))
    gap = min(pitch*scale_span/frame, (high-low)/len(rows))
    # Pool overlapping label groups and centre each group on its true energies.
    groups = []
    for i, v in enumerate(rows):
        groups.append((v.energy+i*gap, 1))
        while len(groups) > 1 and groups[-2][0] < groups[-1][0]:
            b, m = groups.pop()
            a, n = groups.pop()
            groups.append(((a*n+b*m)/(n+m), n+m))
    centers = [max(low+(len(rows)-.5)*gap, min(high-gap/2, y))
               for y, count in groups for _ in range(count)]
    precision = 4
    while precision < 12 and len({round(v.energy, precision) for v in rows}) < len({v.energy for v in rows}):
        precision += 1
    compounds = any(w.formula for w in rows)
    magnetic = any(w.delta is not None for w in rows)
    palette = [BLUE, "#AD5C24", "#75519E", "#9E3C50", "#466674"]
    same = {}
    for v in rows:
        same[v.energy] = same.get(v.energy, 0)+1
    unique = sorted(same)
    nearest = dict.fromkeys(unique, high-low)
    for a, b in zip(unique, unique[1:]):
        nearest[a] = min(nearest[a], b-a)
        nearest[b] = min(nearest[b], b-a)
    seen = {}
    for i, v in enumerate(rows):
        ref = v.name == overlay.reference and (v.delta == 0 or not magnetic)
        color = GREEN if ref else palette[i % len(palette)]
        y, text_y = v.energy, centers[i]-i*gap
        # Exactly coincident levels share one horizontal interval, split by colour.
        k = seen.get(y, 0)
        seen[y] = k+1
        start = .55 + k*.175/same[y]
        end = .55 + (k+1)*.175/same[y]
        room = nearest[y]*frame*72/scale_span
        lw = min((2.8 if ref else 2.1) if paper else (4 if ref else 3), max(.75, room*.72))
        ax.plot([start, end], [y, y], color=color, lw=lw, gid="product-level",
                solid_capstyle="butt", zorder=5)
        ax.plot([.725, .785, .797], [y, text_y, text_y], lw=.7 if paper else 1,
                color=color, solid_capstyle="round", zorder=3)
        name = textwrap.fill(v.name, 14, break_on_hyphens=False)
        if v.formula:
            name = "$"+chem(v.formula)+"$"
            if sum(w.formula == v.formula for w in rows) > 1:
                name += " " + v.name.replace("$", r"\$")
        elif compounds:
            name = "$"+product+"$ " + name.replace("$", r"\$")
        value = num(y) if precision == 4 else f"{y:.{precision}f}".replace("-", "−")
        text = ax.text(.808, text_y, name+"   "+value, va="center", ha="left", gid="level-label",
                       parse_math=compounds, size=8 if paper else 12,
                       weight="bold", color=color, bbox=dict(facecolor="white", alpha=.84,
                                                            edgecolor="none", pad=.5) if not paper else None)
        fit.append((text, .151))
