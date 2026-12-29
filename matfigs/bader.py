"""Match valence-density ACF populations to CHGCAR sites."""
import re
import sys

import numpy as np

from .mag import _open


def nearby(folder, name):
    return next((p for p in (folder/name, folder/(name+".gz")) if p.is_file()), None)


def number(value):
    result = float(value.replace("D", "E").replace("d", "e"))
    if not np.isfinite(result):
        raise ValueError(f"非有限数值 {value}")
    return result


def potentials(path, counts):
    species, titles, individual, combined = [], [], [], []
    with _open(path) as stream:
        for line in stream:
            match = re.search(r"VRHFIN\s*=\s*([^:\s]+)", line)
            if match:
                species.append(match[1])
            title = re.search(r"TITEL\s*=\s*\S+\s+([A-Z][a-z]?)(?:_|\s|$)", line)
            if title:
                titles.append(title[1])
            if "ions per type" in line and "=" in line:
                if list(map(int, line.split("=")[-1].split())) != counts:
                    raise ValueError("OUTCAR 原子分组与 CHGCAR 不符")
            if "ZVAL" in line and "=" in line:
                fields = line.split("ZVAL")[-1].partition("=")[2].split()
                if "POMASS" in line and fields:
                    individual.append(number(fields[0]))
                elif len(fields) == len(counts):
                    combined = list(map(number, fields))
            if "Iteration " in line:
                break
    if combined and individual and (len(combined) != len(individual) or
                                    not np.allclose(combined, individual, atol=.00501)):
        raise ValueError("OUTCAR 的 ZVAL 记录冲突")
    return species or titles, individual or combined


def populations(path, positions, lattice, electrons):
    inverse = np.linalg.inv(lattice)
    values = np.full(len(positions), np.nan)
    header = False
    total = vacuum = None
    with _open(path) as stream:
        for line in stream:
            fields = line.upper().split()
            if not fields or line.strip().startswith("---"):
                continue
            if fields[0] == "#":
                header = fields[1:5] == ["X", "Y", "Z", "CHARGE"]
            elif fields[0].isdigit():
                if not header or len(fields) < 5:
                    raise ValueError("需要 ACF 表头 # X Y Z CHARGE 和完整数据行")
                xyz = np.array(list(map(number, fields[1:4])))
                delta = positions - xyz @ inverse
                residual = (delta - np.rint(delta)) @ lattice
                hits = np.flatnonzero(np.linalg.norm(residual, axis=1) <= .002)
                if len(hits) != 1 or np.isfinite(values[hits[0]]):
                    raise ValueError(f"ACF 行 {fields[0]} 无法唯一匹配 CHGCAR 位点（0.002 Å）")
                values[hits[0]] = number(fields[4])
            elif "VACUUM CHARGE" in line.upper():
                vacuum = number(fields[-1])
            elif "NUMBER OF ELECTRONS" in line.upper():
                total = number(fields[-1])
    if not np.isfinite(values).all():
        raise ValueError(f"ACF 仅匹配 {np.isfinite(values).sum()}/{len(values)} 个位点")
    # Standard ACF rows are rounded to four decimal places.
    tolerance = .002 + len(values)*.00005
    summed = values.sum() + (vacuum or 0.)
    if electrons is None:
        print(f"仅结构模式，未核对密度积分，位点加真空 {summed:g}，表尾 {total}", file=sys.stderr)
        if total is None:
            return values
        electrons = total
    if abs(summed-electrons) > tolerance or total is not None and abs(total-electrons) > tolerance:
        raise ValueError(f"ACF 电子数不符（位点加真空 {summed:g}，表尾 {total}，"
                         f"CHGCAR {electrons:g}），请核对同次价电子密度积分")
    return values


def annotate(args, a, atoms, counts, electrons):
    folder = args.source if args.source.is_dir() else args.source.parent
    required = getattr(args, "with_bars", False) or getattr(args, "command", None) == "bader"
    if args.no_bader:
        if required:
            raise ValueError("--with-bars 与 --no-bader 不能同时使用")
        if args.zval:
            raise ValueError("--no-bader 与 --zval 不能同时使用")
        return atoms, None
    path = args.acf or nearby(folder, "ACF.dat")
    if path is None:
        if required:
            raise ValueError("缺少价电子积分表 ACF.dat，请用 --acf 指定")
        print("未找到 ACF.dat，跳过净电荷标注", file=sys.stderr)
        return atoms, None
    try:
        names = [name for name, _ in atoms]
        manual = {}
        for item in args.zval or []:
            key, sep, value = item.partition("=")
            if not sep or key in manual or key not in names:
                raise ValueError(f"--zval 应逐元素唯一指定，收到 {item}")
            manual[key] = number(value)
        if manual:
            missing = set(names) - manual.keys()
            if missing:
                raise ValueError(f"--zval 缺少 {sorted(missing)}")
            z = np.array([manual[name] for name in names])
            source = "--zval"
        else:
            source = nearby(folder, "OUTCAR")
            if not source:
                raise ValueError("缺 OUTCAR，请用 --zval 逐元素指定价电子数")
            species, vals = potentials(source, counts)
            if len(vals) != len(counts):
                raise ValueError("OUTCAR 缺完整 ZVAL，请用 --zval 指定")
            if not species:
                raise ValueError("OUTCAR 缺元素顺序，请用 --zval 确认")
            if len(species) != len(counts):
                raise ValueError("OUTCAR 元素组数不匹配")
            inferred = list(np.repeat(species, counts))
            if any(name and name.split("_")[0] != symbol for name,symbol in zip(names,inferred)):
                raise ValueError("OUTCAR 元素顺序与 CHGCAR 不符")
            if not any(names):
                names = inferred
                atoms = list(zip(names, [p for _,p in atoms]))
            z = np.repeat(vals, counts)
        if not all(names) or np.any(z <= 0):
            raise ValueError("需要元素名和正的 ZVAL")
        positions = np.array([p for _,p in atoms])
        population = populations(path, positions, a, electrons)
        q = z - population
        if required:
            for i, (name, val, n, charge) in enumerate(zip(names, z, population, q), 1):
                print(f"{i} {name} ZVAL={val:g} CHARGE={n:.8f} Q={charge:+.8f} e")
        print(f"Bader {path}  ZVAL={source}  Q(e)={q.tolist()}")
        return atoms, q
    except (ValueError, OSError, EOFError) as exc:
        if required or args.acf or args.zval:
            raise ValueError(f"{path} 不能标注净电荷，{exc}") from exc
        print(f"跳过 Bader 标注，{exc}", file=sys.stderr)
        return atoms, None


def means(names, charges):
    grouped = {}
    for name, value in zip(names, charges, strict=True):
        grouped.setdefault(name, []).append(value)
    return {name: float(np.mean(values)) for name, values in grouped.items()}


def bar_layout(groups, style):
    paper = style == "paper"
    names, values = zip(*groups.items())
    labels = [("0.000" if q == 0 else
               (f"{q:+.2e}" if abs(q) < .0005 or abs(q) >= 100 else f"{q:+.3f}"))
              .replace("-", "−") for q in values]
    size = 8 if paper else 13
    margin = .68 if paper else .975
    right = .14 if paper else .2125
    step = max(.82 if paper else 1.75,
               max(max(map(len, labels)), max(map(len, names))) * size * .78 / 72 + .12)
    # The first and last tick have only .405 category widths to the frame.
    if max(map(len, names)) > 5:
        step = max(step, max(map(len, names)) * (8 if paper else 14) / (72*.81))
    width = max(85/25.4 if paper else 6.1, margin + right + step*(len(names)-.2))
    height = 2.6 if paper else 4.6
    return width, height, margin, right, size, labels


def figure(groups, formula, style, *, panel=None, full_height=None, gap=0):
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    paper = style == "paper"
    names, values = zip(*groups.items())
    width, height, margin, right, size, labels = bar_layout(groups, style)
    fig = panel or Figure(figsize=(width, height), dpi=300 if paper else 320)
    scale = height / (full_height or height)
    bottom = (1-scale)/2
    ax = fig.add_axes([(gap+margin)/(width+gap), bottom+scale*(.17 if paper else .14),
                       (width-margin-right)/(width+gap), scale*(.78 if paper else .72)])
    ink = "black" if paper else "#17283D"
    colors = ("#B84C32", "#22678F") if paper else ("#BE5129", "#126A96")
    x = np.arange(len(names))
    ax.bar(x, values, width=.55, color=[colors[int(v < 0)] for v in values])
    ax.set_xlim(-.405, len(names)-.595)
    lo, hi = min(0., min(values)), max(0., max(values))
    span = hi-lo or 1.
    ax.set_ylim(lo-span*(.15 if lo < 0 or hi == 0 else .045),
                hi+span*(.20 if max(values) >= 0 else .05))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=9 if not paper else 6, steps=[1,2,2.5,5,10]))
    ax.set_xticks(x, names)
    ax.set_ylabel("Mean net charge per atom (e)", fontsize=8 if paper else 11, color=ink)
    ax.tick_params(colors=ink, direction="in", length=3 if paper else 0,
                   pad=4 if paper else 7, labelsize=8 if paper else 11)
    for spine in ax.spines.values():
        spine.set_visible(paper)
        spine.set_linewidth(.7)
    if not paper:
        ax.tick_params(axis="x", labelsize=14)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DFE6EB", linewidth=.7)
        prefix = formula + "   |   " if len(formula) <= 24 else ""
        fig.text((gap+.085*width)/(width+gap), bottom+.94*scale, prefix+"Bader net charge", va="center",
                 fontsize=16, weight="bold", color=ink)
    ax.axhline(0, color=ink, linewidth=.7 if paper else 1)
    for i, (q, label) in enumerate(zip(values, labels)):
        offset = 3 if paper else 6
        ax.annotate(label, (i, q), xytext=(0, offset if q >= 0 else -offset),
                    textcoords="offset points", ha="center", va="bottom" if q >= 0 else "top",
                    fontsize=size, weight="normal" if paper else "bold", color=ink)
    return fig


def summarize(atoms, charges):
    import math
    from collections import Counter
    names = [str(name).split("_")[0] for name, _ in atoms]
    groups = means(names, charges)
    numbers = Counter(names)
    factor = math.gcd(*numbers.values())
    formula = ""
    for name, q in groups.items():
        n = numbers[name]
        print(f"{name} n={n} mean={q:+.8f} e")
        formula += name + (f"$_{{{n//factor}}}$" if n > factor else "")
    return groups, formula


def run(args, style):
    from .charge import read, determinant

    if args.structure and args.source.is_dir():
        raise ValueError("--structure 需要对应分区的结构文件路径")
    a, atoms, rho, counts = read(args.source, groups=True, structure_only=args.structure)
    electrons = None if rho is None else rho.mean()*determinant(a)
    atoms, charges = annotate(args, a, atoms, counts, electrons)
    groups, formula = summarize(atoms, charges)
    if args.check:
        return
    fig = figure(groups, formula, style)
    with args.output.open("xb") as stream:
        fig.savefig(stream, format=args.output.suffix[1:].lower())
    print(f"{style} → {args.output}")
